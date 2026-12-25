/** @file
 * @brief Periodic cell enumeration of unordered pairs in an orthorhombic cell.
 *
 * The unit-weight R(r), g(r) and G(r) conventions follow Marcin Wojdyr's
 * [Debyer documentation](https://debyer.readthedocs.io/en/latest/#direct-space-patterns).
 * PairDist uses exact shell volumes. See docs/PairDist.md for the conversion
 * used to compare totals with the standalone Debyer 0.3 program.
 */
#include "PairDistribution.h"
#include "PeriodicGrid.h"
#include "ReadLAMMPS.h"
#include <algorithm>
#include <cmath>
#include <new>

PairTypes::PairTypes(const std::vector<unsigned int> &ids) : types(ids)
{
	std::sort(types.begin(), types.end());
	types.erase(std::unique(types.begin(), types.end()), types.end());
	populations.resize(types.size());
	ranks.reserve(ids.size());
	for (auto id : ids) {
		const auto rank = std::lower_bound(types.begin(), types.end(), id) - types.begin();
		ranks.push_back(rank);
		++populations[rank];
	}
}

size_t PairTypes::table(size_t i, size_t j) const
{
	const auto pair = std::minmax(ranks[i], ranks[j]);
	return 1 + pair.second * (pair.second + 1) / 2 + pair.first;
}

double PairTypes::background(size_t low, size_t high) const
{
	const double n = size();
	return (low == high ? 1 : 2) * (populations[low] / n) * (populations[high] / n);
}

const char *PairDistribution(const LammpsFrame &frame, const std::vector<unsigned int> &moleculeIds,
                             long double width, double cutoff,
                             std::vector<PairBin> &bins, const PairTypes &types)
{
	bins.clear();
	auto box = frame.box;
	const auto &points = frame.coordinates;
	if (types.size() && types.size() != points.size())
		return "expected one atom type per coordinate";
	if (moleculeIds.size() != points.size())
		return "expected one molecule ID per coordinate";
	if (points.empty() || !(width > 0) || !std::isfinite(width) ||
	    !(cutoff > 0) || !std::isfinite(cutoff))
		return "expected atoms and finite positive --bin-width and --rmax";
	if (cutoff > std::min({box.x(), box.y(), box.z()}) / 2)
		return "--rmax exceeds half the shortest box length";

	// Use integer multiples, rounded once to coordinate precision. The final
	// shell ends at the cutoff even when the requested width exceeds it.
	constexpr size_t maxBins = 1000000;
	auto edge = [&](size_t k) {
		return static_cast<double>(std::min<long double>(k * width, cutoff));
	};
	if (edge(maxBins) < cutoff)
		return "more than 1000000 bins requested, increase --bin-width";
	// Bound storage across the whole set of tables before multiplying sizes.
	const size_t count = types.labels().size();
	if (count > 2 * (maxBins - 1) / (count + 1))
		return "too many atom types for --type-partials even with one shell";
	if (edge(maxBins / types.tables()) < cutoff)
		return "--type-partials exceeds 1000000 combined bins, increase --bin-width";
	try {
		bins.reserve(static_cast<size_t>(std::min<long double>(maxBins, std::ceil(cutoff / width))));
		for (size_t k = 1; ; ++k) {
			const double upper = edge(k);
			bins.push_back({upper, 0, {}, {}, {}});
			if (upper == cutoff)
				break;
		}
		bins.resize(bins.size() * types.tables());
	} catch (const std::bad_alloc &) {
		return "cannot allocate pair histogram";
	}

	const size_t shells = bins.size() / types.tables();
	try {
		const periodic::PeriodicGrid grid(box, points, points.size(), cutoff, periodic::binCap(points.size()));
		for (size_t j = 0; j < points.size(); ++j) {
			// Query only earlier atoms, preserving the reference displacement direction.
			const bool invalid = grid.visitUntil(points[j], j, [&](size_t i) {
				Point first = points[i];
				const double distance = first.minimumImageDistance(points[j], box);
				if (!std::isfinite(distance))
					return true;
				if (distance >= cutoff)
					return false;
				auto bin = std::upper_bound(bins.begin(), bins.begin() + shells, distance,
				    [](double d, const PairBin &shell) { return d < shell.upper; });
				const bool intra = moleculeIds[i] == moleculeIds[j];
				(intra ? bin->intra : bin->inter).count += 2;
				if (types.size()) {
					auto &partial = bin[types.table(i, j) * shells];
					(intra ? partial.intra : partial.inter).count += 2;
				}
				return false;
			});
			if (invalid)
				return "nonfinite minimum-image distance";
		}
	} catch (const std::bad_alloc &) {
		return "cannot allocate periodic pair grid";
	}

	const double n = points.size();
	const double rho = n / (box.x() * box.y() * box.z());
	if (!(rho > 0) || !std::isfinite(rho))
		return "frame density outside numerical range";
	const double fourPi = 4 * std::acos(-1.0);
	double a = 0;
	for (size_t k = 0; k < shells; ++k) {
		auto &bin = bins[k];
		const double b = bin.upper;
		const double w = b - a;
		// Factor b^3 - a^3 to avoid cancellation in thin shells.
		const double shell = fourPi * w * (b*b + a*b + a*a) / 3;
		const double uniform = n * rho * shell;
		if (!(uniform > 0) || !std::isfinite(uniform))
			return "pair normalization outside numerical range";
		bin.center = a + w / 2;
		const double scale = fourPi * bin.center * rho;
		auto normalize = [&](PairContribution &part, double background) {
			part.radial = part.count / (n * w);
			part.pair = part.count / uniform;
			part.reduced = scale * (part.pair - background);
			return std::isfinite(part.radial) && std::isfinite(part.pair) && std::isfinite(part.reduced);
		};
		// The uniform background occurs once in the sum of the components.
		auto finish = [&](PairBin &row, double background) {
			row.upper = b;
			row.center = bin.center;
			row.total.count = row.intra.count + row.inter.count;
			return normalize(row.total, background) && normalize(row.intra, 0)
			    && normalize(row.inter, background);
		};
		if (!finish(bin, 1))
			return "pair normalization outside numerical range";
		size_t table = 1;
		for (size_t high = 0; high < types.labels().size(); ++high)
			for (size_t low = 0; low <= high; ++low)
				if (!finish(bins[table++ * shells + k], types.background(low, high)))
					return "pair normalization outside numerical range";
		a = b;
	}
	return nullptr;
}
