/** @file
 * @brief Periodic cell enumeration of unordered pairs in an orthorhombic cell.
 */
#include "PairDistribution.h"
#include "PeriodicGrid.h"
#include "ReadLAMMPS.h"
#include <algorithm>
#include <cmath>
#include <new>

const char *PairDistribution(const LammpsFrame &frame, const std::vector<unsigned int> &moleculeIds,
                             long double width, double cutoff,
                             std::vector<PairBin> &bins)
{
	bins.clear();
	auto box = frame.box;
	const auto &points = frame.coordinates;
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
	try {
		bins.reserve(static_cast<size_t>(std::min<long double>(maxBins, std::ceil(cutoff / width))));
		for (size_t k = 1; ; ++k) {
			const double upper = edge(k);
			bins.push_back({upper, 0, {}, {}, {}});
			if (upper == cutoff)
				break;
		}
	} catch (const std::bad_alloc &) {
		return "cannot allocate pair histogram";
	}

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
				auto bin = std::upper_bound(bins.begin(), bins.end(), distance,
				    [](double d, const PairBin &shell) { return d < shell.upper; });
				auto &component = moleculeIds[i] == moleculeIds[j] ? bin->intra : bin->inter;
				component.count += 2;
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
	for (auto &bin : bins) {
		const double b = bin.upper;
		const double w = b - a;
		// Factor b^3 - a^3 to avoid cancellation in thin shells.
		const double shell = fourPi * w * (b*b + a*b + a*a) / 3;
		const double uniform = n * rho * shell;
		if (!(uniform > 0) || !std::isfinite(uniform))
			return "pair normalization outside numerical range";
		bin.center = a + w / 2;
		bin.total.count = bin.intra.count + bin.inter.count;
		const double scale = fourPi * bin.center * rho;
		auto normalize = [&](PairContribution &part, double background) {
			part.radial = part.count / (n * w);
			part.pair = part.count / uniform;
			part.reduced = scale * (part.pair - background);
			return std::isfinite(part.radial) && std::isfinite(part.pair) && std::isfinite(part.reduced);
		};
		// The uniform background occurs once in the sum of the components.
		if (!normalize(bin.total, 1) || !normalize(bin.intra, 0) || !normalize(bin.inter, 1))
			return "pair normalization outside numerical range";
		a = b;
	}
	return nullptr;
}
