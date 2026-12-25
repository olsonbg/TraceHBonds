/** @file
 * @brief Reference enumeration of unordered pairs in an orthorhombic cell.
 */
#include "PairDistribution.h"
#include "ReadLAMMPS.h"
#include <algorithm>
#include <cmath>
#include <new>

const char *PairDistribution(const LammpsFrame &frame, long double width, double cutoff,
                             std::vector<PairBin> &bins)
{
	bins.clear();
	auto box = frame.box;
	const auto &points = frame.coordinates;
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
			bins.push_back({upper, 0, 0, 0, 0, 0});
			if (upper == cutoff)
				break;
		}
	} catch (const std::bad_alloc &) {
		return "cannot allocate pair histogram";
	}

	for (size_t i = 0; i < points.size(); ++i) {
		Point first = points[i];
		for (size_t j = i + 1; j < points.size(); ++j) {
			const double distance = first.minimumImageDistance(points[j], box);
			if (!std::isfinite(distance))
				return "nonfinite minimum-image distance";
			if (distance >= cutoff)
				continue;
			auto bin = std::upper_bound(bins.begin(), bins.end(), distance,
			    [](double d, const PairBin &shell) { return d < shell.upper; });
			bin->count += 2;
		}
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
		bin.radial = bin.count / (n * w);
		bin.pair = bin.count / uniform;
		bin.reduced = fourPi * bin.center * rho * (bin.pair - 1);
		if (!std::isfinite(bin.radial) || !std::isfinite(bin.pair) || !std::isfinite(bin.reduced))
			return "pair normalization outside numerical range";
		a = b;
	}
	return nullptr;
}
