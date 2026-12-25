// Compare production integer counts with PD04's exhaustive traversal.
#include "PairDistribution.h"
#include "PeriodicGrid.h"
#include "ReadLAMMPS.h"
#include <cassert>
#include <iostream>
#include <random>

static void check(Point box, double cutoff, std::vector<Point> points, bool expectPruning)
{
	const size_t n = points.size();
	std::vector<unsigned int> ids(n);
	for (size_t i = 0; i < n; ++i)
		ids[i] = i % 3;
	LammpsFrame frame{1, 0, {}, box, points};
	std::vector<PairBin> bins;
	assert(!PairDistribution(frame, ids, 0.375L, cutoff, bins));
	std::vector<size_t> intra(bins.size()), inter(bins.size());
	const periodic::PeriodicGrid grid(box, points, n, cutoff, periodic::binCap(n));
	size_t visits = 0;
	for (size_t j = 0; j < n; ++j) {
		std::vector<bool> seen(j);
		grid.visitUntil(points[j], j, [&](size_t i) {
			assert(i < j && !seen[i]);
			seen[i] = true;
			++visits;
			return false;
		});
		for (size_t i = 0; i < j; ++i) {
			const double d = points[i].minimumImageDistance(points[j], box);
			if (d >= cutoff)
				continue;
			assert(seen[i]);
			size_t k = 0;
			while (d >= bins.at(k).upper)
				++k;
			(ids[i] == ids[j] ? intra : inter)[k] += 2;
		}
	}
	if (expectPruning)
		assert(visits < n * (n - 1) / 2);
	for (size_t k = 0; k < bins.size(); ++k) {
		assert(bins[k].intra.count == intra[k]);
		assert(bins[k].inter.count == inter[k]);
		assert(bins[k].total.count == intra[k] + inter[k]);
	}
}

int main()
{
	// Two bins on each axis, a corner crossing and the exclusive cutoff.
	check({4, 4, 4}, 2, {{}, {3.9, 3.9, 3.9}, {2, 0, 0}, {0, 0, 0}}, false);
	// Multiple images trigger the exhaustive fallback.
	check({20, 20, 20}, 2, {{}, {-41, 0, 0}, {60, 0, 0}}, false);
	std::mt19937 rng(73);
	for (Point box : {Point(4, 7, 19), Point(10, 10, 10), Point(1000, 20, 51)}) {
		std::vector<Point> points{{}, {2, 0, 0}, {std::nextafter(2., 0.), 0, 0},
		    {std::nextafter(2., 3.), 0, 0}, {box.x() - 0.1, box.y() - 0.1, box.z() - 0.1},
		    {box.x(), 0, 0}, {-0.1, 0, 0}, {box.x() + 0.1, 0, 0}};
		std::uniform_real_distribution<double> fraction(-0.5, 1.5);
		for (int i = 0; i < 300; ++i)
			points.emplace_back(box.x() * fraction(rng), box.y() * fraction(rng), box.z() * fraction(rng));
		check(box, 2, points, true);
	}
	std::cout << "Periodic pair candidates and all integer counts matched exhaustive search\n";
}
