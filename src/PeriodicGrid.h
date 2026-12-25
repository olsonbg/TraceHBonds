/** @file
 * @brief Frame-local candidate search for periodic orthorhombic cells.
 */
#pragma once
#include "Point.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace periodic {
/// Index positions by cell. Visitors apply the exact distance test.
class PeriodicGrid
{
	// Doxygen 1.9.8 otherwise links to a missing section for this private type.
	/// @cond
	struct Axis
	{
		double length;
		size_t bins;

		Axis(double side, double cutoff, size_t cap) : length(side), bins(1)
		{
			if (!(side > 0 && std::isfinite(side) && cutoff > 0))
				return;
			// A wider bin is safe. Leave room for rounding at bin boundaries
			// when a search can skip bins on this axis.
			double ratio = side / cutoff;
			if (ratio >= 4)
				ratio = side / (cutoff + 16 * std::numeric_limits<double>::epsilon() * side);
			bins = static_cast<size_t>(std::max(1.0, std::min(ratio, double(cap))));
		}

		size_t index(double value) const
		{
			if (bins == 1)
				return 0;
			if (value < 0)
				value += length;
			if (value >= length)
				value -= length;
			return std::min(bins - 1, static_cast<size_t>(value / length * bins));
		}

		// Visit the central bin first. With two bins both neighbors coincide.
		size_t neighbors(double value, size_t *ids) const
		{
			ids[0] = index(value);
			ids[1] = ids[0] == 0 ? bins - 1 : ids[0] - 1;
			ids[2] = ids[0] + 1 == bins ? 0 : ids[0] + 1;
			return std::min(size_t(3), bins);
		}

		bool supported(double value) const
		{
			return value >= -length && value < 2 * length;
		}
	};
	/// @endcond

protected:
	const size_t count; ///< Number of points, also the end of each list.
	Axis x; ///< Cell subdivision along x.
	Axis y; ///< Cell subdivision along y.
	Axis z; ///< Cell subdivision along z.
	std::vector<size_t> head; ///< First point per cell, empty for an exhaustive scan.
	std::vector<size_t> next; ///< Next point in the same cell.

	/// Flatten a three-dimensional cell index.
	size_t bin(size_t i, size_t j, size_t k) const
	{
		return (i * y.bins + j) * z.bins + k;
	}

public:
	/// Index the first points in positions. Use binCap(points) to limit each axis.
	/// A zero cutoff or far-unwrapped position selects an exhaustive scan.
	PeriodicGrid(Point cell, const std::vector<Point> &positions, size_t points,
	             double cutoff, size_t cap)
	    : count(points), x(cell.x(), cutoff, cap), y(cell.y(), cutoff, cap),
	      z(cell.z(), cutoff, cap)
	{
		if (cutoff == 0)
			return; // Explicit exhaustive scan.
		head.assign(x.bins * y.bins * z.bins, count);
		next.resize(count);
		for (size_t i = count; i-- > 0;)
		{
			Point p = positions.at(i);
			if (!x.supported(p.x()) || !y.supported(p.y()) || !z.supported(p.z()))
			{
				// Far-unwrapped coordinates can lose precision during reduction.
				head.clear();
				return;
			}
			auto &first = head[bin(x.index(p.x()), y.index(p.y()), z.index(p.z()))];
			next[i] = first;
			first = i;
		}
	}

protected:
	/// Visit each distinct neighboring cell once, stopping on a true result.
	template<class Visit>
	bool visitBins(Point point, Visit visit) const
	{
		size_t xs[3], ys[3], zs[3];
		const auto nx = x.neighbors(point.x(), xs);
		const auto ny = y.neighbors(point.y(), ys);
		const auto nz = z.neighbors(point.z(), zs);
		for (size_t i = 0; i < nx; ++i)
			for (size_t j = 0; j < ny; ++j)
				for (size_t k = 0; k < nz; ++k)
					if (visit(bin(xs[i], ys[j], zs[k])))
						return true;
		return false;
	}

public:
	/// Visit candidates with indices below end in ascending order within each cell.
	/// Return true when the visitor requests an early stop. Pass an indexed
	/// position or a query point in the primary cell and end no larger than count.
	template<class Visit>
	bool visitUntil(Point point, size_t end, Visit visit) const
	{
		if (head.empty())
		{
			for (size_t i = 0; i < end; ++i)
				if (visit(i))
					return true;
			return false;
		}
		return visitBins(point, [&](size_t b) {
			for (size_t a = head[b]; a < end; a = next[a])
				if (visit(a))
					return true;
			return false;
		});
	}
};

/// Bound storage for sparse boxes and very small radii to O(points).
inline size_t binCap(size_t points)
{
	return std::max(16.0, std::ceil(std::cbrt(2.0 * points)));
}
} // namespace periodic
