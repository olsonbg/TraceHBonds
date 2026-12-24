/** @file
 * @brief Sample periodic frames and integrate accessible pockets.
 */
#include "FreeVolumeProfile.h"
#ifdef THB_PROFILE_FREEVOLUME
#include <cstdint>
#endif
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <set>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <random>
#include <memory>
#include <algorithm>
#include "freeVolume.h"
#include "IntegrationStopping.h"
#include "OutputFormat.h"
#include "MessageDefines.h"

#ifdef THB_REPLAY_FREEVOLUME
// Provided only by the standalone regression driver in tests/.
namespace replay {
Point draw(bool integration);
void check(bool occupied);
void results(const std::vector<std::vector<Point>> &groups, const std::vector<double> &volumes);
}
#endif

bool AtomRadii::load(const char *path)
{
	std::ifstream file(path);
	if (!file)
	{
		std::cerr << "Cannot open --atom-radii file " << path << "\n";
		return false;
	}
	std::string line;
	unsigned int number = 0;
	while (std::getline(file, line))
	{
		++number;
		std::istringstream row(line);
		std::string id, value, extra;
		if (!(row >> id))
			continue;
		row >> value;
		char *end;
		errno = 0;
		const unsigned long type = std::strtoul(id.c_str(), nullptr, 10);
		const bool validID = !errno && type && type <= std::numeric_limits<unsigned int>::max()
		                     && id.find_first_not_of("0123456789") == std::string::npos;
		errno = 0;
		const double radius = std::strtod(value.c_str(), &end);
		if (!validID || errno || end != value.c_str() + value.size() ||
		    !std::isfinite(radius) || radius <= 0 || (row >> extra))
		{
			std::cerr << path << ":" << number
			          << ": expected a positive integer type ID and a finite positive radius\n";
			return false;
		}
		if (!byType.emplace(type, radius).second)
		{
			std::cerr << path << ":" << number << ": duplicate atom type ID " << type << "\n";
			return false;
		}
	}
	if (file.bad() || byType.empty())
	{
		std::cerr << path << ":" << number + 1 << ": Unreadable or empty --atom-radii file\n";
		return false;
	}
	return true;
}

bool AtomRadii::prepare(const std::vector<thbAtom *> &atoms, double probe)
{
	std::set<unsigned int> missing;
	cutoffSquared.clear();
	cutoffSquared.reserve(atoms.size());
	maxCutoff = 0.0;
	for (const auto *atom : atoms)
	{
		const auto entry = byType.find(atom->AtomTypeID);
		if (entry == byType.end())
		{
			missing.insert(atom->AtomTypeID);
			continue;
		}
		const double cutoff = entry->second + probe;
		maxCutoff = std::max(maxCutoff, cutoff);
		cutoffSquared.push_back(cutoff * cutoff);
	}
	if (missing.empty())
		return true;
	std::cerr << "Missing radii for LAMMPS atom type IDs:";
	for (auto id : missing)
		std::cerr << " " << id;
	std::cerr << "\n";
	return false;
}

namespace {
/// One cumulative estimate. Test convergence only at full batch boundaries.
struct Sampling
{
	unsigned int total = 0;
	unsigned int hits = 0;
	bool capped = false;
#ifdef THB_PROFILE_FREEVOLUME
	std::uint64_t checks = 0;
#endif

	double fraction() const { return static_cast<double>(hits) / total; }

	unsigned int batch(unsigned int limit) const
	{
		const auto size = freevolume::samplingBatchSize;
		return limit ? std::min(size, limit - total) : size;
	}

	bool confidenceFinished(unsigned int count, unsigned int limit)
	{
		total += count;
		const bool converged = count == freevolume::samplingBatchSize &&
		                       freevolume::integrationConverged(hits, total);
		capped = total == limit && !converged;
		return converged || capped;
	}

	bool finished(unsigned int count, unsigned int limit, double &previous, double tolerance)
	{
		total += count;
		const double current = fraction();
		// A partial final batch is not a regular convergence checkpoint.
		const bool converged = count == freevolume::samplingBatchSize && previous > 0 &&
		                       std::fabs((current - previous) / previous) < tolerance;
		previous = current;
		capped = limit && total == limit && !converged;
		return converged || capped;
	}

	// A full batch may converge exactly at the limit.
	const char *status() const { return capped ? "capped" : "converged"; }

	void warn(unsigned int frame, int group = -1) const
	{
		if (!capped)
			return;
		std::ostringstream message;
		message << "Warning: frame " << frame + 1;
		if (group >= 0)
			message << ", group " << group;
		message << " reached --max-samples " << total << " without convergence ("
		        << hits << " hits).\n";
		std::cerr << message.str();
	}

	void report(std::ostream &out, unsigned int frame, int group = -1) const
	{
		if (!capped)
			return;
		warn(frame, group);
		out << "\"sampling\": {\"samples\": " << total << ", \"hits\": " << hits
		    << ", \"converged\": false},\n";
	}
};
} // namespace

// Save free volume site coordinates to a JSON file.
/// Write grouped sites and volumes as JSON using the one-based frame number.
void saveFreeVolume(Point Cell,
                    unsigned int TrjIdx,
                    const char *ofPrefix, const char *ofSuffix,
                    double probeSize,
                    const Sampling &frameSampling,
                    const std::vector<Sampling> &groupSampling,
                    const char *cellRule,
                    std::vector<std::vector<Point>> *groups,
                    std::vector<double> *volumes)
{
	OFmt colX(9,4);
	OFmt colY(9,4);
	OFmt colZ(9,4);

	std::stringstream ofilename;
	ofilename << ofPrefix << "-FreeVolume" << TrjIdx+1 << ofSuffix;

	std::ofstream out;
	out.open(ofilename.str().c_str(),std::ios::out);
	if ( out.is_open() )
	{
		out << "[{\n    \"PBC\": {\n"
		    << "      \"xyz\": ["
		    << Cell.x()      << ", "
		    << Cell.y()      << ", "
		    << Cell.z()      << " "
		    << "],\n"
		    << "      \"angles\": ["
		    << 90.0 << ", "
		    << 90.0 << ", "
		    << 90.0
		    << "]\n"
		    << "    },";

		out << "\n    \"probe\": {\n"
		    << "           \"size\": " << std::setprecision(std::numeric_limits<double>::max_digits10)
		    << probeSize << std::setprecision(6) << "},";

		out << "\n    \"fractional free volume\": "
		    << frameSampling.fraction() << ",\n";
		if (cellRule)
			out << "    \"cell stopping\": \"" << cellRule << "\",\n"
			    << "    \"cell status\": \"" << frameSampling.status() << "\",\n"
			    << "    \"pocket resolution\": \"unverified\",\n";
		frameSampling.report(out, TrjIdx);

		out << "\n    \"freevolume\": [\n";

		for(auto groupIt = std::begin(*groups) ; groupIt < std::end(*groups); ++groupIt)
		{
			out << "    {\n      \"id\": "
			    << groupIt-std::begin(*groups) << ",\n";

			out << "      \"count\": "
			    << groupIt->size() << ",\n";

			const auto index = groupIt - groups->begin();
			groupSampling.at(index).report(out, TrjIdx, index);
			// Coordinate formatting leaves the stream in fixed-point mode.
			if (cellRule)
				out << std::defaultfloat << std::setprecision(6);
			out << "      \"volume\": "
			    << volumes->at(index) << ",\n";

			out << "      \"locations\": [\n";
			for(auto fvIt = std::begin(*groupIt); fvIt < std::end(*groupIt); ++fvIt)
			{
				out << "         [ "
				    << colX << (*fvIt).x() << ", "
				    << colY << (*fvIt).y() << ", "
				    << colZ << (*fvIt).z() << " ]";

				if ( fvIt == std::end(*groupIt)-1 )
					out << "\n";
				else
					out << ",\n";
			}
			out << "      ]\n    }";
			if ( groupIt == std::end(*groups)-1 )
				out << "\n";
			else
				out << ",\n";
		}
		out << "]}]";

		// for(auto it = std::begin(*fv) ; it < std::end(*fv); ++it)
		// {
		//     out << "    {\n      \"id\": "
		//         << it-std::begin(*fv) << ",\n";
		//     out << "      \"location\": [ "
		//         << colX << (*it).x() << ", "
		//         << colY << (*it).y() << ", "
		//         << colZ << (*it).z() << " ]\n    }";

		//     if ( it == std::end(*fv)-1 )
		//         out << "\n";
		//     else
		//         out << ",\n";
		// }
		// out << "]}]";
	}
}

namespace {
// groupBox has already chosen the images. Index the ordinary Cartesian
// bounds of each sphere so a draw needs only its own bin, without wrapping.
/// Index the supplied sphere images inside the integration bounds without additional wrapping.
class IntegrationGrid
{
	struct Axis
	{
		double low, scale;
		size_t count;

		Axis(double lower, double high, double diameter, size_t cap)
		    : low(lower), scale(0), count(1)
		{
			const double span = high - low;
			if (std::isnormal(span) && span >= 2 * diameter)
			{
				count = static_cast<size_t>(std::min(double(cap), span / diameter));
				scale = count / span;
			}
		}

		size_t bin(double coordinate) const
		{
			const double index = (coordinate - low) * scale;
			return static_cast<size_t>(std::max(0.0, std::min(index, double(count - 1))));
		}
	};

	Axis x, y, z;
	std::vector<std::vector<Point>> bins;

	size_t index(size_t i, size_t j, size_t k) const
	{
		return (i * y.count + j) * z.count + k;
	}

public:
	IntegrationGrid(Point low, Point high, double r, const std::vector<Point> &sites,
	                size_t cap)
	    : x(low.x(), high.x(), 2*r, cap), y(low.y(), high.y(), 2*r, cap),
	      z(low.z(), high.z(), 2*r, cap), bins(x.count * y.count * z.count)
	{
		// Preserve site order and let the original strict distance test
		// decide membership, including exact tangencies.
		for (Point p : sites)
			for (size_t i = x.bin(p.x()-r); i <= x.bin(p.x()+r); ++i)
				for (size_t j = y.bin(p.y()-r); j <= y.bin(p.y()+r); ++j)
					for (size_t k = z.bin(p.z()-r); k <= z.bin(p.z()+r); ++k)
						bins[index(i, j, k)].push_back(p);
	}

	const std::vector<Point> &candidates(Point p) const
	{
		return bins[index(x.bin(p.x()), y.bin(p.y()), z.bin(p.z()))];
	}
};
} // namespace

// Monte Carlo Integration
/// Estimate the fraction of the box from Min to Max covered by spheres
/// of radius r at the supplied images g. Record draws and hits in sampling.
/// A positive limit selects the confidence rule. Zero selects legacy stability.
/// @return Hit fraction, including a partial final batch if capped.
double MonteCarloIntegration(Point Min,
                             Point Max,
                             double r,
                             std::vector<Point> g,
                             unsigned int limit, Sampling &sampling)
{
	double rSquared = r*r;
	// Small groups are cheaper to scan directly. Bound bin storage even
	// when the integration box spans distant images.
	std::unique_ptr<IntegrationGrid> grid;
	if (limit && g.size() >= 16 && std::isnormal(rSquared))
	{
		const size_t cap = std::ceil(std::cbrt(8.0 * g.size()));
		grid.reset(new IntegrationGrid(Min, Max, r, g, cap));
	}

	// Will be used to obtain a seed for the random number engine
	std::random_device rd;

	// Standard mersenne_twister_engine seeded with rd()
	std::mt19937 gen(rd());

	std::uniform_real_distribution<> disX(Min.x(), Max.x());
	std::uniform_real_distribution<> disY(Min.y(), Max.y());
	std::uniform_real_distribution<> disZ(Min.z(), Max.z());

	double volumePrevious = 0.01;
	bool goodEnough = false;

	while (!goodEnough) {
	const unsigned int throwsPerCheck = sampling.batch(limit);
	for(unsigned int i = 0; i < throwsPerCheck; i++)
	{
#ifdef THB_REPLAY_FREEVOLUME
		Point rXYZ = replay::draw(true);
#else
		Point rXYZ(disX(gen), disY(gen), disZ(gen));
#endif
		bool occupiedSite = false;
		for (Point p : (grid ? grid->candidates(rXYZ) : g))
		{
#ifdef THB_PROFILE_FREEVOLUME
			++sampling.checks;
#endif
			if (rXYZ.distanceSquared(p) < rSquared )
			{
				occupiedSite = true;
				break;
			}
		}
#ifdef THB_REPLAY_FREEVOLUME
		replay::check(occupiedSite);
#endif
		if (occupiedSite)
			sampling.hits++;
	}
	goodEnough = limit ? sampling.confidenceFinished(throwsPerCheck, limit)
	                   : sampling.finished(throwsPerCheck, limit, volumePrevious, 0.0001);
	}
	return sampling.fraction();
}

// Volume of two overlapping spheres of radius r separated by distance d.
/// Return the union volume of two overlapping radius-r spheres at center distance d.
inline double volTwoSpheres(double volOne,
                            double r,
                            double d)
{
	return 2.0*volOne - (M_PI/12.0)*(4.0*r + d)*pow(2.0*r - d, 2);
}

namespace {
// Project the spheres onto one cell axis. A cut between disjoint intervals
// keeps every overlap intact, independent of DFS order or branching.
struct GroupAxis
{
	double length, radius, low, high;
	double cut;
	bool full = false;

	GroupAxis(double side, double r, const std::vector<Point> &sites, double (Point::*coord)())
	    : length(side), radius(r), cut(std::numeric_limits<double>::infinity())
	{
		std::vector<double> positions;
		positions.reserve(sites.size());
		for (Point p : sites)
			positions.push_back((p.*coord)());
		const auto bounds = std::minmax_element(positions.begin(), positions.end());
		low = *bounds.first - r;
		high = *bounds.second + r;
		if (high - low < side)
			return;

		// A tangent pair also leaves a diameter-wide gap. Prefer the
		// widest gap so a chain of tangent sites gets the tightest box.
		std::sort(positions.begin(), positions.end());
		size_t split = 1;
		for (size_t i = 2; i < positions.size(); ++i)
			if (positions[i] - positions[i-1] > positions[split] - positions[split-1])
				split = i;
		if (positions[split] - positions[split-1] >= 2*r)
		{
			cut = positions[split];
			low = cut - side - r;
			high = positions[split-1] + r;
			return;
		}

		// No gap, including for a cycle winding around the cell. Integrate
		// one period and include the images reaching across either face.
		full = true;
		low = 0;
		high = side;
	}

	size_t images(double value, double *out) const
	{
		if (!full)
		{
			out[0] = value >= cut ? value - length : value;
			return 1;
		}
		size_t n = 0;
		out[n++] = value;
		if (value < radius)
			out[n++] = value + length;
		if (length - value < radius)
			out[n++] = value - length;
		return n;
	}
};
} // namespace

/// Return the estimated sphere union volume in cubic angstroms.
/// With a positive limit, include the periodic images intersecting the box.
/// Legacy placement depends on consecutive points in traversal order.
double groupBox(Point Cell,
                double rProbe,
                std::vector<Point> group, unsigned int limit, Sampling &sampling)
{
	std::vector<Point> groupMinImage;

	Point Min, Max;
	if (limit)
	{
		GroupAxis x(Cell.x(), rProbe, group, &Point::x);
		GroupAxis y(Cell.y(), rProbe, group, &Point::y);
		GroupAxis z(Cell.z(), rProbe, group, &Point::z);
		Min = Point(x.low, y.low, z.low);
		Max = Point(x.high, y.high, z.high);
		for (Point p : group)
		{
			double xs[3], ys[3], zs[3];
			const size_t nx = x.images(p.x(), xs);
			const size_t ny = y.images(p.y(), ys);
			const size_t nz = z.images(p.z(), zs);
			for (size_t i = 0; i < nx; ++i)
				for (size_t j = 0; j < ny; ++j)
					for (size_t k = 0; k < nz; ++k)
						groupMinImage.emplace_back(xs[i], ys[j], zs[k]);
		}
	}
	else
	{
		// Preserve the original predecessor-based placement for legacy.
		groupMinImage.push_back(group.at(0));

		for(unsigned int i=1; i < group.size(); i++)
		{
			Point prevPoint=group.at(i-1);
			Point thisPoint=group.at(i);
			groupMinImage.push_back(prevPoint + prevPoint.minimumImage(thisPoint, Cell));
		}

		// Find minimum and maximum x, y, and z.
		Min = groupMinImage.at(0);
		Max = groupMinImage.at(0);
		for(auto g: groupMinImage)
		{
			if (g.x() < Min.x()) Min = Point(g.x(),   Min.y(), Min.z());
			if (g.y() < Min.y()) Min = Point(Min.x(),   g.y(), Min.z());
			if (g.z() < Min.z()) Min = Point(Min.x(), Min.y(),   g.z());

			if (g.x() > Max.x()) Max = Point(g.x(),   Max.y(), Max.z());
			if (g.y() > Max.y()) Max = Point(Max.x(),   g.y(), Max.z());
			if (g.z() > Max.z()) Max = Point(Max.x(), Max.y(),   g.z());
		}

		// Account for size of spheres on Min and Max values
		Min = Min - Point(rProbe, rProbe, rProbe);
		Max = Max + Point(rProbe, rProbe, rProbe);
	}

	// Now do Monte Carlo Integration of Box from Min to Max with sites in
	// group.
	double volFrac = MonteCarloIntegration(Min, Max, rProbe, groupMinImage, limit, sampling);
	double volBox  = (Max.x()-Min.x()) * (Max.y()-Min.y()) * (Max.z()-Min.z());

	if (volFrac > 0.9)
		std::cout << "volFrac: " << volFrac << ".\n";

	// Calculate the actual volume
	return volFrac*volBox;
}

/// Append cubic angstrom volumes in group order. Only groups above two sites need integration.
void groupVolume(Point Cell,
                 double rProbe,
                 std::vector<std::vector<Point>> *groups,
                 std::vector<double> *volumes,
                 unsigned int limit, std::vector<Sampling> &sampling)
{
	// Volume of a single probe.
	double v1=(4.0/3.0)*M_PI*pow(rProbe,3.0);
	double vol;

	for(auto g=groups->begin(); g < groups->end(); ++g)
	{
		vol=0.0;

		if (g->size() == 1)
			vol = v1;
		else if (g->size() == 2)
			vol = volTwoSpheres(v1,
			                    rProbe,
			                    g->at(0).minimumImage(g->at(1), Cell).magnitude());
		else
			vol = groupBox(Cell, rProbe, *g, limit, sampling.at(g - groups->begin()));

		// Show a message if the calculated volume is larger than expected.
		if (vol > g->size()*v1)
		{
			std::cout << "Vol(" << g-groups->begin() << ") = " << vol;
			std::cout << "  Maximum Possible: " << g->size()*v1;
			std::cout << "\n";
		}

		volumes->push_back(vol);
	}
}


// Keep DFS order for output and the legacy predecessor-based groupBox.
// Store each suspended neighbor scan on the heap, off the worker stack.
static void collectGroup(unsigned int start,
                         std::vector<unsigned char> &visited,
                         const std::vector<std::vector<unsigned int>> &neighbors,
                         std::vector<unsigned int> &group)
{
	struct Scan {
		unsigned int site;
		std::size_t next;
	};
	std::vector<Scan> stack;
	visited[start] = true;
	group.push_back(start);
	stack.push_back({start, 0});

	while (!stack.empty())
	{
		Scan &scan = stack.back();
		const auto &adjacent = neighbors[scan.site];
		if (scan.next == adjacent.size())
		{
			stack.pop_back();
			continue;
		}

		const unsigned int site = adjacent[scan.next++];
		if (!visited[site])
		{
			visited[site] = true;
			group.push_back(site);
			stack.push_back({site, 0});
		}
	}
}

namespace {
// Frame-local index into either the atom snapshot or the sampled sites.
/// Periodic candidate bins for atom exclusion and site connectivity. Visitors apply the exact distance test.
class PeriodicGrid
{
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

protected:
	const size_t count;
	Axis x, y, z;
	std::vector<size_t> head, next;

	size_t bin(size_t i, size_t j, size_t k) const
	{
		return (i * y.bins + j) * z.bins + k;
	}

public:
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
	// Inserting in reverse gives ascending indices within each bin.
	// Stop at end to restrict a site query to earlier sites.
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

// Atom queries revisit the same bins many times. Replace each linked
// list with a contiguous range in the same order, keeping cutoffs paired.
/// Store coordinates and squared exclusion cutoffs together for one frame.
class AtomGrid : private PeriodicGrid
{
	struct Atom { Point position; double cutoffSquared; };
	std::vector<Atom> packed;
	const std::vector<Point> &positions;
	const std::vector<double> &cutoffs;

public:
	AtomGrid(Point cell, const std::vector<Point> &coordinates, size_t points,
	         double cutoff, size_t cap, const std::vector<double> &squared)
	    : PeriodicGrid(cell, coordinates, points, cutoff, cap),
	      positions(coordinates), cutoffs(squared)
	{
		if (head.empty())
			return;
		packed.reserve(count);
		for (auto &first : head)
		{
			const size_t start = packed.size();
			for (size_t a = first; a < count; a = next[a])
				packed.push_back({positions[a], cutoffs.at(a)});
			first = start;
		}
		head.push_back(count);
		std::vector<size_t>().swap(next);
	}

	template<class Visit>
	bool visitAtoms(Point point, Visit visit) const
	{
		if (head.empty())
		{
			for (size_t a = 0; a < count; ++a)
				if (visit(positions.at(a), cutoffs.at(a)))
					return true;
			return false;
		}
		return visitBins(point, [&](size_t b) {
			for (size_t a = head[b]; a < head[b+1]; ++a)
				if (visit(packed[a].position, packed[a].cutoffSquared))
					return true;
			return false;
		});
	}
};

// Bound storage for sparse boxes and very small radii to O(points).
size_t binCap(size_t points)
{
	return std::max(16.0, std::ceil(std::cbrt(2.0 * points)));
}

using Neighbors = std::vector<std::vector<unsigned int>>;

void legacyNeighbors(Point Cell, double rProbe, std::vector<Point> *fv, Neighbors &neighbors)
{
	double dSquared;
	for(auto fvIt1 = std::begin(*fv) ; fvIt1 < std::end(*fv); ++fvIt1)
	{
		int a=fvIt1-std::begin(*fv);
		for(auto fvIt2 = std::begin(*fv) ; fvIt2 < std::end(*fv); ++fvIt2)
		{
			// Do not include self in group
			if (fvIt1 == fvIt2)
				continue;

			dSquared=(*fvIt1).minimumImage(*fvIt2, Cell).magnitudeSquared();
			if ( dSquared <= 2*rProbe*2*rProbe )
			{
				int b=fvIt2-std::begin(*fv);
				neighbors.at(a).push_back(b);
				neighbors.at(b).push_back(a);
			}
		}
	}
}

unsigned long long siteNeighbors(Point cell, double probe, std::vector<Point> &sites,
                                 Neighbors &neighbors)
{
	if (sites.size() < 2)
		return 0;
	// The inclusive comparison can accept distances beyond the geometric
	// radius if the squared cutoff underflows or overflows. Scan all pairs then.
	const double squared = 2 * probe * 2 * probe;
	const double cutoff = std::isnormal(squared) ? 2 * probe : 0;
	const PeriodicGrid grid(cell, sites, sites.size(), cutoff, binCap(sites.size()));
	unsigned long long checks = 0;
	for (size_t a = 1; a < sites.size(); ++a)
	{
		grid.visitUntil(sites[a], a, [&](size_t b) {
			++checks;
			if (sites[b].minimumImage(sites[a], cell).magnitudeSquared() <= squared)
			{
				neighbors[a].push_back(b);
				neighbors[b].push_back(a);
			}
			return false;
		});
		// The original scan first encountered neighbors in site-index order.
		// Sort the lower indices now. Later iterations append higher ones in order.
		std::sort(neighbors[a].begin(), neighbors[a].end());
	}
	return checks;
}
} // namespace

unsigned long long groupFreeVolume(Point Cell, double rProbe, std::vector<Point> *fv,
                                   std::vector<std::vector<Point>> *groups, bool indexed)
{
	Neighbors neighbors(fv->size());
	unsigned long long checks = 0;
	if (indexed)
		checks = siteNeighbors(Cell, rProbe, *fv, neighbors);
	else
		legacyNeighbors(Cell, rProbe, fv, neighbors);

	std::vector<unsigned char> visited(fv->size(), false);

	// Find groups
	for(unsigned int v=0; v<fv->size(); v++)
	{
		if (visited[v] == false)
		{
			std::vector<unsigned int> g;

			collectGroup(v, visited, neighbors, g);

			// Add to all element in g group as points class from fv.
			std::vector<Point>group;
			for(unsigned int r: g)
				group.push_back(fv->at(r));

			// Add to groups for returning to calling function
			groups->push_back(group);
		}
	}
	return checks;
}

// Calculate fractional free volume.
// Monte Carlo Integration (close to it, at least)
void freeVolume(std::vector<thbAtom *> *atom,
                const std::vector<Point> &coordinates,
                Point Cell,
                unsigned int TrjIdx, FreeVolumeOptions options)
{
#ifdef THB_PROFILE_FREEVOLUME
	using fvprofile::Clock;
	using fvprofile::Seconds;
#endif
	const double rProbe = options.probeRadius;
	Sampling sampling;
	// Will be used to obtain a seed for the random number engine
	std::random_device rd;

	// Standard mersenne_twister_engine seeded with rd()
	std::mt19937 gen(rd());

	std::uniform_real_distribution<> disX(0, Cell.x());
	std::uniform_real_distribution<> disY(0, Cell.y());
	std::uniform_real_distribution<> disZ(0, Cell.z());

	// std::cout << Cell.x() << ", "
	//           << Cell.y() << ", "
	//           << Cell.z() << ".\n";


	// Repeatedly pick a random location and see if it is considered
	// either occupied or free volume
	double freeVolumePrevious = 2.0;
	bool goodEnough = false;
	
	const auto &cutoffSquared = options.radii->cutoffSquared;
#ifdef THB_PROFILE_FREEVOLUME
	const auto gridStart = Clock::now();
#endif
	const AtomGrid grid(Cell, coordinates, atom->size(),
	                    options.maxSamples ? options.radii->maxCutoff : 0,
	                    binCap(atom->size()), cutoffSquared);
#ifdef THB_PROFILE_FREEVOLUME
	const auto samplingStart = Clock::now();
#endif
	std::vector<Point>freeVolumeCoord;

	while ( !goodEnough ) {
	const unsigned int throwsPerCheck = sampling.batch(options.maxSamples);
	for(unsigned int i = 0; i < throwsPerCheck; i++)
	{
#ifdef THB_REPLAY_FREEVOLUME
		Point rXYZ = replay::draw(false);
#else
		Point rXYZ(disX(gen), disY(gen), disZ(gen));
#endif
		const bool occupiedSite = grid.visitAtoms(rXYZ, [&](Point position, double cutoff) {
#ifdef THB_PROFILE_FREEVOLUME
			++sampling.checks;
#endif
			const double dSquared = position.minimumImage(rXYZ, Cell).magnitudeSquared();
			return dSquared < cutoff;
		});
#ifdef THB_REPLAY_FREEVOLUME
		replay::check(occupiedSite);
#endif
		if (!occupiedSite)
		{
			++sampling.hits;
			if (options.analyzePockets)
				freeVolumeCoord.push_back(rXYZ);
		}
	}
	if (options.cellConfidence)
		goodEnough = sampling.confidenceFinished(throwsPerCheck, options.maxSamples);
	else
		goodEnough = sampling.finished(throwsPerCheck, options.maxSamples, freeVolumePrevious, 0.00001);
	}

#ifdef THB_PROFILE_FREEVOLUME
	const auto sampled = Clock::now();
	std::ostringstream row;
	if (options.maxSamples)
	{
		row << "FV_PROFILE frame=" << TrjIdx + 1
		    << " samples=" << sampling.total << " capped=" << sampling.capped
		    << " atom_checks=" << sampling.checks << " sites=" << sampling.hits
		    << " grid_s=" << Seconds(samplingStart - gridStart).count()
		    << " sampling_s=" << Seconds(sampled - samplingStart).count();
		if (!options.analyzePockets)
			std::fprintf(stderr, "\n%s\n", row.str().c_str());
	}
#endif
	double fractionalFreeVolume = sampling.fraction();

	std::ostringstream summary;
	summary << "Frame " << TrjIdx+1 << ": "
	          << "Free-volume found "
	          << sampling.hits << " times out of "
	          << sampling.total << " samples -- "
	          << 100.0*fractionalFreeVolume << "%\n";
	// The legacy executable retains its original console and JSON formats.
	const char *cellRule = options.maxSamples == 0 ? nullptr :
	                       (options.cellConfidence ? "confidence" : "legacy");
	if (cellRule)
	{
		summary << "Frame " << TrjIdx + 1 << ": FFV " << sampling.status()
		        << " (" << cellRule << ")";
		if (options.analyzePockets)
			summary << ", pocket resolution unverified";
		summary << "\n";
	}
	std::cout << summary.str();
	if (!options.analyzePockets)
	{
		sampling.warn(TrjIdx);
		return;
	}

#ifdef THB_PROFILE_FREEVOLUME
	const auto grouping = Clock::now();
#endif
	std::vector<std::vector<Point>> groups;
	const auto pairChecks = groupFreeVolume(Cell, rProbe, &freeVolumeCoord, &groups,
	                                        options.maxSamples != 0);
#ifndef THB_PROFILE_FREEVOLUME
	(void)pairChecks;
#endif

#ifdef THB_PROFILE_FREEVOLUME
	const auto grouped = Clock::now();
#endif
	std::vector<double> freeVolumes;
	std::vector<Sampling> groupSampling(groups.size());
	groupVolume(Cell, rProbe, &groups, &freeVolumes, options.maxSamples, groupSampling);

#ifdef THB_PROFILE_FREEVOLUME
	const auto integrated = Clock::now();
	if (options.maxSamples) // Dedicated FreeVolume only.
	{
		std::uint64_t draws = 0, checks = 0;
		size_t largest = 0, capped = 0;
		for (size_t i = 0; i < groups.size(); ++i)
		{
			largest = std::max(largest, groups[i].size());
			draws += groupSampling[i].total;
			checks += groupSampling[i].checks;
			capped += groupSampling[i].capped;
		}
		row << " pair_checks=" << pairChecks
		    << " largest=" << largest << " integration_samples=" << draws
		    << " site_checks=" << checks << " capped_groups=" << capped
		    << " grouping_s=" << Seconds(grouped - grouping).count()
		    << " integration_s=" << Seconds(integrated - grouped).count();
		// One write per frame so concurrent workers cannot mix fields.
		std::fprintf(stderr, "\n%s\n", row.str().c_str());
	}
#endif
	std::cout << "Groups found in " << TrjIdx+1 << ": " << groups.size() << "\n";
	double vFV=0.0;
	for ( double v: freeVolumes )
		vFV += v;

	std::cout << "   Volume of all groups in " << TrjIdx+1 << ": " << vFV << "\n";
	std::cout << "                    ffv in " << TrjIdx+1 << ": " << vFV/Cell.x()/Cell.y()/Cell.z() << "\n";
	std::cout << "Volume PBC Cell of " << TrjIdx+1 << ": " << Cell.x()*Cell.y()*Cell.z() << "\n";

	const char *oPrefix="fv";
	const char *oSuffix=".json";
#ifdef THB_REPLAY_FREEVOLUME
	replay::results(groups, freeVolumes);
#endif
	saveFreeVolume(Cell,
	               TrjIdx,
	               oPrefix,
	               oSuffix,
	               rProbe,
	               sampling,
	               groupSampling,
	               cellRule,
	               &groups,
	               &freeVolumes);
}
