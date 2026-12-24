#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <random>
#include <algorithm>
#include "freeVolume.h"
#include "OutputFormat.h"
#include "MessageDefines.h"

namespace {
struct Sampling
{
	unsigned int total = 0;
	unsigned int hits = 0;
	bool capped = false;

	double fraction() const { return static_cast<double>(hits) / total; }

	unsigned int batch(unsigned int limit) const
	{
		return limit ? std::min(10000u, limit - total) : 10000u;
	}

	bool finished(unsigned int count, unsigned int limit, double &previous, double tolerance)
	{
		total += count;
		const double current = fraction();
		// A partial final batch is not a regular convergence checkpoint.
		const bool converged = count == 10000 && previous > 0 &&
		                       std::fabs((current - previous) / previous) < tolerance;
		previous = current;
		capped = limit && total == limit && !converged;
		return converged || capped;
	}

	void report(std::ostream &out, unsigned int frame, int group = -1) const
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
		out << "\"sampling\": {\"samples\": " << total << ", \"hits\": " << hits
		    << ", \"converged\": false},\n";
	}
};
} // namespace

// Save free volume site coordinates to a JSON file.
void saveFreeVolume(Point Cell,
                    unsigned int TrjIdx,
                    const char *ofPrefix, const char *ofSuffix,
                    double probeSize,
                    const Sampling &frameSampling,
                    const std::vector<Sampling> &groupSampling,
                    bool dedicated,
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
			if (dedicated)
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

// Monte Carlo Integration
double MonteCarloIntegration(Point Min,
                             Point Max,
                             double r,
                             std::vector<Point> g,
                             unsigned int limit, Sampling &sampling)
{
	double rSquared = r*r;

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
		// Each call to dis(gen) generates a new random double.
		Point rXYZ(disX(gen), disY(gen), disZ(gen));
		bool occupiedSite = false;
		for(Point p: g)
		{
			if (rXYZ.distanceSquared(p) < rSquared )
			{
				occupiedSite = true;
				break;
			}
		}
		if (occupiedSite)
			sampling.hits++;
	}
	goodEnough = sampling.finished(throwsPerCheck, limit, volumePrevious, 0.0001);
	}
	return sampling.fraction();
}

// Volume of two overlapping spheres of radius r separated by distance d.
inline double volTwoSpheres(double volOne,
                            double r,
                            double d)
{
	return 2.0*volOne - (M_PI/12.0)*(4.0*r + d)*pow(2.0*r - d, 2);
}

double groupBox(Point Cell,
                double rProbe,
                std::vector<Point> group, unsigned int limit, Sampling &sampling)
{
	std::vector<Point> groupMinImage;

	// Make sure each member of group is a minimum image distance away.
	groupMinImage.push_back(group.at(0));

	for(unsigned int i=1; i < group.size(); i++)
	{
		Point prevPoint=group.at(i-1);
		Point thisPoint=group.at(i);
		groupMinImage.push_back(prevPoint + prevPoint.minimumImage(thisPoint, Cell));
	}

	// Find minimum and maximum x, y, and z.
	Point Min = groupMinImage.at(0);
	Point Max = groupMinImage.at(0);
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


	// Now do Monte Carlo Integration of Box from Min to Max with sites in
	// group.
	double volFrac = MonteCarloIntegration(Min, Max, rProbe, groupMinImage, limit, sampling);
	double volBox  = (Max.x()-Min.x()) * (Max.y()-Min.y()) * (Max.z()-Min.z());

	if (volFrac > 0.9)
		std::cout << "volFrac: " << volFrac << ".\n";

	// Calculate the actual volume
	return volFrac*volBox;
}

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


// Keep the recursive DFS visit order: groupBox uses consecutive points.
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

// Group free-volume sites that are closer than rProbe apart.
void groupFreeVolume(Point Cell,
                     double rProbe,
                     std::vector<Point> *fv,
                     std::vector<std::vector<Point>> *groups)
{
	// Create neighbor lists (pairs that are within 2*rProbe distance)
	// In graph theory this is called an undirected adjacency list
	std::vector<std::vector<unsigned int>> neighbors(fv->size());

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
}



// Calculate fractional free volume.
// Monte Carlo Integration (close to it, at least)
void freeVolume(std::vector<thbAtom *> *atom,
                const std::vector<Point> &coordinates,
                Point Cell,
                unsigned int TrjIdx, FreeVolumeOptions options)
{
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
	
	// For the PIB file I am currently using for testing.
	std::vector<double>rVDW = {
	                           2.0595/2.0,
	                           2.9816/2.0,
	                           2.9816/2.0,
	                           2.9816/2.0,
	                           2.9816/2.0,
	                          };

	// Distance from particle center, plus probe radius, that is considered
	// occupied.
	std::vector<double>rOccupiedSquared;

	
	// std::vector<double>rVDW = { 0.5, 0.5, 0.5, 0.5, 0.5};
	// For dendrimer used for testing.
	// std::vector<double>rVDW = {
	//                            2.7685,
	//                            2.8124,
	//                            2.3201,
	//                            1.7744,
	//                            2.8697,
	//                            2.8124,
	//                            2.3201,
	//                            2.3201,
	//                            0,
	//                           };

	// Build rOccupiedSquared vector
	for(auto it = std::begin(rVDW) ; it < std::end(rVDW); ++it)
		rOccupiedSquared.push_back( ((*it)+rProbe)*((*it)+rProbe) );

	std::vector<Point>freeVolumeCoord;

	while ( !goodEnough ) {
	const unsigned int throwsPerCheck = sampling.batch(options.maxSamples);
	for(unsigned int i = 0; i < throwsPerCheck; i++)
	{
		// Each call to dis(gen) generates a new random double.
		Point rXYZ(disX(gen), disY(gen), disZ(gen));
		bool occupiedSite = false;
		double dSquared;
		for(auto it = std::begin(*atom) ; it < std::end(*atom); ++it)
		{
			Point position = coordinates.at(it - atom->begin());
			dSquared = position.minimumImage(rXYZ, Cell).magnitudeSquared();
 
			// std::cout << "AtomTypeID: " << (*it)->AtomTypeID << '\n';
			if ( (*it)->AtomTypeID > rOccupiedSquared.size() )
			{
				std::cerr << "Error: Atom Type ID " << (*it)->AtomTypeID
				          << ", in frame " << TrjIdx+1 << ","
				          << " not in rVWD vector.\n";
				return;
			}

			if ( dSquared < rOccupiedSquared.at((*it)->AtomTypeID-1) )
			{
				occupiedSite = true;
				// Found an atom with a specific distance,
				// so this site is considered occupied. Break out of
				// this loop since it is not a free volume site.
				break;
			}
		}
		if ( !occupiedSite )
			freeVolumeCoord.push_back(rXYZ);
	}
	sampling.hits = freeVolumeCoord.size();
	goodEnough = sampling.finished(throwsPerCheck, options.maxSamples, freeVolumePrevious, 0.00001);
	}

	double fractionalFreeVolume = sampling.fraction();

	std::cout << "Frame " << TrjIdx+1 << ": "
	          << "Free-volume found "
	          << freeVolumeCoord.size() << " times out of "
	          << sampling.total << " samples -- "
	          << 100.0*fractionalFreeVolume << "%\n";
	// T/C = vbox/vfree
	// vfree/vobx = C/T


	std::vector<std::vector<Point>> groups;
	groupFreeVolume(Cell, rProbe, &freeVolumeCoord, &groups);

	std::vector<double> freeVolumes;
	std::vector<Sampling> groupSampling(groups.size());
	groupVolume(Cell, rProbe, &groups, &freeVolumes, options.maxSamples, groupSampling);

	std::cout << "Groups found in " << TrjIdx+1 << ": " << groups.size() << "\n";
	double vFV=0.0;
	for ( double v: freeVolumes )
		vFV += v;

	std::cout << "   Volume of all groups in " << TrjIdx+1 << ": " << vFV << "\n";
	std::cout << "                    ffv in " << TrjIdx+1 << ": " << vFV/Cell.x()/Cell.y()/Cell.z() << "\n";
	std::cout << "Volume PBC Cell of " << TrjIdx+1 << ": " << Cell.x()*Cell.y()*Cell.z() << "\n";

	const char *oPrefix="fv";
	const char *oSuffix=".json";
	saveFreeVolume(Cell,
	               TrjIdx,
	               oPrefix,
	               oSuffix,
	               rProbe,
	               sampling,
	               groupSampling,
	               options.maxSamples != 0,
	               &groups,
	               &freeVolumes);
}
