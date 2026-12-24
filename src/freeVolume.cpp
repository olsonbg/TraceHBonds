#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <random>
#include <algorithm>
#include "freeVolume.h"
#include "OutputFormat.h"
#include "MessageDefines.h"

// Save free volume site coordinates to a JSON file.
void saveFreeVolume(Point Cell,
                    unsigned int TrjIdx,
                    const char *ofPrefix, const char *ofSuffix,
                    double probeSize,
                    double fractionalFreeVolume,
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
		    << fractionalFreeVolume << ",\n";

		out << "\n    \"freevolume\": [\n";

		for(auto groupIt = std::begin(*groups) ; groupIt < std::end(*groups); ++groupIt)
		{
			out << "    {\n      \"id\": "
			    << groupIt-std::begin(*groups) << ",\n";

			out << "      \"count\": "
			    << groupIt->size() << ",\n";

			out << "      \"volume\": "
			    << volumes->at(groupIt - std::begin(*groups)) << ",\n";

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
                             std::vector<Point> g)
{
	double rSquared = r*r;

	// Will be used to obtain a seed for the random number engine
	std::random_device rd;

	// Standard mersenne_twister_engine seeded with rd()
	std::mt19937 gen(rd());

	std::uniform_real_distribution<> disX(Min.x(), Max.x());
	std::uniform_real_distribution<> disY(Min.y(), Max.y());
	std::uniform_real_distribution<> disZ(Min.z(), Max.z());

	unsigned int throwsPerCheck = 10000;
	unsigned int throwsTotal = 0;
	double volumePrevious = 0.01;
	bool goodEnough = false;
	unsigned int found = 0;

	while (!goodEnough) {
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
			found++;
	}
	throwsTotal += throwsPerCheck;

	double volumeCurrent = (double)found / (double)throwsTotal;

	double fracChange = (volumeCurrent - volumePrevious)/volumePrevious;

	if ( fabs(fracChange) < 0.0001 )
	{
		goodEnough=true;
		// std::cout << " Total throws: " << throwsTotal << "\n";
		// std::cout << " fracChange: " << fracChange << "\n";
	}

	volumePrevious = volumeCurrent;
	}


	return ((double)found / (double)throwsTotal);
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
                std::vector<Point> group)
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
	double volFrac = MonteCarloIntegration(Min, Max, rProbe, groupMinImage);
	double volBox  = (Max.x()-Min.x()) * (Max.y()-Min.y()) * (Max.z()-Min.z());

	if (volFrac > 0.9)
		std::cout << "volFrac: " << volFrac << ".\n";

	// Calculate the actual volume
	return volFrac*volBox;
}

void groupVolume(Point Cell,
                 double rProbe,
                 std::vector<std::vector<Point>> *groups,
                 std::vector<double> *volumes)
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
			vol = groupBox(Cell, rProbe, *g);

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
                unsigned int TrjIdx, double rProbe)
{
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
	unsigned int throwsPerCheck = 10000;
	unsigned int throwsTotal = 0;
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
	throwsTotal += throwsPerCheck;

	double freeVolumeCurrent = freeVolumeCoord.size()/(double)throwsTotal;

	double fracChange = (freeVolumeCurrent - freeVolumePrevious)/freeVolumePrevious;

	// std::cout << throwsTotal << " - " << fracChange*100.0 << "\n";

	if ( fabs(fracChange) < 0.00001 )
		goodEnough = true;

	freeVolumePrevious = freeVolumeCurrent;

	}

	// Frame 1: Free-volume found 1530 times out of 20000 samples -- 7.65%
	double fractionalFreeVolume = freeVolumeCoord.size()/(double)throwsTotal;

	std::cout << "Frame " << TrjIdx+1 << ": "
	          << "Free-volume found "
	          << freeVolumeCoord.size() << " times out of "
	          << throwsTotal << " samples -- "
	          << 100.0*fractionalFreeVolume << "%\n";
	// T/C = vbox/vfree
	// vfree/vobx = C/T


	std::vector<std::vector<Point>> groups;
	groupFreeVolume(Cell, rProbe, &freeVolumeCoord, &groups);

	std::vector<double> freeVolumes;
	groupVolume(Cell, rProbe, &groups, &freeVolumes);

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
	               fractionalFreeVolume,
	               &groups,
	               &freeVolumes);
}
