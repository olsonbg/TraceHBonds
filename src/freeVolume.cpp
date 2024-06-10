#include <fstream>
#include <sstream>
#include <random>
#include <algorithm>
#include "freeVolume.h"
#include "MessageDefines.h"

// #ifdef PTHREADS
// extern Queue<struct worker_data_s> inQueue;
// extern Queue<struct worker_data_s> outQueue;
// #endif

// Save free volume site coordinates to a JSON file.
void saveFreeVolume(Point Cell,
                    unsigned int TrjIdx,
                    const char *ofPrefix, const char *ofSuffix,
                    double probeSize,
                    std::vector<Point> *fv,
                    std::vector<std::vector<Point>> *groups)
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
		    << "           \"size\": " << probeSize << "},";

		out << "\n    \"freevolume\": [\n";

		for(auto groupIt = std::begin(*groups) ; groupIt < std::end(*groups); ++groupIt)
		{
			out << "    {\n      \"id\": "
			    << groupIt-std::begin(*groups) << ",\n";

			out << "      \"count\": "
			    << groupIt->size() << ",\n";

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

// Group free-volume sites that are closer than rProbe apart.
void groupFreeVolume(Point Cell,
                     double rProbe,
                     std::vector<Point> *fv,
                     std::vector<std::vector<Point>> *groups)
{
	// Create neighbor lists (pairs that are within 2*rProbe distance)
	std::vector<bool> neighVec(fv->size(), false);
	std::vector<std::vector<bool>> neighbors(fv->size(),
	                                         std::vector<bool>(fv->size(),false));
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
				neighbors.at(a).at(b)=true;
			}
		}
	}

	unsigned int a;
	unsigned int b;
	
	
	while ( fv->size() > 1 ) {
	std::vector<Point>group;

	group.push_back(fv->back());
	fv->pop_back();

	for(auto fvIt = std::begin(*fv) ; fvIt < std::end(*fv); ++fvIt)
		for(auto groupIt = std::begin(group) ; groupIt < std::end(group); ++groupIt)
		{
			// If this is already in vector we can skip.
			if(std::find(group.begin(), group.end(), *fvIt) != group.end())
				continue;

			dSquared=(*fvIt).minimumImage(*groupIt, Cell).magnitudeSquared();
			// dSquared=((*fvIt)-(*groupIt)).magnitudeSquared();
			// Is this near any member of the group?
			if ( dSquared <= 2*rProbe*2*rProbe )
			{
				// std::cout << "Group size: " << group.size() << "\n";
				group.push_back(*fvIt);

				// Since we added an item, reset the fvIt iterator.
				fvIt = std::begin(*fv);
			}
		}

	// std::cout << "a: " << fv->size();
	// Remove all elements in fv that are in the newly created group
	for(auto groupIt = std::begin(group) ; groupIt < std::end(group); ++groupIt)
	{
		std::vector<Point>::iterator found = std::find(std::begin(*fv),
		                                               std::end(*fv),
		                                               *groupIt);
		if ( found != group.end())
			fv->erase(found);
	}
	// std::cout << " " << fv->size() << '\n';


	// std::cout << "Group size: " << group.size() << "\n";
	groups->push_back(group);
	}
}


// Calculate fractional free volume.
void freeVolume(std::vector<thbAtom *> *atom,
                Point Cell,
                unsigned int TrjIdx)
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

	// Radius of free-volume probe.
	double rProbe = 0.75;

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
			dSquared=(*it)->p.at(TrjIdx).minimumImage(rXYZ, Cell).magnitudeSquared();
 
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

	if ( fabs(fracChange) < 0.01 )
		goodEnough = true;

	freeVolumePrevious = freeVolumeCurrent;

	}

	// Frame 1: Free-volume found 1530 times out of 20000 samples -- 7.65%
	std::cout << "Frame " << TrjIdx+1 << ": "
	          << "Free-volume found "
	          << freeVolumeCoord.size() << " times out of "
	          << throwsTotal << " samples -- "
	          << 100.0*freeVolumeCoord.size()/(double)throwsTotal << "%\n";
	// T/C = vbox/vfree
	// vfree/vobx = C/T


	std::vector<std::vector<Point>> groups;
	groupFreeVolume(Cell, rProbe, &freeVolumeCoord, &groups);

	std::cout << "Groups found in " << TrjIdx+1 << ": " << groups.size() << "\n";

	const char *oPrefix="fv";
	const char *oSuffix=".json";
	saveFreeVolume(Cell,
	               TrjIdx,
	               oPrefix,
	               oSuffix,
	               rProbe,
	               &freeVolumeCoord,
	               &groups);
}
