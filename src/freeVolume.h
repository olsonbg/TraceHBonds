/**
 * \file
 * \author Brian G. Olson
 * \date   17 September 2023
 * \brief  free volume determination
 *
 **/
#ifndef _freevolume_h
#define _freevolume_h

#include <map>
#include "MolecularData.h"

struct AtomRadii
{
	std::map<unsigned int, double> byType;
	std::vector<double> cutoffSquared; // Topology order, like the frame snapshot.
	double maxCutoff = 0.0;

	bool load(const char *path);
	bool prepare(const std::vector<thbAtom *> &atoms, double probe);
};

struct FreeVolumeOptions
{
	// Owned by RunCommandLine and immutable from dispatch through frame collection.
	const AtomRadii *radii = nullptr;
	double probeRadius = 0.75;
	// Zero is reserved for the original, uncapped legacy calculation.
	unsigned int maxSamples = 0;
	bool cellConfidence = false;
	bool analyzePockets = true; // Legacy always groups. Dedicated CLI opts in.
};

// Returns the number of candidate pairs checked by the indexed search.
unsigned long long groupFreeVolume(Point cell, double probe, std::vector<Point> *sites,
                                   std::vector<std::vector<Point>> *groups, bool indexed);

/**
 * The snapshot follows topology order and remains valid for this job.
 */
void freeVolume( std::vector<thbAtom *> *atom,
                 const std::vector<Point> &coordinates,
                 Point cell,
                 unsigned int TrjIdx, FreeVolumeOptions options);

#endif // _freevolume_h
