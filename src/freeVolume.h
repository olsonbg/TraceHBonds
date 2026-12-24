/**
 * \file
 * \author Brian G. Olson
 * \date   17 September 2023
 * \brief  free volume determination
 *
 **/
#ifndef _freevolume_h
#define _freevolume_h

#include "MolecularData.h"

struct FreeVolumeOptions
{
	double probeRadius = 0.75;
	// Zero is reserved for the original, uncapped legacy calculation.
	unsigned int maxSamples = 0;
};

/**
 * The snapshot follows topology order and remains valid for this job.
 */
void freeVolume( std::vector<thbAtom *> *atom,
                 const std::vector<Point> &coordinates,
                 Point cell,
                 unsigned int TrjIdx, FreeVolumeOptions options);

#endif // _freevolume_h
