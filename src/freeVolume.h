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

/**
 * The snapshot follows topology order and remains valid for this job.
 */
void freeVolume( std::vector<thbAtom *> *atom,
                 const std::vector<Point> &coordinates,
                 Point cell,
                 unsigned int TrjIdx, double rProbe);

#endif // _freevolume_h
