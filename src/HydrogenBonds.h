/**
 * \file
 * \author Brian G. Olson
 * \date   23 May 2015
 * \brief Get hydrogen bonds.
 */
#ifndef _HydrogenBonds_h
#define _HydrogenBonds_h

#include "TraceHBonds.h"
#include "queue.h"
#include "WorkerThreads.h"
#include "cpu.h"

/// Process-wide verbosity set before worker startup.
extern bool THB_VERBOSE;
/*
#ifdef PTHREADS
extern Queue<struct worker_data_s> inQueue;
extern Queue<struct worker_data_s> outQueue;
#endif
*/
/** Vector of pointers to HydrogenBond struct */
typedef std::vector<struct HydrogenBond *> HBVec;
/** Vector of HydrogenBond struct Iterators. */
typedef std::vector<struct HydrogenBondIterator_s> HBVecIter;

/**
 * Get all hydrogens and acceptors that can participate in hydrogen bonding
 *
 * The forcefield of matching atoms may be specified once for each number of times
 * they may participate in hydrogen bonding.
 *
 * \param[in]  atom           Vector containing all atoms in the system
 * \param[out] hydrogendonors Vector containing all hydrogens that may hydrogen
 *                            bond
 * \param[out] acceptors      Vector containing all atoms that may act as
 *                            hydrogen bond acceptors.
 * \param[in]  match          Forcefields of hydrogens and acceptors for hydrogen
 *                            bonding.
 *
 */
void getHydrogenBondElements( std::vector<struct thbAtom *> *atom,
                              std::vector<struct thbAtom *> *hydrogendonors,
                              std::vector<struct thbAtom *> *acceptors,
                              struct HydrogenBondMatching *match);
/**
 * Find hydrogen bonds using the strict thresholds in @ref geometry.
 *
 * Calculate from an immutable frame snapshot for both readers.
 *
 * TrjIdx holds a zero-based integer frame ID despite its double type.
 *
 * \param[out] hb         Vector of all hydrogen bonds
 * \param[in]  cell       Dimension of periodic cell
 * \param[in]  hydrogens  Vector of all hydrogens that may participate in
 *                        hydrogen bonding
 * \param[in]  acceptors  Vector of all atoms that may act as hydrogen bond
 *                        acceptors
 * \param[in]  Coordinates  Frame indexed by thbAtom::snapshotIndex
 * \param[in]  SaveMemory   Skip donor-acceptor distance when history is omitted
 * \param[in]  TrjIdx       Trajectory index to operate on (Frame number)
 * \param[in]  rCutoff      H–A cutoff in angstroms
 * \param[in]  angleCutoff  D–H–A threshold in degrees
 * \param[in]  periodicAngles Use minimum-image vectors from H for the angle
 *
 */
void HBs( std::vector<struct HydrogenBond *> *hb,
          Point cell,
          std::vector<struct thbAtom *>*hydrogens,
          std::vector<struct thbAtom *>*acceptors,
          const std::vector<Point> *Coordinates, bool SaveMemory,
          double TrjIdx,
          double rCutoff, double angleCutoff, bool periodicAngles);

#endif // _HydrogenBonds_h
