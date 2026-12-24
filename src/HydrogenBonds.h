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
 * \anchor HBfunctions
 * \name Find all hydrogen bonds
 *
 * One standard version, and another which can save memory for certain user
 * selected options.
 */
/**@{*/
/**
 * \anchor SaveMemory
 * Calculate from an immutable frame snapshot. CAR/ARC always uses
 * this overload. LAMMPS uses it only for temporary coordinates.
 *
 * \todo Why is TrjIdx a double?
 *
 * \param[out] hb         Vector of all hydrogen bonds
 * \param[in]  cell       Dimension of periodic cell
 * \param[in]  hydrogens  Vector of all hydrogens that may participate in
 *                        hydrogen bonding
 * \param[in]  acceptors  Vector of all atoms that may act as hydrogen bond
 *                        acceptors
 * \param[in]  Coordinates  Frame in atom ID order
 * \param[in]  SaveMemory   Skip donor-acceptor distance when history is omitted
 * \param[in]  TrjIdx       Trajectory index to operate on (Frame number)
 * \param[in]  rCutoff      Maximum distance to consider for hydrogen bonding
 * \param[in]  angleCutoff  Minimum angle to consider for hydrogen bonding
 *
 */
void HBs( std::vector<struct HydrogenBond *> *hb,
          Point cell,
          std::vector<struct thbAtom *>*hydrogens,
          std::vector<struct thbAtom *>*acceptors,
          const std::vector<Point> *Coordinates, bool SaveMemory,
          double TrjIdx,
          double rCutoff, double angleCutoff);
/**
 * \anchor standard
 *
 * Standard version of routine to find all hydrogen bonds
 *
 * Used for retained LAMMPS coordinates.
 *
 * \todo Add links to NEIGHBOR_HIST and SIZE_HIST
 * \todo Why is TrjIdx a double?
 *
 * \param[out] hb           Vector of all hydrogen bonds
 * \param[in]  cell         Dimension of periodic cell
 * \param[in]  hydrogens    Vector of all hydrogens that may participate in
 *                          hydrogen bonding
 * \param[in]  acceptors    Vector of all atoms that may act as hydrogen bond
 *                          acceptors
 * \param[in]  TrjIdx       Trajectory index to operate on (Frame number)
 * \param[in]  rCutoff      Maximum distance to consider for hydrogen bonding
 * \param[in]  angleCutoff  Minimum angle to consider for hydrogen bonding
 *
 */
void HBs( std::vector<struct HydrogenBond *> *hb,
          Point cell,
          std::vector<struct thbAtom *>*hydrogens,
          std::vector<struct thbAtom *>*acceptors,
          double TrjIdx, double rCutoff, double angleCutoff);
/**@}*/

#endif // _HydrogenBonds_h
