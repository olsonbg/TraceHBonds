/**
 * \file
 * \date  20 April 2015
 * \brief Read Discover car/mdf file pairs
 */
#ifndef _ReadCarMdf_h
#define _ReadCarMdf_h
#include "FrameSelection.h"
#include <boost/iostreams/filtering_stream.hpp>
// #include <boost/iostreams/device/file.hpp>
// #include <boost/iostreams/copy.hpp>
// #include <boost/iostreams/filter/gzip.hpp>
// #include <boost/iostreams/filter/bzip2.hpp>
#include <vector>
#include <string>

/// Companion topology used by the reader and output protection.
std::string MdfPath(const char *filename);
#include <math.h>
#include "OpenFile.h"
#include "MolecularData.h"

/**
 * Read Discover MDF file.
 *
 * Reads atoms connections, and molecule and residue information from MDF file.
 *
 * \param[in]     in      boost filtering_stream previously setup for file
 * \param[in,out] atom    atom vector containing description of all atoms
 * @param[out] molecule   Molecules assembled from MDF rows
 * @param[in] filename    Input name for line diagnostics
 *
 * \return \c TRUE on success, \c FALSE otherwise
 */
bool ReadMdf(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
             std::vector<struct thbAtom *> *atom,
             std::vector<struct thbMolecule *> *molecule, const char *filename);

/**
 * Read connections from MDF file
 *
 * Calls openfile(), then ReadMdf()
 *
 * \param[in]     filename   Name of file to open
 * \param[in,out] atom       vector containing description of all atoms
 * @param[out] molecules  Molecules from ReadMdf()
 * @param[out] bonds      Topology bonds between atoms
 *
 * \return \c TRUE on success, \c FALSE otherwise
 */
bool ConnectionsMDF(const char *filename,
                    std::vector<struct thbAtom *> *atom,
                    std::vector<struct thbMolecule *> *molecules,
                    std::vector<struct thbBond *> *bonds);
/**
 * CAR/ARC
 *   - calls openfile()
 *   - Loops over all frames
 *      - calls ReadCar() to get next frame
 *      - Queue a frame snapshot for HBs. Retain atom history separately
 *        when postprocessing needs it.
 *
 * \param[in] filename        Name of CAR/ARC file
 * \param[out] atom           atom vector containing description of all atoms
 * \param[out] Cell           periodic boundary conditions read from file
 * \param[in]  hydrogens      Vector containing all hydrogens that may hydrogen
 *                            bond
 * \param[in]  acceptors      Vector containing all atoms that may act as
 *                            hydrogen bond acceptors
 * \param[in]  rCutoff        H–A cutoff in angstroms
 * \param[in]  angleCutoff    D–H–A threshold in degrees
 * \param[in]  SaveMemory     Bool stating memory saving routines can be used
 * \param[in]  flags          Forward the angle policy to each frame worker
 * @param selection File positions to queue after validation.
 * @return False for open, decoding, empty trajectory or frame errors.
 * Earlier complete frames remain queued. See @ref pipeline.
 */
bool PositionsCAR(const char *filename,
                  std::vector<struct thbAtom *> *atom,
                  struct PBC *Cell,
                  std::vector<struct thbAtom *> *hydrogens,
                  std::vector<struct thbAtom *> *acceptors,
                  double rCutoff, double angleCutoff, bool SaveMemory, unsigned int flags,
                  const FrameSelection &selection = {});

#endif

