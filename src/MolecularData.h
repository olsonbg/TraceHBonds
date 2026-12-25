/**
 * \file
 * \author Brian G. Olson
 * \brief Molecular topology and periodic cells shared by both calculations.
 */
#ifndef TRACEHBONDS_MOLECULARDATA_H
#define TRACEHBONDS_MOLECULARDATA_H

#include <string>
#include <vector>
#include "Point.h"

/**
 *
 * Structure to hold parameters for the periodic boundry conditions of all
 * frames(snapshots) in a trajectory.
 *
 * Only periodic boundry conditions with all 90 degree angles are
 * supported.
 *
 **/
struct PBC
{
	std::vector<class Point> p;      /**< x,y, and z dimensions          */
	std::vector<class Point> angles; /**< alpha, beta, and gamma angles  */

	unsigned int frames;             /**< Number of queued frames */
	std::vector<size_t> sourceFrames; ///< One-based positions for filtered hydrogen-bond output.

	/// Translate a dense history slot after reader and job completion.
	size_t sourceNumber(unsigned int slot) const
	{
		return sourceFrames.empty() ? size_t(slot) + 1 : sourceFrames.at(slot);
	}

	// Assign default values
	public:
	PBC() { frames = 0; }
};

/**
 * Structure to hold bonds
 **/
struct thbBond
{
	struct thbAtom *A;      /**< Atom participating in this bond */
	struct thbAtom *B;      /**< Atom participating in this bond */
	int Order;              /**< Bond order */
	unsigned int A_ID;      /**< Atom ID participating in this bond (LAMMPS) */
	unsigned int B_ID;      /**< Atom ID participating in this bond (LAMMPS) */
};


/**
 * Structure to hold molecule information
 **/
struct thbMolecule
{
	std::string Name; ///< Molecule name from the topology.
	/** All atoms associated in this molecule **/
	std::vector<struct thbAtom *> atoms;
	std::vector<struct thbBond *> bonds; ///< References to topology bonds.
};

/**
 * Structure to hold atom information
 **/
struct thbAtom
{
	/**
	 * Optional coordinate history in frame order. Only the reader accesses
	 * this vector as it grows. Frame workers use worker_data_s::coordinates.
	 * Dedicated FreeVolume always omits this history.
	 */
	std::vector<class Point> p;

	// These should not change with different frames(snapshots).
	unsigned int ID;              /**< Unique ID of this atom                */
	unsigned int snapshotIndex;   /**< Zero-based topology slot fixed before dispatch   */
	std::string Type;             /**< Type of atom (E.g., "C", "H", "N")    */
	std::string Name;             /**< Unique name of atom                   */
	std::string Residue;          /**< Residue this atom belongs to          */
	unsigned int ResidueNum;      /**< Residue number which this atom belongs*/
	struct thbMolecule *Molecule; /**< Molecule to which this atom belongs   */
	std::string ForceField;       /**< Forcefield used for this atom         */
	unsigned int AtomTypeID;      /**< Atom type, mass #, from LAMMPS */
	/**
	 * How many times this atom can contribute to hydrogen bonding
	 **/
	unsigned int HydrogenBondMax;
	/** Bonds this atom participates in */
	std::vector<struct thbBond *> Bonds;

	/**
	 * \name Atoms connected to this one.
	 **/
	/**@{*/

	/** All atoms connected to this one */
	std::vector<struct thbAtom *> ConnectedAtom;
	/** Name of all atoms connected to this one */
	std::vector<std::string>  ConnectedAtomName;
	/** Residue of all atom connected to this one */
	std::vector<std::string>  ConnectedAtomResidue;
	/** Residue number of all atom connected to this one */
	std::vector<unsigned int> ConnectedAtomResidueNum;
	/** Bond order of all atom connected to this one */
	std::vector<float>        ConnectedAtomBondOrder;
	/**@}*/

	// Assign default values
	public:
	thbAtom() { HydrogenBondMax = 0; }
};

#endif
