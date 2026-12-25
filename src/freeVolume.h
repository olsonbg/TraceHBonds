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
#include <ostream>
#include <string>
#include "MolecularData.h"

namespace freevolume {
/// Publish one complete reader or worker message without holding a lock during calculation.
void console(std::ostream &stream, const std::string &message);
}

/// Per-run LAMMPS type mapping. Complete setup before publishing frame jobs.
struct AtomRadii
{
	std::map<unsigned int, double> byType; ///< Radius in angstroms keyed by LAMMPS atom type.
	std::vector<double> cutoffSquared; ///< Squared atom plus probe radii in snapshot order (square angstroms).
	double maxCutoff = 0.0; ///< Largest exclusion distance in angstroms for grid construction.

	/**
	 * Read a fresh mapping from path. Each nonblank row must contain a
	 * unique positive integer type ID and a finite positive radius in angstroms.
	 * @return False on open, read or format error or an empty mapping.
	 * Discard partially loaded data after failure.
	 */
	bool load(const char *path);
	/**
	 * Build exclusion distances from atoms in topology order and probe in angstroms.
	 * @return False after reporting all missing type IDs. Dispatch only on success.
	 */
	bool prepare(const std::vector<thbAtom *> &atoms, double probe);
};

/**
 * Frame settings. Defaults here support the legacy executable.
 * Dedicated FreeVolume defaults to 10,000,000 draws and cell-only output.
 * Its positive limit (1 through INT_MAX) applies separately to each
 * cell and each numerically integrated group. See @ref sampling.
 */
struct FreeVolumeOptions
{
	const struct OutputPolicy *output = nullptr; ///< Borrowed until frame completion.
	class FreeVolumeJson *json = nullptr; ///< Borrowed synchronized output for selected frames.
	const AtomRadii *radii = nullptr; ///< Borrowed from RunCommandLine(), immutable during frame processing.
	double probeRadius = 0.75; ///< Finite positive radius in angstroms. Values outside 0.1–3.0 trigger a warning.
	unsigned int maxSamples = 0; ///< Draw budget per estimate. Zero means uncapped legacy sampling.
	bool cellConfidence = false; ///< Use the Chernoff test for FFV instead of relative change.
	bool analyzePockets = true; ///< Group sites and write JSON. Dedicated users opt in with --analyze-pockets.
};

/**
 * Append connected components in depth-first order, preserving site order
 * within each traversal. See @ref pockets.
 * @param cell Orthorhombic side lengths in angstroms.
 * @param probe Probe radius in angstroms.
 * @param sites Accessible centers in sampling order.
 * @param[out] groups Destination for copies of grouped sites.
 * @param indexed Use the periodic index when possible, or request legacy scanning with false.
 * @return Candidate pair checks in indexed mode, zero for legacy scanning.
 */
unsigned long long groupFreeVolume(Point cell, double probe, std::vector<Point> *sites,
                                   std::vector<std::vector<Point>> *groups, bool indexed);

/**
 * Estimate @ref sampling "whole-cell FFV" and optionally integrate pockets.
 * Print one-based frame reports. Pocket analysis writes fv-FreeVolumeN.json
 * with the same one-based frame number N.
 * @param atom Borrowed topology in snapshot order.
 * @param coordinates Immutable private frame snapshot valid until job completion.
 * @param cell Periodic box side lengths in angstroms.
 * @param TrjIdx Zero-based chronological frame ID.
 * @param options Per-frame policy with prepared radii that outlive the job.
 * @return False on a per-frame output failure. Combined JSON is checked at publication.
 */
bool freeVolume( std::vector<thbAtom *> *atom,
                 const std::vector<Point> &coordinates,
                 Point cell,
                 unsigned int TrjIdx, FreeVolumeOptions options);

#endif // _freevolume_h
