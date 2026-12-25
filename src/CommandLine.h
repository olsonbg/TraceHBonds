/** @file
 * @brief Shared command-line parsing and dispatch for TraceCore.
 */
#ifndef TRACEHBONDS_COMMANDLINE_H
#define TRACEHBONDS_COMMANDLINE_H

#include "TraceHBonds.h"

/// Select legacy combined, dedicated FreeVolume or dedicated TraceHBonds behavior.
enum class CommandLineMode {
	Combined,     ///< TraceHBondsLegacy with the original option set.
	FreeVolume,   ///< LAMMPS only, with explicit atom radii.
	HydrogenBonds ///< TraceHBonds with periodic angles.
};

/**
 * Parse, validate and run one invocation. The process-wide getopt state,
 * verbosity flag and queues require a single invocation at a time.
 * Standalone --version prints to stdout before input validation or worker startup.
 * @param argc Argument count including the program name.
 * @param argv Writable process arguments kept alive through worker shutdown.
 * @param mode Entry point policy for options, geometry and error reporting.
 * @return 0 for --version, 1 on help or invalid arguments. Dedicated tools propagate
 * doArcFile() failures and return 0 on success, including zero bonds.
 * Combined mode returns 0 after dispatch even if the reader failed.
 */
int RunCommandLine(int argc, char *argv[], CommandLineMode mode);

/// Startup settings. Path and output name pointers borrow argument storage.
struct CommandLineOptions
{
	bool overwrite = false; ///< Allow replacement of eligible analysis files.
	const char *jsonFile = nullptr; ///< Optional combined FreeVolume result.
	const char *atomRadiiFile = nullptr; ///< Required type-to-radius file for FreeVolume.
	char *fileData = nullptr; ///< CAR/ARC input or LAMMPS topology.
	char *fileTrj = nullptr; ///< LAMMPS trajectory, paired with a molecule source.
	LammpsMoleculeSource moleculeSource; ///< LAMMPS membership policy.
	char *ofPrefix = nullptr; ///< Hydrogen-bond output prefix.
	char *ofSuffix = nullptr; ///< Hydrogen-bond output suffix.
	FrameSelection selection; ///< File positions to dispatch.
	FreeVolumeOptions volume; ///< Sampling policy copied into each frame job.
	double rCutoff = 0.0; ///< H–A distance cutoff in angstroms.
	double angleCutoff = 180.0; ///< Minimum D–H–A angle in degrees.
	unsigned int NumBins = 0; ///< Histogram bin count, zero for automatic sizing.
	unsigned int flags = 0; ///< Calculation and output bits from Flags.
	HydrogenBondMatching match; ///< Hydrogen and acceptor force-field selections.
};

/**
 * Parse argc and argv once with getopt_long into fresh options for mode.
 * @return 0 to continue, 1 for help, invalid options or missing FreeVolume inputs.
 */
int ParseCommandLine(int argc, char *argv[], CommandLineOptions &options, CommandLineMode mode);
/**
 * Check required inputs and mode combinations and enable requested verbosity.
 * Use programName for help. File contents are checked later.
 * @return 0 on success or 1 after a diagnostic.
 */
int ValidateCommandLine(char *programName, const CommandLineOptions &options, CommandLineMode mode);
/// List the selected calculations when verbose output is enabled.
void PrintCalculationSummary(const CommandLineOptions &options);

#endif
