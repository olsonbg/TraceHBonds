#ifndef TRACEHBONDS_COMMANDLINE_H
#define TRACEHBONDS_COMMANDLINE_H

#include "TraceHBonds.h"

struct CommandLineOptions
{
	// Paths and output names borrow storage from argv.
	char *fileData = nullptr;
	char *fileTrj = nullptr;
	char *fileMols = nullptr;
	char *ofPrefix = nullptr;
	char *ofSuffix = nullptr;
	double rCutoff = 0.0;
	double angleCutoff = 180.0;
	unsigned int NumBins = 0;
	unsigned int flags = 0;
	HydrogenBondMatching match;
};

// Parse once at startup with fresh options. getopt_long uses process-wide state.
int ParseCommandLine(int argc, char *argv[], CommandLineOptions &options);
int ValidateCommandLine(char *programName, const CommandLineOptions &options);
void PrintCalculationSummary(const CommandLineOptions &options);

#endif
