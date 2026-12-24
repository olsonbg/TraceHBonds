#ifndef TRACEHBONDS_COMMANDLINE_H
#define TRACEHBONDS_COMMANDLINE_H

#include "TraceHBonds.h"

enum class CommandLineMode { Combined, FreeVolume, HydrogenBonds };

int RunCommandLine(int argc, char *argv[], CommandLineMode mode);

struct CommandLineOptions
{
	// Paths and output names borrow storage from argv.
	const char *atomRadiiFile = nullptr;
	char *fileData = nullptr;
	char *fileTrj = nullptr;
	char *fileMols = nullptr;
	char *ofPrefix = nullptr;
	char *ofSuffix = nullptr;
	FreeVolumeOptions volume;
	double rCutoff = 0.0;
	double angleCutoff = 180.0;
	unsigned int NumBins = 0;
	unsigned int flags = 0;
	HydrogenBondMatching match;
};

// Parse once at startup with fresh options. getopt_long uses process-wide state.
int ParseCommandLine(int argc, char *argv[], CommandLineOptions &options, CommandLineMode mode);
int ValidateCommandLine(char *programName, const CommandLineOptions &options, CommandLineMode mode);
void PrintCalculationSummary(const CommandLineOptions &options);

#endif
