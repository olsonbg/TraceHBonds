/**
 * \file
 * \brief main()
 */
#include <cstdlib>
#include "CommandLine.h"
#include "TraceHBonds.h"
#include "WorkerThreads.h"

/**
 * main function
 */
int main(int argc, char *argv[])
{
	CommandLineOptions options;
	int status = ParseCommandLine(argc, argv, options);
	if (status != EXIT_SUCCESS)
		return status;
	status = ValidateCommandLine(argv[0], options);
	if (status != EXIT_SUCCESS)
		return status;
	PrintCalculationSummary(options);

#ifdef PTHREADS
	WorkerPool workers(options.flags);
#endif

	doArcFile(options.fileData, options.fileTrj, options.fileMols,
	          options.ofPrefix, options.ofSuffix,
	          &options.match,
	          options.rCutoff, options.angleCutoff,
	          options.NumBins, options.flags);

	return(0);
}
