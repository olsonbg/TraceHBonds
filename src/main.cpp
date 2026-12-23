/**
 * \file
 * \brief main()
 */
#include <cstdlib>
#include "CommandLine.h"
#include "TraceHBonds.h"
#include "Thread.h"
#include "queue.h"
#include "WorkerThreads.h"
#include "cpu.h"

/**
 * Flag for being verbose
 */
bool THB_VERBOSE = false;

#ifdef PTHREADS
extern Queue<struct worker_data_s> inQueue;
#endif // PTHREADS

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
	VERBOSE_MSG("Starting " << NumberOfCPUs() << " threads.");

	std::vector<MyThread *>MyThreads;
	for (unsigned int j=0; j != NumberOfCPUs(); ++j)
	{
		// Setup and start a thread.
		MyThreads.push_back( new MyThread() );
		MyThreads.at(j)->start();
	}
#endif

	doArcFile(options.fileData, options.fileTrj, options.fileMols,
	          options.ofPrefix, options.ofSuffix,
	          &options.match,
	          options.rCutoff, options.angleCutoff,
	          options.NumBins, options.flags);

#ifdef PTHREADS
	// Tell the threads to exit.
	// Use a dummy worker_data_s. All that matters is the jobtype. The other
	// parameters are set just to avoid 'uninitialize parameter' warning by
	// the compiler.
	struct worker_data_s wd;
	wd.jobtype = THREAD_JOB_EXIT;
	wd.jobnum  = 0;
	wd.flags = options.flags;
	wd.hydrogens = NULL;
	wd.acceptors = NULL;
	wd.hb = NULL;
	wd.TrjIdx = 0;
	wd.num_threads = NumberOfCPUs();
	wd.rCutoff = 0.0;
	wd.angleCutoff = 0.0;

	for (unsigned int j=0; j != NumberOfCPUs(); ++j) {
		inQueue.push(wd); }

	// Wait for the threads to return.
	for (unsigned int j=0; j != NumberOfCPUs(); ++j) {
		MyThreads.at(j)->join(); }

	while ( !MyThreads.empty() ) {
		delete MyThreads.back();
		MyThreads.pop_back();
	}
#endif

	return(0);
}
