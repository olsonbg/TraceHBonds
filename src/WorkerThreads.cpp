#include "FreeVolumeProfile.h"
/**
 * \file
 * \date  24 April 2015
 * \brief Defines inQueue and outQueue
 */
#include "queue.h"
#include "cpu.h"
#include "WorkerThreads.h"
#include "PairJob.h"

#ifdef PTHREADS

/**
 * Queue for starting jobs.
 */
Queue<struct worker_data_s> inQueue;

/**
 * Queue of completed jobs.
 */
Queue<struct worker_data_s> outQueue;

WorkerPool::WorkerPool(unsigned int optionsFlags) : flags(optionsFlags)
{
	VERBOSE_MSG("Starting " << NumberOfCPUs() << " threads.");

	for (unsigned int j=0; j != NumberOfCPUs(); ++j)
	{
		// Setup and start a thread.
		threads.push_back( new MyThread() );
		threads.at(j)->start();
	}
}

WorkerPool::~WorkerPool()
{
	// Tell the threads to exit.
	// Use a dummy worker_data_s. All that matters is the jobtype. The other
	// parameters are set just to avoid 'uninitialize parameter' warning by
	// the compiler.
	struct worker_data_s wd;
	wd.jobtype = THREAD_JOB_EXIT;
	wd.jobnum  = 0;
	wd.flags = flags;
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
		threads.at(j)->join(); }

	while ( !threads.empty() ) {
		delete threads.back();
		threads.pop_back();
	}
}

void *MyThread::run()
{
	struct worker_data_s wd;
	while ( 1 )
	{
		wd = inQueue.pop();

#ifdef THB_PROFILE_FREEVOLUME
		const auto start = fvprofile::Clock::now();
#endif
		switch (wd.jobtype)
		{
			case THREAD_JOB_HBS:
				HBs( wd.hb,
				     wd.cell,
				     wd.hydrogens,
				     wd.acceptors,
				     wd.coordinates, wd.saveMemory,
				     wd.TrjIdx,
				     wd.rCutoff,
				     wd.angleCutoff, (wd.flags & Flags::PERIODIC_ANGLES) != 0 );
				break;
			case THREAD_JOB_RMDUPS:
				RemoveDuplicatesThread( *wd.HBit );
				break;
			case THREAD_JOB_TRACE:
				TraceThread( wd.HBStrings, wd.HBit );
				break;
			case THREAD_JOB_SIZEHIST:
				makeHistograms( wd.Histogram, wd.HBStrings, wd.TrjIdx );
				break;
			case THREAD_JOB_NEIGHBORHIST:
				getNeighbors( wd.Histogram, wd.HBStrings, wd.Cell );
				break;
			case THREAD_JOB_CORR:
				CorrelationsThread( wd.vdC,wd.vdI,
				                    wd.vvuiC, wd.vvuiI,
				                    wd.num_threads, wd.jobnum );
				break;
			case THREAD_JOB_CORR_TABLE:
				CorrelationsTableThread( wd.b,
				                         wd.vvuiC, wd.vvuiI,
				                         wd.numHBs, wd.fcutoff,
				                         wd.num_threads, wd.jobnum );
				break;
			case THREAD_JOB_LIFETIME:
				LifetimeThread( wd.b, wd.TrjIdx_iter,
				                wd.num_threads, wd.jobnum);
				break;
			case THREAD_JOB_POSITIONS_CAR:
				wd.readerOK = PositionsCAR( wd.filename, wd.atom, wd.Cell,
				              wd.hydrogens, wd.acceptors,
				              wd.rCutoff, wd.angleCutoff,
				              wd.saveMemory, wd.flags, *wd.selection);
				wd.TrjIdx = wd.Cell->frames;
				break;
			case THREAD_JOB_POSITIONS_LAMMPS:
				wd.readerOK = ReadLAMMPSPositions(
				                     wd.filename, wd.atom, *wd.lammpsIndex, wd.Cell,
				                     wd.hydrogens, wd.acceptors,
				                     wd.rCutoff, wd.angleCutoff,
				                     wd.saveMemory, wd.flags, wd.volume, *wd.selection);
				wd.TrjIdx = wd.Cell->frames;
				break;
			case THREAD_JOB_FREEVOLUME:
				wd.outputOK = freeVolume( wd.atom, *wd.coordinates, wd.cell, wd.TrjIdx, wd.volume );
				break;
			case THREAD_JOB_PAIRDIST:
				wd.pairJob->run();
				break;
			case THREAD_JOB_FAILURE:
				break;
			case THREAD_JOB_EXIT:
				return NULL;
				break;
			default:
				break;
		}

#ifdef THB_PROFILE_FREEVOLUME
		if ((wd.jobtype == THREAD_JOB_FREEVOLUME || wd.jobtype == THREAD_JOB_POSITIONS_LAMMPS)
		    && (wd.flags & Flags::FREEVOLUME) && wd.volume.maxSamples)
			std::fprintf(stderr, "\nFV_JOB reader=%d busy_s=%.9f\n",
			             wd.jobtype == THREAD_JOB_POSITIONS_LAMMPS,
			             fvprofile::Seconds(fvprofile::Clock::now() - start).count());
#endif
#ifdef THB_TEST_PAIR_ORDER
		// Standalone regression driver forces frame two to return before frame one.
		extern void publishPairResult(worker_data_s);
		publishPairResult(wd);
#else
		outQueue.push(wd);
#endif
	}
	return NULL;
}

#endif // PTHREADS
