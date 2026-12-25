/**
 * \file
 * \date  24 April 2015
 * \brief Calls worker thread for jobs in queue
 */
#ifndef _WorkerThreads_h
#define _WorkerThreads_h

#ifdef PTHREADS
#include "FrameSelection.h"
#include <vector>
#include <list>
#include <queue>
#include <pthread.h>
#include "Thread.h"
#include "VectorTypes.h"
#include "Point.h"
#include "TraceHBonds.h"
#include "ListOfHBonds.h"
#include "Trace.h"
#include "HydrogenBonds.h"
#include "RemoveDuplicates.h"
#include "Histograms.h"
#include "correlation.h"
#include "freeVolume.h"


/**
 * One pool per process using the shared input and output queues.
 * The caller must finish collecting results before destruction.
 * See @ref pipeline for frame and reader completion order.
 */
class WorkerPool
{
	public:
		/// Start NumberOfCPUs() workers and retain optionsFlags for shutdown jobs.
		explicit WorkerPool(unsigned int optionsFlags);
		/// Queue one exit per worker, join all threads and release them.
		~WorkerPool();
		WorkerPool(const WorkerPool &) = delete;
		WorkerPool &operator=(const WorkerPool &) = delete;

	private:
		unsigned int flags;
		std::vector<MyThread *> threads;
};

/**
 * \anchor JobTypes
 * \name   JobTypes
 *
 * Indicate type of job this worker thread should perform
 */
//**@{*/
const unsigned int THREAD_JOB_HBS              =  1; /**< HBs().                     */
const unsigned int THREAD_JOB_RMDUPS           =  2; /**< RemoveDuplicatesThread().  */
const unsigned int THREAD_JOB_TRACE            =  3; /**< TraceThread().             */
const unsigned int THREAD_JOB_CORR             =  4; /**< CorrelationsThread().      */
const unsigned int THREAD_JOB_LIFETIME         =  5; /**< LifetimeThread().          */
const unsigned int THREAD_JOB_POSITIONS_CAR    =  6; /**< PositionsCAR().            */
const unsigned int THREAD_JOB_CORR_TABLE       =  8; /**< CorrelationsTableThread(). */
const unsigned int THREAD_JOB_SIZEHIST         =  9; /**< makeHistograms().          */
const unsigned int THREAD_JOB_NEIGHBORHIST     = 10; /**< getNeighbors().            */
const unsigned int THREAD_JOB_POSITIONS_LAMMPS = 11; /**< ReadLAMMPSPositions().     */
const unsigned int THREAD_JOB_FREEVOLUME       = 12; /**< freeVolume().              */
const unsigned int THREAD_JOB_PAIRDIST         = 13; /**< PairJob::run().            */
const unsigned int THREAD_JOB_PAUSE            = 90; /**< Pause thread.              */
const unsigned int THREAD_JOB_FAILURE          = 98; /**< stop on failure.           */
const unsigned int THREAD_JOB_EXIT             = 99; /**< Exit thread.               */

/**
 * Job record copied through the queues. Read only the fields selected by
 * jobtype. Copies share pointers. Topology, selections and settings must
 * outlive all frame jobs. The reader transfers each private snapshot and
 * frame result vector to the coordinator through the worker. Postprocessing
 * callers keep their tables and iterator ranges alive until their own
 * results return. See @ref pipeline.
 */
struct worker_data_s
{
	/**
	 * \name
	 * Common to all jobs.
	 */
	//**@{*/
	/** The type of job to run (e.g. THREAD_JOB_HBS)
	 * See the job constants in WorkerThreads.h.
	 */
	unsigned int jobtype;
	struct PairJob *pairJob = nullptr; ///< Borrowed PairDist slot, returned through outQueue.
	//**@}*/

	/**
	 * \name
	 * Common to all jobs. Used for loops which are split between more than one
	 * thread.  e.g.  \c "for(i=jobnum; i < end ; i += num_threads)"
	 */
	//**@{*/
	/** Job number, 0..\p num_threads - 1 */
	unsigned int jobnum;

	/** Total number of threads this jobs has been split into */
	unsigned int num_threads;
	//**@}*/

	/** flags set from command line options. */
	unsigned int flags;
	//**@}*/

	/**
	 * \name
	 *
	 * Frame inputs and results for HBs() and freeVolume().
	 */
	//**@{*/
	std::vector<struct HydrogenBond *> *hb; ///< Frame result vector drained and deleted by the coordinator.
	Point cell; ///< Copy of this frame’s box lengths in angstroms.
	std::vector<struct thbAtom *>*hydrogens; ///< Borrowed hydrogen selection.
	std::vector<struct thbAtom *>*acceptors; ///< Borrowed acceptor selection.
	unsigned int TrjIdx; ///< Zero-based history slot or volume source index, or queued count in reader results.
	double rCutoff; ///< Maximum H–A distance in angstroms.
	double angleCutoff; ///< Minimum D–H–A angle in degrees.
	FreeVolumeOptions volume; ///< Copy of the sampling policy with borrowed radii.
	//**@}*/

	/** \name
	 *
	 * Used for calls to TraceThread(), makeHistograms(), and
	 * RemoveDuplicatesThread(). See their respective functions for a
	 * description of these variables.
	 */
	//**@{*/
	struct HydrogenBondIterator_s *HBit; ///< Borrowed bond range for one frame.
	std::vector<ListOfHBonds *> *HBStrings; ///< Chains for tracing or histogram analysis.
	struct Histograms_s *Histogram; ///< Destination for frame statistics.

	//**@}*/

	/** \name
	 *
	 * Used for CorrelationsThread(), CorrelationsTableThread() and
	 * LifetimeThread(). See their respective functions for a description of
	 * these variables.
	 */
	//**@{*/
	vvui *vvuiC; ///< Continuous counts by pair and lag.
	vvui *vvuiI; ///< Intermittent counts by pair and lag.
	vd *vdC; ///< Continuous correlation by lag.
	vd *vdI; ///< Intermittent correlation by lag.
	std::vector< std::vector<bool> > *b; ///< Presence table indexed by frame-zero pair and frame ID.
	std::vector<struct HydrogenBondIterator_s> *TrjIdx_iter; ///< Borrowed chronological array of bond ranges.
	unsigned int numHBs; ///< Number of tracked pairs from frame zero.
	unsigned int fcutoff; ///< Correlation window in frames, half the trajectory length rounded down.
	//**@}*/

	/** \name
	 * Reader inputs. Only the frame snapshot is released by collectFrames().
	 */
	//**@{*/
	const char *filename; ///< Borrowed trajectory path.
	const FrameSelection *selection = nullptr; ///< Reader borrows immutable command-line selection.
	const LammpsAtomIndex *lammpsIndex = nullptr; ///< Borrowed topology lookup for the LAMMPS reader.
	bool outputOK = true; ///< Frame-local output status returned to the collector.
	bool readerOK = true; ///< Reader completion status, independent of the frame count.
	std::vector<struct thbAtom *> *atom; ///< Borrowed topology in snapshot order.
	struct PBC *Cell; ///< Box history owned by the coordinator, written by the reader.
	std::vector<Point> *coordinates; ///< Immutable frame snapshot released by collectFrames after the job returns.
	bool saveMemory; ///< Skip retained atom history and donor–acceptor distance storage.
	//**@}*/
};

#endif // PTHREADS
#endif // _WorkerThreads.h
