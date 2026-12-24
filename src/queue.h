/**
 * \file
 * \author Brian G. Olson
 * \date   27 April 2015
 * \brief  Setup queue of jobs for threads to work on
 *
 */
#ifndef _queue_h
#define _queue_h

#ifdef PTHREADS
#include <queue>
#include <pthread.h>


/**
 * \class MutexCondition
 * \brief MutexCondition
 */
class MutexCondition {
	protected:
		pthread_mutex_t m; /**< Mutex for locking           */
		pthread_cond_t  c; /**< Cond for wait and broadcast */

	public:
		/**
		 * Constructor
		 */
		MutexCondition();
		/**
		 * destructor
		 */
		~MutexCondition();
		/**
		 * lock
		 */
		void lock();
		/**
		 * unlock
		 */
		void unlock();
		/**
		 * wait
		 */
		void wait();
		/**
		 * broadcast
		 */
		void broadcast();
};

/**
 * Mutex for locking threads
 */
class lock {
	MutexCondition &mc;
	public:
	/**
	 * Constructor, sets mutex lock
	 */
	lock(MutexCondition &mc);
	/**
	 * Destructor, removes mutex lock (unlocks)
	 */
	~lock();
};

/**
 * Simple queuing system for threads
 */
template <typename T>
class Queue {
	private:
		MutexCondition QueueMC;
		std::queue<T> queue;
	public:
		Queue();
		~Queue();
		/**
		 * Copy a job into the input or completion queue in WorkerThreads.cpp.
		 * The copy shares the original pointers. See worker_data_s.
		 */
		void push(T work);

		/**
		 * Wait for and remove the next job from this queue.
		 */
		T pop();
};

#endif // PTHREADS
#endif // _queue_h
