// Linked only into the controlled PairDist regression binary.
#include "PairJob.h"
#include "WorkerThreads.h"
#include "queue.h"
#include <cassert>
#include <future>
#include <iostream>

extern Queue<worker_data_s> outQueue;

void publishPairResult(worker_data_s work)
{
	static std::promise<void> second;
	assert(work.jobtype == THREAD_JOB_PAIRDIST);
	assert(work.pairJob->frame.coordinates.empty());
	// The coordinator may immediately reuse the slot after push.
	const auto number = work.pairJob->frame.number;
	if (number == 1) {
		second.get_future().wait();
		std::cerr << "Returning frame 1 after frame 2\n";
	}
	outQueue.push(work);
	if (number == 2)
		second.set_value();
}
