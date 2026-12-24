/** @file
 * @brief Frame-zero pair histories.
 */
#include "Lifetime.h"

void
Lifetime(std::vector< std::vector<bool> >*b,  HBVecIter *TrjIdx_iter )
{
	// Frame groups can arrive in any order. Only frame zero defines the
	// pairs to track, even when a later frame contains more bonds.
	const unsigned int NumFrames = TrjIdx_iter->size();
	const unsigned int NumHBsInFrameZero = NumFrames == 0 ? 0 :
		TrjIdx_iter->at(0).end - TrjIdx_iter->at(0).begin;

	if (THB_VERBOSE) {
		unsigned int maximum = 0;
		for (const auto &frame : *TrjIdx_iter) {
			const unsigned int count = frame.end - frame.begin;
			if (count > maximum)
				maximum = count;
		}
		VERBOSE_MSG("\tMaximum number of Hydrogen bonds in a frame: " << maximum);
	}

	b->assign(NumHBsInFrameZero, std::vector<bool>(NumFrames,false));
	if (NumHBsInFrameZero == 0)
		return;

#ifdef PTHREADS
	for( unsigned int jobnum=0; jobnum < NumberOfCPUs(); ++jobnum)
	{
		struct worker_data_s wd;
		wd.jobtype = THREAD_JOB_LIFETIME;
		wd.jobnum = jobnum;
		wd.num_threads = NumberOfCPUs();
		wd.TrjIdx_iter = TrjIdx_iter;

		wd.b = new std::vector< std::vector<bool> >(NumHBsInFrameZero,
		                                            std::vector<bool>(NumFrames,false));

		inQueue.push(wd);
	}

	// Get the results back from the worker threads.
	struct worker_data_s wd[NumberOfCPUs()];
	for( unsigned int jobnum=0; jobnum < NumberOfCPUs(); ++jobnum) {
		wd[jobnum] = outQueue.pop(); }

	// Merge the results, if any b->at(i).at(j) is true, set it.
	for ( unsigned int i=0; i < NumHBsInFrameZero; ++i ) {
		for ( unsigned int j=0; j < NumFrames; ++j ) {
			for ( unsigned int t=0; t < NumberOfCPUs(); ++t ) {
				if ( wd[t].b->at(i).at(j) ) {
					b->at(i).at(j) = true;
					break;
				}
			}
		}
	}

	for ( unsigned int i=0; i < NumberOfCPUs(); ++i ) {
		delete wd[i].b; }
#else
	LifetimeThread( b, TrjIdx_iter );
#endif // PTHREADS
}

void
LifetimeThread(std::vector< std::vector<bool> >*b,  HBVecIter *TrjIdx_iter,
               unsigned int NumThreads, unsigned int ThreadID)
{
	HBVec::iterator iter_hb;
	HBVec::iterator iter_begin;
	HBVec::iterator iter_end;

	unsigned int NumFrames = TrjIdx_iter->size();
	const auto &first = TrjIdx_iter->at(0);
	const unsigned int NumHBsInFrameZero = first.end - first.begin;

	for( unsigned int h=ThreadID; h < NumHBsInFrameZero; h += NumThreads)
	{
		const auto *pair = first.begin[h];
		b->at(h).at(0) = true;
		for( unsigned int f=1; f < NumFrames; ++f )
		{
			// The range of hydrogen bonds in frame f.
			iter_begin = TrjIdx_iter->at( f ).begin;
			iter_end   = TrjIdx_iter->at( f ).end;

			for(iter_hb = iter_begin ; iter_hb < iter_end; ++iter_hb )
			{
				if ( ((*iter_hb)->hydrogen == pair->hydrogen) &&
				     ((*iter_hb)->acceptor == pair->acceptor) )
				{
					// This matched the hydrogen bond in the first frame.
					b->at(h).at(f) = true;
					break;
				}
			}
		}
	}
}
