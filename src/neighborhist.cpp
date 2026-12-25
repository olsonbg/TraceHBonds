#include "ListOfHBonds.h"
#include "MessageDefines.h"
#include "Trace.h"
#include "neighborhistPrint.h"
#include "neighborhist.h"

void neighborhist(OutputStatus &output, unsigned int NumFramesInTrajectory,
                  char *ofPrefix, char *ofSuffix,
                  struct PBC *Cell,
                  std::vector<ListOfHBonds *>*HBStrings)
{
	time_t timer = time(NULL);
	unsigned int TrjIdx;


	// Make histograms.

	VERBOSE_MSG("Generating size histograms.");
	std::vector<struct Histograms_s> Histograms(NumFramesInTrajectory);

	VERBOSE_MSG("Generating neighbor histograms.");
	for( TrjIdx = 0 ; TrjIdx < NumFramesInTrajectory; ++TrjIdx ) {
		Histograms.at(TrjIdx).TrjIdx = TrjIdx;

#ifdef PTHREADS
		struct worker_data_s wd;
		wd.jobtype     = THREAD_JOB_NEIGHBORHIST;
		wd.jobnum      = TrjIdx;
		wd.HBStrings   = HBStrings;
		wd.Cell        = Cell;
		wd.Histogram   = &( Histograms.at(TrjIdx) );

		inQueue.push(wd);
#else
		getNeighbors( &(Histograms.at(TrjIdx)), HBStrings, Cell );
#endif
	}

#ifdef PTHREADS
	// Wait for all the worker threads to finish.
	for( TrjIdx = 0 ; TrjIdx != NumFramesInTrajectory; ++TrjIdx ) {
		outQueue.pop();

		if (  (difftime(time(NULL),timer) > 1.0) ||
		      ((TrjIdx+1)==NumFramesInTrajectory)  )
		{
			VERBOSE_RMSG("\tFrame "
			             << TrjIdx+1
			             <<"/"
			             << NumFramesInTrajectory
			             << ".");
			timer = time(NULL);
		}
	}
#endif
	VERBOSE_MSG("");

	auto save = [&](const char *label, auto write) {
		std::stringstream path;
		path << ofPrefix << label << ofSuffix;
		std::ofstream out;
		output.open(out, path.str());
		if (out.is_open())
		{
			BRIEF_MSG("\tSaving " << path.str() << ".");
			write(out);
		} else if (!output.enabled()) {
			BRIEF_MSG("ERROR: Can not save file!");
		}
		output.finish(out, path.str());
	};
	save("-NN-AllFrames", [&](std::ofstream &out) { Print_AllFrames(&out, &Histograms, *Cell); });
	save("-NN-Combined", [&](std::ofstream &out) { Print_CombineFrames(&out, &Histograms); });
	save("-NN-only", [&](std::ofstream &out) { Print_CombineChains(&out, &Histograms); });
}
