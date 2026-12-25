/** @file
 * @brief Coordinate topology setup, frame jobs and postprocessing.
 */
#include "FreeVolumeProfile.h"
#include "help.h"
#include "OutputFormat.h"
#include "OutputStatus.h"
#include "TraceHBonds.h"
#include "queue.h"
#include "WorkerThreads.h"
#include "cpu.h"
#include "Trace.h"
#include "RemoveDuplicates.h"
#include "sizehist.h"
#include "Structure.h"
#include "correlation.h"
#include "neighborhist.h"
#include "deleteVectorPointers.h"

extern bool THB_VERBOSE;

#ifdef PTHREADS
extern Queue<struct worker_data_s> inQueue;
extern Queue<struct worker_data_s> outQueue;
#endif

/// Frame-grouped hydrogen-bond pointers.
typedef std::vector<struct HydrogenBond *> HBVec;
/// Bond ranges indexed by chronological frame ID.
typedef std::vector<struct HydrogenBondIterator_s> HBVecIter;


// Used with remove_if()
/// Delete one atom and return true for removal from its container.
bool deleteAtom( struct thbAtom *atom ) {
	// delete atom->Molecule;
	delete atom;
	return true;
}

namespace {

// Reader and frame jobs borrow these vectors from doArcFile.
/// Storage local to doArcFile(). Jobs borrow its vectors through the final completion barrier.
struct Topology
{
	LammpsAtomIndex lammpsIndex;
	std::vector<struct thbAtom     *> atom;
	std::vector<struct thbMolecule *> molecules;
	std::vector<struct thbBond     *> bonds;
	std::vector<struct thbAtom *> hydrogens;
	std::vector<struct thbAtom *> acceptors;
};

/// Release owned objects after all jobs borrowing the topology have finished.
void releaseTopology(Topology &topology)
{
	DeleteTopology(topology.bonds, topology.molecules, topology.atom);
}

/// Read connectivity and prepare selections before the reader can publish frames.
bool prepareTopology(Topology &topology, char *ifilename, char *fileTrj,
                     LammpsMoleculeSource moleculeSource, HydrogenBondMatching *match, unsigned int flags)
{
	topology.atom.reserve(50000);
	DEBUG_MSG("Capacity/size of atom : " << topology.atom.capacity() << "/" << topology.atom.size());
	// Get Atoms and their connections.
	if ( fileTrj == NULL ) {
		if ( !ConnectionsMDF( ifilename, &topology.atom, &topology.molecules, &topology.bonds ) ) {
			return false; }
	} else {
		if ( !ReadLAMMPSConnections( ifilename, moleculeSource, &topology.atom,
		                             topology.lammpsIndex, &topology.molecules, &topology.bonds ) ) {
			VERBOSE_MSG("Failed reading connections from LAMMPS file.");
			return false; }
	}

	topology.hydrogens.reserve(topology.atom.size()/2);
	topology.acceptors.reserve(topology.atom.size()/2);

	VERBOSE_MSG("");

	// Do not need to get hydrogen bond elements if only calculating free
	// volume.
	if ( (flags&(Flags::FREEVOLUME)) == 0)
		getHydrogenBondElements( &topology.atom, &topology.hydrogens, &topology.acceptors, match );
	return true;
}

#ifdef PTHREADS
/// Queue one reader with borrowed topology and options. Return before trajectory I/O completes.
void dispatchReader(Topology &topology, PBC *Cell, char *ifilename, char *fileTrj,
                    double rCutoff, double angleCutoff, bool SaveMemory,
                    unsigned int flags, FreeVolumeOptions volume, const FrameSelection &selection)
{
	struct worker_data_s wd;

	if ( fileTrj == NULL ) {
		wd.jobtype     = THREAD_JOB_POSITIONS_CAR;
		wd.filename    = ifilename;
	}
	else {
		wd.jobtype     = THREAD_JOB_POSITIONS_LAMMPS;
		wd.filename    = fileTrj;
		wd.lammpsIndex = &topology.lammpsIndex;
	}

	wd.jobnum      = 1;
	wd.num_threads = NumberOfCPUs();
	wd.atom        = &topology.atom;
	wd.hydrogens   = &topology.hydrogens;
	wd.acceptors   = &topology.acceptors;
	wd.Cell        = Cell;
	wd.rCutoff     = rCutoff;
	wd.angleCutoff = angleCutoff;
	wd.saveMemory  = SaveMemory;
	wd.flags       = flags;
	wd.volume = volume;
	wd.selection = &selection;

	inQueue.push(wd);
}

// The reader reports the frame count. Frame results can arrive before that report.
/// Drain the reader report and every published frame, release snapshots and return reader status.
bool collectFrames(HBVec &hb, bool &outputOK)
{
	bool readerOK = true;
	unsigned int NumFramesInTrajectory = 0;
	unsigned int FramesProcessed=0;
	time_t timer = time(NULL);
	while ( 1 )
	{
		struct worker_data_s wdOut = outQueue.pop();
		if ( wdOut.jobtype == THREAD_JOB_HBS )
		{
			/** \todo Use a more appropriate value than 5000. Need to find
			 * a way to estimate the number of frames
			 **/
			if ( NumFramesInTrajectory != 0 ) {
				hb.reserve(NumFramesInTrajectory*wdOut.hb->size() );
			} else {
				hb.reserve(5000*wdOut.hb->size() );
			}

			hb.insert(hb.end(),
			          wdOut.hb->begin(),
			          wdOut.hb->end() );
			wdOut.hb->clear();
			delete wdOut.hb;

			delete wdOut.coordinates;
			FramesProcessed++;

			// Only show this message if we are done reading all frames.
			if ( THB_VERBOSE && (NumFramesInTrajectory != 0) &&
				 ((difftime(time(NULL), timer) > 1.0) || (FramesProcessed == NumFramesInTrajectory))  )
			{
				VERBOSE_CMSG("Processing frame " << FramesProcessed );
				VERBOSE_CMSG("/" << NumFramesInTrajectory);
				VERBOSE_RMSG(". Hydrogen-acceptor pairs found: " << hb.size() << ".");
				timer = time(NULL);
			}

			if ( FramesProcessed == NumFramesInTrajectory )
				break;
		}
		if ( (wdOut.jobtype == THREAD_JOB_POSITIONS_CAR) ||
		     (wdOut.jobtype == THREAD_JOB_POSITIONS_LAMMPS) )
		{
			readerOK = wdOut.readerOK;
			NumFramesInTrajectory = wdOut.TrjIdx;
			if ( FramesProcessed == NumFramesInTrajectory )
				break;
		}
		if ( wdOut.jobtype == THREAD_JOB_FREEVOLUME )
		{
			outputOK &= wdOut.outputOK;
			delete wdOut.coordinates;
			FramesProcessed++;

			if ( FramesProcessed == NumFramesInTrajectory )
				break;
		}
		if ( wdOut.jobtype == THREAD_JOB_FAILURE )
			 break;
	}
	VERBOSE_MSG("");
	return readerOK;
}
#endif

/// Rebuild ranges after duplicate removal before starting lifetime or chain jobs.
void postprocessHydrogenBonds(HBVec &hb, PBC *Cell,
                              std::vector<thbMolecule *> &molecules,
                              char *ofPrefix, char *ofSuffix, int NumBins, unsigned int flags,
                              OutputStatus &output)
{
	const unsigned int NumFramesInTrajectory = Cell->frames;
	DEBUG_MSG("\tCapacity/size of hb: " << hb.capacity() << "/" << hb.size());
	if ( hb.size() != hb.capacity() )
		HBVec(hb).swap(hb);
	DEBUG_MSG("\tCapacity/size of hb: " << hb.capacity() << "/" << hb.size());

	HBVecIter TrjIdx_iter(NumFramesInTrajectory);

	TrajectoryIndexIterator( &TrjIdx_iter, &hb );

	VERBOSE_MSG("Looking for smallest hydrogen-acceptor bond lengths in all frames...");

	RemoveDuplicates ( &hb, &TrjIdx_iter );
	VERBOSE_MSG("Hydrogen bonds: " << hb.size() << ".");
	if ( hb.size() != hb.capacity() )
		HBVec(hb).swap(hb);
	DEBUG_MSG("\tCapacity/size of hb: " << hb.capacity() << "/" << hb.size());

	// Update TrjIdx_iter after removing elements.
	TrajectoryIndexIterator( &TrjIdx_iter, &hb );


	// Hydrogen bond lifetime correlations.
	if ( flags & Flags::LIFETIME )
	{
		VERBOSE_MSG("Lifetime of a hydrogen bond.");
		VERBOSE_MSG("\tGenerating truth table.");
		std::vector< std::vector<bool> >correlationData;
		Lifetime(&correlationData, &TrjIdx_iter);

		if ( correlationData.size() != 0) {
			std::stringstream ofilename;
			ofilename << ofPrefix << "-lifetimes" << ofSuffix;

			std::ofstream out;
			output.open(out, ofilename.str());

			if ( out.is_open() ) {
				Correlations(&out, &correlationData); }
			if (output.finish(out, ofilename.str()))
				VERBOSE_MSG("\t\tSaved " << ofilename.str() << ".");
		}
		else if (output.enabled())
			output.skipped(std::string(ofPrefix) + "-lifetimes" + ofSuffix);
	}

	// Save Hydrogen bond length H...Acceptor, and angle.
	if ( flags & Flags::LENGTHS )
	{
		std::stringstream ofilename;

		ofilename << ofPrefix << "-lengths" << ofSuffix;

		std::ofstream out;
		output.open(out, ofilename.str());

		if ( out.is_open() )
		{
			VERBOSE_MSG("\tSaving Hydrogen bond lengths");

			for( unsigned int i=0; i < hb.size(); i++ ) {
				out << hb.at(i)->length << "\n"; }
		}
		if (output.finish(out, ofilename.str()) && out)
			VERBOSE_MSG("\t\tSaved " << ofilename.str() << ".");
	}

	if ( flags & Flags::ANGLES )
	{
		std::stringstream ofilename;

		ofilename << ofPrefix << "-angles" << ofSuffix;

		std::ofstream out;
		output.open(out, ofilename.str());

		if ( out.is_open() )
		{
			VERBOSE_MSG("\tSaving Hydrogen bond angles");

			for( unsigned int i=0; i < hb.size(); i++ ) {
				out << hb.at(i)->angle << "\n"; }
		}
		if (output.finish(out, ofilename.str()) && out)
			VERBOSE_MSG("\t\tSaved " << ofilename.str() << ".");
	}

	// Save Hydrogen bond list.
	if ( flags & Flags::LIST )
	{
		std::stringstream ofilename;

		ofilename << ofPrefix << "-list" << ofSuffix;

		std::ofstream out;
		output.open(out, ofilename.str());

		if ( out.is_open() )
		{
			VERBOSE_MSG("\tSaving Hydrogen bond list");

			for( unsigned int i=0; i < hb.size(); i++ ) {
				out << Cell->sourceNumber(hb.at(i)->TrajIdx) - 1
				    << "\t" << hb.at(i)->donor->Molecule->Name
				    << "\t" << hb.at(i)->donor->Name
				    << "\t" << hb.at(i)->hydrogen->Molecule->Name
				    << "\t" << hb.at(i)->hydrogen->Name
				    << "\t" << hb.at(i)->acceptor->Molecule->Name
				    << "\t" << hb.at(i)->acceptor->Name
				    << "\n";
			}
		}
		if (output.finish(out, ofilename.str()) && out)
			VERBOSE_MSG("\t\tSaved " << ofilename.str() << ".");
	}

	if ( flags & (Flags::SIZE_HIST|Flags::NEIGHBOR_HIST) ) {

		// Each element of the vector points to a string of hbonds.
		// ListOfHBonds is a strings of hbonds.
		std::vector<ListOfHBonds *>HBStrings;
		HBStrings.reserve(1000*NumFramesInTrajectory);

		//Find all the strings.
		VERBOSE_RMSG("Tracing HB strings.");
		Trace( &HBStrings, &TrjIdx_iter );

		if ( flags & Flags::SIZE_HIST ) {
			sizehist(output, NumFramesInTrajectory,
			         ofPrefix, ofSuffix,
			         &hb,
			         Cell,
			         NumBins,
			         flags,
			         &HBStrings);
		}

		if ( flags & Flags::NEIGHBOR_HIST ) {
			neighborhist(output, NumFramesInTrajectory,
			             ofPrefix, ofSuffix,
			             Cell,
			             &HBStrings);
		}

		if ( flags & Flags::JSONALL ) {
			saveStructure(output, NumFramesInTrajectory,
			              ofPrefix, ofSuffix,
			              Cell,
			              &molecules);
		}
		//Cleanup
		DeleteVectorPointers(HBStrings);
	}
}

} // namespace

int doArcFile(char *ifilename, char *fileTrj, LammpsMoleculeSource moleculeSource,
              char *ofPrefix, char *ofSuffix,
              struct HydrogenBondMatching *match,
              double rCutoff, double angleCutoff,
              int NumBins, unsigned int flags, FreeVolumeOptions volume,
              AtomRadii &radii, const FrameSelection &selection, const OutputPolicy *checkOutput)
{
	HBVec hb;
	Topology topology;
	bool framesWritten = true;
	OutputStatus output(checkOutput);

	// If NEIGHBOR_HIST, SIZE_HIST and FREEVOLUME are not specified, we can try
	// to save some memory by storing the atom coordinates only as long as we
	// need them.
	bool SaveMemory = true;
	if ( flags&(Flags::NEIGHBOR_HIST|Flags::SIZE_HIST|Flags::FREEVOLUME) )
		SaveMemory = false;

	VERBOSE_MSG("SaveMemory: " << SaveMemory);

#ifdef THB_PROFILE_FREEVOLUME
	const auto setup = fvprofile::Clock::now();
#endif
	if ( !prepareTopology(topology, ifilename, fileTrj, moleculeSource, match, flags) ) {
		releaseTopology(topology);
		return 1;
	}

	if ( (flags & (Flags::LIFETIME|Flags::SIZE_HIST|Flags::NEIGHBOR_HIST|Flags::LENGTHS|Flags::ANGLES|Flags::LIST|Flags::FREEVOLUME)) == 0 )
	{
		VERBOSE_MSG("All calculation done. Ending.");
		releaseTopology(topology);
		return(0);
	}

	// Legacy mixed CAR/ARC runs never dispatch free-volume jobs.
	const bool volumeJobs = fileTrj && (flags & Flags::FREEVOLUME);
	if (volumeJobs)
	{
		if (!radii.prepare(topology.atom, volume.probeRadius))
		{
			releaseTopology(topology);
			return EXIT_FAILURE;
		}
		volume.radii = &radii;
		if (volume.maxSamples)
			VERBOSE_MSG("Maximum atom-probe cutoff (A): " << radii.maxCutoff);
	}

	VERBOSE_MSG("Max Distance (A): " << rCutoff);
	VERBOSE_MSG("Min Angle  (deg): " << angleCutoff);
	VERBOSE_MSG("");

	struct PBC *Cell;
	Cell = new struct PBC;

	// Get Atom positions and cell dimensions for each frame.
#ifdef PTHREADS
#ifdef THB_PROFILE_FREEVOLUME
	const auto dispatch = fvprofile::Clock::now();
#endif
	dispatchReader(topology, Cell, ifilename, fileTrj, rCutoff, angleCutoff, SaveMemory, flags, volume, selection);
	const bool readerOK = collectFrames(hb, framesWritten);
	if (!readerOK && volumeJobs && Cell->frames)
		std::cerr << "Trajectory read failed. Free-volume results are partial ("
		          << Cell->frames << " completed frames).\n";
#ifdef THB_PROFILE_FREEVOLUME
	if ((flags & Flags::FREEVOLUME) && volume.maxSamples)
		std::fprintf(stderr, "\nFV_POOL workers=%u topology_s=%.9f window_s=%.9f\n",
		             NumberOfCPUs(), fvprofile::Seconds(dispatch - setup).count(),
		             fvprofile::Seconds(fvprofile::Clock::now() - dispatch).count());
#endif
#else
	PositionsCAR( ifilename, &topology.atom, Cell, SaveMemory );
	const bool readerOK = true;
#endif //PTHREADS

	// Free-volume jobs write their own output and leave hb empty.
	if (readerOK && !hb.empty())
		postprocessHydrogenBonds(hb, Cell, topology.molecules, ofPrefix, ofSuffix, NumBins, flags, output);
	else if (readerOK && !volumeJobs)
	{
		BRIEF_MSG("No hydrogen bonds found.");
		if (output.enabled())
		{
			const std::string prefix(ofPrefix);
			auto check = [&](const std::string &label) { output.skipped(prefix + label + ofSuffix); };
			if (flags & Flags::LIST) check("-list");
			if (flags & Flags::LIFETIME) check("-lifetimes");
			if (flags & Flags::LENGTHS) check("-lengths");
			if (flags & Flags::ANGLES) check("-angles");
			if (flags & Flags::NEIGHBOR_HIST)
				for (auto label : {"-NN-AllFrames", "-NN-Combined", "-NN-only"})
					check(label);
			if (flags & (Flags::SIZE_HIST | Flags::NEIGHBOR_HIST))
				for (unsigned i = 0; i < Cell->frames; ++i)
				{
					const auto number = std::to_string(Cell->sourceNumber(i));
					if (flags & Flags::SIZE_HIST) check(number);
					if (flags & Flags::JSONALL) check("-Structure" + number);
				}
		}
	}

	//Cleanup
	delete Cell;
	releaseTopology(topology);
	DeleteVectorPointers(hb);

	return readerOK && framesWritten && output.ok() ? EXIT_SUCCESS : EXIT_FAILURE;
}

/*
 * Generate Iterators which point to hydrogen bonds in specific frames.
 * TrjIdx_iter.at(5).begin points to first hydrogen bond (\p hb) in frame 5
 * (frame numbers start at 0).  TrjIdx_iter.at(5).end points to just past the
 * last hydrogen bond in frame 5.  The hydrogen bonds in \p hb are grouped by
 * trajectory index number, however the order of the groups may not be in
 * sequence because they are obtained from threads.
 */
void
TrajectoryIndexIterator( HBVecIter *TrjIdx_iter, HBVec *hb)
{
	HBVec::iterator it_hb;

	// Initialize each to hb->end()
	// If there are no hydrogen bonds in a frame, both
	// TrjIdx_iter[].begin and TrjIdx_iter[].end will be hb->end().
	// Can simply check if TrjIdx_iter.at(i)->begin == TrjIdx_iter.at(i)->end
	// to determine if a frame is void of hydrogen bonds.
	for(unsigned int i=0; i < TrjIdx_iter->size(); ++i)
	{
		TrjIdx_iter->at(i).begin = hb->end();
		TrjIdx_iter->at(i).end   = hb->end();
	}

	unsigned int curIdx=(*hb->begin())->TrajIdx;
	TrjIdx_iter->at(curIdx).begin = hb->begin();

	for(it_hb = hb->begin(); it_hb != hb->end(); ++it_hb)
	{
		if ( (*it_hb)->TrajIdx != curIdx )
		{
			unsigned int newIdx = (*it_hb)->TrajIdx;
			TrjIdx_iter->at(newIdx).begin = it_hb;
			TrjIdx_iter->at(curIdx).end = it_hb;
			curIdx = newIdx;
		}
	}
	TrjIdx_iter->at(curIdx).end = hb->end();
}
