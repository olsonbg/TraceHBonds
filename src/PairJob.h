/** @file
 * @brief Private input and output for one queued PairDist calculation.
 */
#pragma once
#include "PairDistribution.h"
#include "ReadLAMMPS.h"

/// Stable slot borrowed by one worker until returned through the completion queue.
struct PairJob {
	LammpsFrame frame; ///< Moved snapshot. Keep ordinal and timestep after calculation.
	std::vector<PairBin> bins; ///< Private histogram reused only after ordered consumption.
	const std::vector<unsigned int> *ids; ///< Immutable topology in snapshot order.
	const PairTypes *types; ///< Shared type ranks and populations.
	long double width; ///< Radial bin width.
	double cutoff; ///< Exclusive search radius.
	const char *error = nullptr; ///< Static diagnostic returned by PairDistribution.
	bool ready = false; ///< Only the coordinator marks returned jobs ready.

	/// Release the snapshot even if another frame blocks output.
	void run()
	{
		error = PairDistribution(frame, *ids, width, cutoff, bins, *types);
		std::vector<Point>().swap(frame.coordinates);
	}
};
