/** @file
 * @brief Single-frame, unit-weight pair distributions.
 */
#pragma once
#include <cstdint>
#include <vector>

struct LammpsFrame;

/// One directed pair count and its three distributions.
struct PairContribution {
	std::uint64_t count; ///< Directed neighbor count.
	double radial; ///< R(r), neighbors per atom per unit length.
	double pair; ///< g(r), relative to the frame number density.
	double reduced; ///< G(r), background subtracted for total and inter only.
};

/// One half-open radial shell, with both directions counted per atom pair.
struct PairBin {
	double upper; ///< Exclusive upper edge. The first shell starts at zero.
	double center; ///< Midpoint of the actual shell.
	PairContribution total; ///< All distinct pairs.
	PairContribution intra; ///< Pairs within a molecule.
	PairContribution inter; ///< Pairs between molecules.
};

/// Use fixed molecule IDs in frame coordinate order. Returns a diagnostic on failure or nullptr on success.
const char *PairDistribution(const LammpsFrame &frame, const std::vector<unsigned int> &moleculeIds,
                             long double width, double cutoff,
                             std::vector<PairBin> &bins);
