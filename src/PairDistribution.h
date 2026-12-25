/** @file
 * @brief Single-frame, unit-weight pair distributions.
 */
#pragma once
#include <cstdint>
#include <vector>

struct LammpsFrame;

/// One half-open radial shell, with both directions counted per atom pair.
struct PairBin {
	double upper; ///< Exclusive upper edge. The first shell starts at zero.
	std::uint64_t count; ///< Directed neighbor count.
	double center; ///< Midpoint of the actual shell.
	double radial; ///< R(r), neighbors per atom per unit length.
	double pair; ///< g(r), relative to the frame number density.
	double reduced; ///< G(r), including the uniform background subtraction.
};

/// Fill one histogram in topology order. Returns a diagnostic on failure or nullptr on success.
const char *PairDistribution(const LammpsFrame &frame, long double width, double cutoff,
                             std::vector<PairBin> &bins);
