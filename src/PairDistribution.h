/** @file
 * @brief Single-frame, unit-weight pair distributions.
 */
#pragma once
#include <cstddef>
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

/// Immutable topology for optional additive type tables in snapshot order.
class PairTypes {
public:
	/// Empty input disables partials. Compress sparse IDs to sorted ranks.
	explicit PairTypes(const std::vector<unsigned int> &ids);
	/// Number of atoms with assigned types.
	std::size_t size() const { return ranks.size(); }
	/// Include the all-atom table at index zero.
	std::size_t tables() const { return 1 + types.size() * (types.size() + 1) / 2; }
	/// Table for two snapshot indices. Call only when partials are enabled.
	std::size_t table(std::size_t i, std::size_t j) const;
	/// Sorted type IDs, indexed by rank.
	const std::vector<unsigned int> &labels() const { return types; }
	/// Fraction of the uniform background for two type ranks.
	double background(std::size_t low, std::size_t high) const;
private:
	std::vector<unsigned int> types;
	std::vector<std::size_t> ranks, populations;
};

/// Return contiguous, equal-length tables, all atoms first, then increasing high and low type rank.
/// Use fixed molecule IDs in frame coordinate order. Returns a diagnostic on failure or nullptr on success.
const char *PairDistribution(const LammpsFrame &frame, const std::vector<unsigned int> &moleculeIds,
                             long double width, double cutoff,
                             std::vector<PairBin> &bins, const PairTypes &types = PairTypes({}));
