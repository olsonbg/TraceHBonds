/** @file
 * @brief Sequential precision check for cell and pocket sampling.
 */
#pragma once

#include <cmath>

/// Shared sampling rules for dedicated FreeVolume.
namespace freevolume {

/** Draws between regular convergence checks.
 *
 * Both cell and pocket estimates use this interval. A smaller final
 * batch contributes to the estimate without triggering another test.
 */
constexpr unsigned int samplingBatchSize = 10000;

/**
 * @brief Test the binomial Chernoff bound for a fixed cell or pocket.
 * @param hits Cumulative draws in accessible space (cell) or the sphere union (group).
 * @param total Cumulative independent uniform draws in the integration box.
 * @pre Call after each complete batch, with total positive and hits <= total.
 * @return True when the relative error target is supported by both tails.
 *
 * For observed hit fraction q, the binomial tail at candidate probability p
 * is bounded by exp(-total D(q||p)), where D is Bernoulli relative entropy.
 * Test q/(1+e) and q/(1-e) for relative error e = 0.02, skipping the upper endpoint
 * when it reaches one. Zero hits cannot establish relative precision.
 *
 * At batch k each tail gets risk alpha/(2 k (k+1)). Summing over all checks
 * bounds the probability of ever declaring convergence outside the target
 * by alpha = 0.05 per estimate. Excludes caps, legacy stopping and connectivity.
 *
 * @see W. Hoeffding (1963), Probability Inequalities for Sums of Bounded
 * Random Variables, Theorem 1, Eq. (2.1), https://doi.org/10.1080/01621459.1963.10500830
 * @see TESTING.md for the repeated-check derivation and validation.
 */
inline bool integrationConverged(unsigned int hits, unsigned int total)
{
	if (!hits)
		return false;
	constexpr double relativeError = 0.02;
	constexpr double confidencePercent = 95.0;
	constexpr double alpha = (100.0 - confidencePercent) / 100.0;
	constexpr double inverseTailRisk = 2.0 / alpha;
	const double k = static_cast<double>(total) / samplingBatchSize;
	const double threshold = std::log(inverseTailRisk * k * (k + 1));
	const double observed = static_cast<double>(hits) / total;
	const auto excluded = [&](double p) {
		// n times the Bernoulli relative entropy D(observed || p).
		double evidence = hits * std::log(observed / p);
		if (hits < total)
			evidence += (total - hits) * std::log((1 - observed) / (1 - p));
		return evidence >= threshold;
	};
	return excluded(observed / (1 + relativeError)) &&
	       (observed >= 1 - relativeError || excluded(observed / (1 - relativeError)));
}
}
