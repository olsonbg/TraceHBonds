#pragma once

#include <cmath>

namespace freevolume {
// Called only after complete 10,000-draw batches. Spend 0.05 / (k*(k+1))
// at look k, split between the two binomial Chernoff tails. See TESTING.md.
inline bool integrationConverged(unsigned int hits, unsigned int total)
{
	if (!hits)
		return false;
	const double k = total / 10000.0;
	const double threshold = std::log(40 * k * (k + 1));
	const double observed = static_cast<double>(hits) / total;
	const auto excluded = [&](double p) {
		// n times the Bernoulli relative entropy D(observed || p).
		double evidence = hits * std::log(observed / p);
		if (hits < total)
			evidence += (total - hits) * std::log((1 - observed) / (1 - p));
		return evidence >= threshold;
	};
	// Exclude true probabilities for which the observed volume would
	// differ from the true volume by more than 2% of the true volume.
	return excluded(observed / 1.02) &&
	       (observed >= 0.98 || excluded(observed / 0.98));
}
}
