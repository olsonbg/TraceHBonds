// A binomial count has the same law as the sum of independent uniform
// point hits in a box. Geometry and actual loop termination use replay tests.
#include "IntegrationStopping.h"
#include <iostream>
#include <random>
#include <stdexcept>

void trials(std::mt19937 &rng, double volume, double box, unsigned int limit,
            bool expectCap, double expectedDraws)
{
    constexpr unsigned int runs = 10000;
    std::binomial_distribution<unsigned int> batch(10000, volume / box);
    unsigned int capped = 0, errors = 0, cappedErrors = 0;
    double draws = 0;
    for (unsigned int i = 0; i < runs; ++i) {
        unsigned int hits = 0, total = 0;
        bool done;
        do {
            hits += batch(rng);
            total += 10000;
            done = freevolume::integrationConverged(hits, total);
        } while (!done && total < limit);
        draws += total;
        capped += !done;
        if (std::abs(box * hits / total - volume) > 0.02 * volume) {
            errors += done;
            cappedErrors += !done;
        }
    }
    std::cout << "p=" << volume / box << " mean draws=" << draws / runs
              << " capped=" << capped << " converged errors=" << errors
              << " capped errors=" << cappedErrors << '\n';
    if (errors > runs / 20 || capped != (expectCap ? runs : 0) ||
        std::abs(draws / runs - expectedDraws) > 0.05 * expectedDraws)
        throw std::runtime_error("Unexpected accuracy or cap rate");
}

int main()
{
    std::mt19937 rng(910);
    const double sphere = 4 * std::acos(-1.0) / 3;
    trials(rng, sphere, 8, 1000000, false, 30000);
    trials(rng, 4.18412130, 12.82289036, 1000000, false, 90000); // R06 union
    trials(rng, sphere, 64, 2000000, false, 940000);
    trials(rng, sphere, 4096, 80000, true, 80000);
    if (freevolume::integrationConverged(0, 2147480000u) ||
        !freevolume::integrationConverged(2147480000u, 2147480000u))
        throw std::runtime_error("Large checkpoint arithmetic");
}
