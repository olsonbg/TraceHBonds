// R11 experiment only. Include the implementation to exercise the actual
// private Sampling logic without adding any entry points to TraceCore.
#include "freeVolume.cpp"
#include <stdexcept>

namespace {
constexpr unsigned batchSize = freevolume::samplingBatchSize;
constexpr unsigned trials = 10000;

struct Summary {
    unsigned capped = 0, falseStops = 0, inaccurateCaps = 0;
    double draws = 0, error = 0;

    void add(double p, const Sampling &s)
    {
        const double absolute = std::abs(s.fraction() - p);
        draws += s.total;
        error += absolute;
        capped += s.capped;
        // All tested p are multiples of 1/10000 and totals are whole
        // batches. Compare exactly so points on the 2% boundary pass.
        const auto expected = std::llround(p * s.total);
        if (50 * std::abs(s.hits - expected) > expected) {
            falseStops += !s.capped;
            inaccurateCaps += s.capped;
        }
    }

    void report(const char *name, double p) const
    {
        std::cout << name << ' ' << p << ' ' << draws / trials << ' '
                  << error / trials << ' ' << capped << ' ' << falseStops
                  << ' ' << inaccurateCaps << '\n';
    }
};

void compare(std::mt19937 &rng, double p)
{
    constexpr unsigned limit = 10000000;
    Summary current, candidate;
    std::binomial_distribution<int> batch(batchSize, p);
    for (unsigned i = 0; i < trials; ++i) {
        Sampling a, b;
        double previous = 2.0;
        bool doneA = false, doneB = false;
        while (!doneA || !doneB) {
            const unsigned hits = batch(rng);
            if (!doneA) {
                a.hits += hits;
                doneA = a.finished(batchSize, limit, previous, 0.00001);
            }
            if (!doneB) {
                b.hits += hits;
                doneB = b.integrationFinished(batchSize, limit);
            }
        }
        current.add(p, a);
        candidate.add(p, b);
    }
    current.report("current", p);
    candidate.report("candidate", p);
    if (candidate.falseStops > trials / 20 ||
        (p <= 0.001 && candidate.capped != trials) ||
        (p >= 0.075 && candidate.capped != 0))
        throw std::runtime_error("Unexpected error or cap rate");
}
}

int main()
{
    std::cout << "rule p mean_draws mean_absolute_error caps false_stops inaccurate_caps\n";
    std::mt19937 rng(911);
    for (double p : {0., 0.0001, 0.001, 0.01, 0.075, 0.5, 1.})
        compare(rng, p);
    // A partial cap after two equal sparse batches must remain available
    // to the candidate even when the current rule would stop at batch two.
    Sampling a, b;
    double previous = 2;
    for (unsigned i = 1; i <= 2; ++i) {
        a.hits = b.hits = i;
        if (a.finished(batchSize, 20001, previous, 0.00001) != (i == 2) ||
            b.integrationFinished(batchSize, 20001))
            return 1;
    }
    return !(b.integrationFinished(b.batch(20001), 20001) && b.capped && b.total == 20001);
}
