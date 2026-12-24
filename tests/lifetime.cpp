#include "Lifetime.h"
#include "correlation.h"
#include <sstream>

// Supply contiguous frame groups in a chosen worker completion order.
static bool check(const std::vector<unsigned int>& order, bool emptyFirst)
{
    thbAtom h[2], a[2];
    HydrogenBond bonds[6][2];
    HBVec stored;
    for (auto f : order) {
        // Pair zero breaks and reforms. Pair one first appears in frame one.
        for (unsigned int i = 0; i < 2; ++i) {
            if ((emptyFirst && f == 0) || (i ? "011100" : "110110")[f] == '0')
                continue;
            auto& bond = bonds[f][i];
            bond.TrajIdx = f;
            bond.hydrogen = &h[i];
            bond.acceptor = &a[i];
            stored.push_back(&bond);
        }
    }

    HBVecIter frames(6);
    TrajectoryIndexIterator(&frames, &stored);
    std::vector<std::vector<bool>> table;
    Lifetime(&table, &frames);
    if (emptyFirst)
        return table.empty();
    if (table.size() != 1 || table[0] != std::vector<bool>{1, 1, 0, 1, 1, 0}) {
        std::cerr << "Expected one frame-zero pair, got " << table.size() << " rows\n";
        return false;
    }

    // Only origins 0 and 1 are bonded in the first half. At lag two,
    // only origin 1 has reformed, and neither survived continuously.
    std::ostringstream output;
    Correlations(&output, &table);
    return output.str() == "# Continuous Intermittent\n0\t1\t1\n1\t0.5\t0.5\n2\t0\t0.5\n";
}

int main()
{
    WorkerPool pool(0);
    if (!check({0, 1, 2, 3, 4, 5}, false) ||
        !check({3, 5, 1, 4, 2, 0}, false) ||
        !check({1, 3, 0, 2, 5, 4}, true)) {
        std::cerr << "Lifetime regression failed\n";
        return 1;
    }
    std::cout << "Lifetime checks passed\n";
}
