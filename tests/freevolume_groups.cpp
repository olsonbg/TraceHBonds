// Exercise the production grouping routine without Monte Carlo sampling.
#include "Point.h"
#include <iostream>
#include <vector>

using Sites = std::vector<Point>;
using Groups = std::vector<Sites>;
void groupFreeVolume(Point, double, Sites *, Groups *);

static bool check(double length, Sites sites, const Groups &expected)
{
    Groups groups;
    groupFreeVolume(Point(length, length, length), 0.75, &sites, &groups);
    if (groups.size() != expected.size())
        return false;
    for (size_t i = 0; i < groups.size(); ++i) {
        if (groups[i].size() != expected[i].size())
            return false;
        for (size_t j = 0; j < groups[i].size(); ++j)
            if (!(groups[i][j] == expected[i][j]))
                return false;
    }
    return true;
}

int main()
{
    // Includes a periodic edge, a cycle, an exact cutoff and an isolated site.
    // Group order and point order both affect the subsequent volume calculation.
    if (!check(10, {}, {}) ||
        !check(10, {0, 1, 9, 1.5, 8, 5, 2}, {{0, 1, 1.5, 2, 9, 8}, {5}})) {
        std::cerr << "Unexpected group membership or traversal order\n";
        return 1;
    }
    std::cout << "Small groups passed" << std::endl;

    // Use a small process stack (see TESTING.md) to expose recursive DFS.
    Sites chain;
    for (unsigned int i = 0; i < 4096; ++i)
        chain.emplace_back(i, 0, 0);
    if (!check(5000, chain, {chain})) {
        std::cerr << "Deep chain changed\n";
        return 1;
    }
    std::cout << "Deep chain passed\n";
}
