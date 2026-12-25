// Exercise the production grouping routine without Monte Carlo sampling.
#include "freeVolume.h"
#include <iostream>
#include <vector>
#include <random>

using Sites = std::vector<Point>;
using Groups = std::vector<Sites>;

static bool same(Groups &groups, const Groups &expected)
{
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

static bool check(double length, Sites sites, const Groups &expected)
{
    Groups groups;
    groupFreeVolume(Point(length, length, length), 0.75, &sites, &groups);
    return same(groups, expected);
}

static bool compare(Point cell, double radius, Sites sites, bool allPairs)
{
    Groups reference, indexed;
    // Exhaustive DFS for small fixtures, independent of the production grid.
    std::vector<bool> visited(sites.size());
    for (size_t root = 0; root < sites.size(); ++root) {
        if (visited[root])
            continue;
        reference.emplace_back();
        std::vector<size_t> stack{root};
        while (!stack.empty()) {
            const auto i = stack.back();
            stack.pop_back();
            if (visited[i])
                continue;
            visited[i] = true;
            reference.back().push_back(sites[i]);
            // Reverse pushes visit neighbors in ascending site order.
            for (size_t j = sites.size(); j-- > 0; )
                if (!visited[j] && sites[i].minimumImage(sites[j], cell).magnitudeSquared()
                                   <= 2 * radius * 2 * radius)
                    stack.push_back(j);
        }
    }
    const auto checks = groupFreeVolume(cell, radius, &sites, &indexed);
    const auto pairs = sites.size() * (sites.size() - 1) / 2;
    return (allPairs ? checks == pairs : checks < pairs) && same(indexed, reference);
}

static bool compareGrids()
{
    // One or two bins per axis. All pairs are candidates exactly once,
    // even when several points coincide.
    if (!compare(Point(2, 3, 4), 0.75, {0, 0, 1, 1.5, 1.75}, true))
        return false;
    // Keep the original inclusive comparison at floating-point extremes.
    if (!compare(Point(1e-180, 1, 1), 1e-190, {0, 4e-181}, true) ||
        !compare(Point(1e180, 1, 1), 1e170, {0, 4e179}, true))
        return false;
    std::mt19937 generator(505);
    std::uniform_real_distribution<double> unit(0, 1);
    for (double r : {0.25, 0.75, 1.5}) {
        for (int n = 0; n < 32; ++n) {
            Point box(18*r, (3+n%11)*r, (2+n%13)*r);
            Sites sites;
            for (int i = 0; i < 100; ++i)
                sites.emplace_back(unit(generator)*box.x(), unit(generator)*box.y(),
                                   unit(generator)*box.z());
            if (!compare(box, r, sites, false))
                return false;
        }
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

    if (!compareGrids()) {
        std::cerr << "Grid pair count or DFS order changed\n";
        return 1;
    }
    std::cout << "Site grid comparisons passed\n";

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
