// Test executable only. Reuse the reader, atom grid and grouping implementation
// but intercept the frame before volume integration. Never link into TraceCore.
#include "freeVolume.h"
#define freeVolume unusedVolumeDriver
#include "freeVolume.cpp"
#undef freeVolume
#include "CommandLine.h"
#include <numeric>
#include <stdexcept>
#include <tuple>

namespace {
using Index = std::size_t;
using Key = std::tuple<double, double, double>;

Key key(Point p) { return {p.x(), p.y(), p.z()}; }

struct Components {
    std::vector<Index> parent, size;
    explicit Components(Index n) : parent(n), size(n, 1)
    {
        std::iota(parent.begin(), parent.end(), 0);
    }
    Index root(Index i)
    {
        while (i != parent[i]) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
    void join(Index a, Index b)
    {
        if (size[a] < size[b])
            std::swap(a, b);
        parent[b] = a;
        size[a] += size[b];
    }
};

// Compare the entire partition against production DFS, ignoring group order.
void verify(Point cell, double radius, std::vector<Point> sites, Components &sets)
{
    std::vector<std::vector<Point>> groups;
    groupFreeVolume(cell, radius, &sites, &groups, true);
    std::map<Key, Index> indices;
    for (Index i = 0; i < sites.size(); ++i)
        indices.emplace(key(sites[i]), i);
    for (const auto &group : groups) {
        const Index r = sets.root(indices.at(key(group.front())));
        if (group.size() != sets.size[r])
            throw std::runtime_error("Group size mismatch");
        for (Point p : group)
            if (sets.root(indices.at(key(p))) != r)
                throw std::runtime_error("Group membership mismatch");
    }
}

double pairs(Index n) { return double(n) * (double(n) - 1) / 2; }

// Build one index for the longest prefix. visitUntil(i) only sees sites
// earlier than i. Union by size avoids storing the dense adjacency lists.
void measure(Point cell, double radius, std::vector<Point> &sites,
             const std::map<unsigned, Index> &prefixes, std::ostream &out)
{
    PeriodicGrid grid(cell, sites, sites.size(), 2*radius, binCap(sites.size()));
    Components sets(sites.size());
    Index prev = 0, previousGroups = 0;
    double previousPairs = 0;
    out << "draws sites density groups singles largest merges new joined_pair_fraction\n";
    for (auto checkpoint : prefixes) {
        const Index n = checkpoint.second;
        for (Index i = prev; i < n; ++i)
            grid.visitUntil(sites[i], i, [&](Index j) {
                const Index a = sets.root(i), b = sets.root(j);
                if (a != b && sites[i].minimumImage(sites[j], cell).magnitudeSquared()
                              <= 2 * radius * 2 * radius)
                    sets.join(a, b);
                return false;
            });
        if (checkpoint.first <= 80000 || checkpoint.first == 800000)
            verify(cell, radius, {sites.begin(), sites.begin() + n}, sets);

        std::vector<Index> old(n);
        for (Index i = 0; i < prev; ++i)
            ++old[sets.root(i)];
        Index groups = 0, singles = 0, largest = 0, surviving = 0;
        double allPairs = 0, oldPairs = 0;
        for (Index i = 0; i < n; ++i) {
            if (sets.root(i) != i)
                continue;
            ++groups;
            singles += sets.size[i] == 1;
            largest = std::max(largest, sets.size[i]);
            surviving += old[i] > 0;
            oldPairs += pairs(old[i]);
            allPairs += pairs(sets.size[i]);
        }
        const double joined = oldPairs - previousPairs;
        if (joined < 0 || surviving > previousGroups)
            throw std::runtime_error("Adding sites split an old component");
        out << checkpoint.first << ' ' << n << ' ' << n / (cell.x()*cell.y()*cell.z())
            << ' ' << groups << ' ' << singles << ' ' << largest << ' '
            << previousGroups - surviving << ' ' << groups - surviving << ' '
            << (prev > 1 ? joined / pairs(prev) : 0) << '\n';
        previousGroups = groups;
        previousPairs = allPairs;
        prev = n;
    }
}
}

bool freeVolume(std::vector<thbAtom *> *atoms, const std::vector<Point> &coordinates,
                Point cell, unsigned frame, FreeVolumeOptions options)
{
    std::mt19937 gen(std::stoul(std::getenv("TEST_SEED")));
    // FV08 tiles the same periodic material along x. Draw independently
    // across the full box, folding only atom queries into the original cell.
    const bool tiled = std::getenv("TEST_DOUBLE_X") != nullptr;
    Point box(cell.x() * (tiled ? 2 : 1), cell.y(), cell.z());
    std::uniform_real_distribution<> x(0, box.x()), y(0, box.y()), z(0, box.z());
    const auto &cutoff = options.radii->cutoffSquared;
    PeriodicGrid grid(cell, coordinates, atoms->size(), options.radii->maxCutoff,
                      binCap(atoms->size()));
    std::vector<Point> sites;
    std::map<unsigned, Index> prefixes;
    unsigned next = tiled ? 400000 : 200000;
    for (unsigned i = 1; i <= options.maxSamples; ++i) {
        Point p(x(gen), y(gen), z(gen));
        Point query = p;
        if (tiled && p.x() >= cell.x())
            query = Point(p.x() - cell.x(), p.y(), p.z());
        if (!grid.visitUntil(query, atoms->size(), [&](Index j) {
                Point atom = coordinates.at(j);
                return atom.minimumImage(query, cell).magnitudeSquared() < cutoff.at(j);
            }))
            sites.push_back(p);
        if (i == 80000 || i == next || i == options.maxSamples)
            prefixes.emplace(i, sites.size());
        if (i == next)
            next *= 2;
    }
    std::ofstream out("frame-" + std::to_string(frame + 1));
    out.exceptions(std::ios::failbit | std::ios::badbit);
    measure(box, options.probeRadius, sites, prefixes, out);
    out.close();
    return true;
}

int main(int argc, char **argv)
{
    if (argc == 1) {
        // Across-face neighbors, a separate pair, a tangent bridge and a new island.
        std::vector<Point> sites{{0,1,1}, {9.5,1,1}, {2,1,1}, {2.5,1,1}, {1,1,1}, {5,5,5}};
        measure(Point(10,10,10), 0.5, sites, {{4,4}, {6,6}}, std::cout);
        return 0;
    }
    if (!std::getenv("TEST_SEED"))
        return 1;
    return RunCommandLine(argc, argv, CommandLineMode::FreeVolume);
}
