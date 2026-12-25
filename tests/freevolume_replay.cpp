// Single-frame driver. Only this test links a replay-enabled freeVolume.cpp.
#include "freeVolume.h"
#include "ResultFile.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace replay {
static std::ofstream trace;

Point point()
{
    double x, y, z;
    std::cin >> x >> y >> z;
    return Point(x, y, z);
}

Point draw(bool integration)
{
    char stage;
    std::cin >> stage;
    if (stage != (integration ? 'I' : 'A'))
        throw std::runtime_error("Unexpected sampling stage");
    return point();
}

void check(bool occupied)
{
    trace << occupied << '\n';
}

void results(const std::vector<std::vector<Point>> &groups, const std::vector<double> &volumes)
{
    trace << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (size_t id = 0; id < groups.size(); ++id) {
        trace << id << ' ' << volumes.at(id) << ' ' << groups[id].size() << '\n';
        for (Point p : groups[id])
            trace << p.x() << ' ' << p.y() << ' ' << p.z() << '\n';
    }
    trace.close();
}
}

int main()
{
    std::cin.exceptions(std::ios::failbit | std::ios::badbit);
    replay::trace.exceptions(std::ios::failbit | std::ios::badbit);
    replay::trace.open("trace");
    FreeVolumeOptions options;
    options.analyzePockets = true;
    OutputPolicy policy;
    options.output = &policy;
    AtomRadii radii;
    Point cell = replay::point();
    size_t count;
    std::cin >> options.probeRadius >> options.maxSamples >> count;
    std::vector<thbAtom> storage(count);
    std::vector<thbAtom *> atoms;
    std::vector<Point> positions;
    for (auto &atom : storage) {
        atom.AtomTypeID = 1 + atoms.size();
        atom.snapshotIndex = atoms.size();
        std::cin >> radii.byType[atom.AtomTypeID];
        atoms.push_back(&atom);
        positions.push_back(replay::point());
    }
    if (!radii.prepare(atoms, options.probeRadius) || !options.maxSamples)
        return 1;
    options.radii = &radii;
    if (!freeVolume(&atoms, positions, cell, 0, options))
        return 1;
    std::cin >> std::ws;
    return std::cin.eof() ? 0 : 1;
}
