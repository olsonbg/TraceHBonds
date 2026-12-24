// R07. Exercise the actual HBs cutoff with the original or experimental object.
#include "HydrogenBonds.h"
#include <cmath>
#include <iostream>
#include <string>

int main(int argc, char **argv)
{
    if (argc != 2 || (std::string(argv[1]) != "raw" && std::string(argv[1]) != "periodic"))
        return 2;
    const bool periodic = std::string(argv[1]) == "periodic";
    thbAtom d, h, a;
    d.snapshotIndex = 0;
    h.snapshotIndex = 1;
    a.snapshotIndex = 2;
    d.Name = "D";
    h.Name = "H";
    a.Name = "A";
    thbBond bond = {&d, &h, 1, 0, 1};
    h.Bonds.push_back(&bond);
    d.Bonds.push_back(&bond);
    std::vector<thbAtom *> hydrogens{&h}, acceptors{&a};
    const Point cell(10, 12, 14);
    int failures = 0;
    // Zero denotes rejection. The cutoffs are strictly < 2.5 and > 90.
    auto check = [&](const char *name, Point D, Point H, Point A, double raw, double wrapped) {
        const std::vector<Point> positions{D, H, A};
        const double expected = periodic ? wrapped : raw;
        for (bool temporary : {false, true}) {
            HBVec found;
            HBs(&found, cell, &hydrogens, &acceptors, &positions, temporary, 0, 2.5, 90);
            if (found.size() != (expected ? 1u : 0u) ||
                (expected && !(std::abs(found.front()->angle - expected) < 1e-10))) {
                std::cerr << name << " failed, temporary=" << temporary << '\n';
                ++failures;
            }
            for (auto hb : found)
                delete hb;
        }
    };
    check("interior", {4,5,5}, {5,5,5}, {6,6,5}, 135, 135);
    check("acceptor across x", {8.5,5,5}, {9.5,5,5}, {0.5,6,5}, 0, 135);
    check("donor across y", {5,11.5,5}, {5,0.5,5}, {6,1.5,5}, 0, 135);
    check("false positive across z", {5,5,13.5}, {5,5,12.5}, {5,5,0.5}, 180, 0);
    check("both across faces", {9.5,0.5,5}, {0.5,0.5,5}, {1.5,11.5,5}, 0, 135);
    check("right angle", {4,5,5}, {5,5,5}, {5,6,5}, 0, 0);
    check("distance equality", {4,5,5}, {5,5,5}, {7.5,5,5}, 0, 0);
    return failures != 0;
}
