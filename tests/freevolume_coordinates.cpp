// Standalone FV14 timing probe. Read one row of cell lengths and draws per frame.
#include "Point.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <random>

int main()
{
    using Clock = std::chrono::steady_clock;
    double x, y, z;
    unsigned int draws;
    std::cout << std::setprecision(17);
    while (std::cin >> x >> y >> z >> draws) {
        if (!(x > 0 && y > 0 && z > 0 && draws > 0))
            return 1;
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_real_distribution<> disX(0, x), disY(0, y), disZ(0, z);
        double sx = 0, sy = 0, sz = 0;
        const auto start = Clock::now();
        for (unsigned int i = 0; i < draws; ++i) {
            // Keep the same argument evaluation as freeVolume on this compiler.
            Point p(disX(gen), disY(gen), disZ(gen));
            sx += p.x();
            sy += p.y();
            sz += p.z();
        }
        const std::chrono::duration<double> elapsed = Clock::now() - start;
        std::cout << draws << ' ' << elapsed.count() << ' '
                  << sx << ' ' << sy << ' ' << sz << '\n';
    }
    return std::cin.eof() ? 0 : 1;
}
