#include "Point.h"
#include <cmath>
#include <iostream>

static int failures = 0;

static void check(const char *name, Point a, Point b, Point cell, double expected)
{
    const double actual = a.minimumImageDistance(b, cell);
    if (!std::isfinite(actual) || std::abs(actual - expected) > 1e-12) {
        std::cerr << name << " expected " << expected << ", got " << actual << '\n';
        ++failures;
    }
}

int main()
{
    const Point box(20, 30, 40);
    const Point a(1, 2, 3);
    check("coincident", a, a, box, 0);
    check("interior", a, Point(4, 6, 3), box, 5);
    check("face", a, Point(18, 2, 3), box, 3);
    check("reverse", Point(18, 2, 3), a, box, 3);
    check("edge", a, Point(18, 28, 3), box, 5);
    check("corner", a, Point(18, 28, 31), box, 13);
    check("translated pair", Point(6, 7, 8), Point(23, 33, 36), box, 13);
    check("periodic copy", a, Point(41, -28, 43), box, 0);
    check("half box", a, Point(11, 2, 3), box, 10);

    // Frame zero of D4out-NPT331. The nearest O2073 image is one cell up in z.
    check("O444-O2073", Point(41.472604281, 28.931142820, 55.997550364),
          Point(43.604107007, 30.508747637, 6.588207569),
          Point(48.53050, 48.53050, 48.53050), 2.7936545040305965);
    if (failures)
        return 1;
    std::cout << "All minimum-image distance checks passed\n";
}
