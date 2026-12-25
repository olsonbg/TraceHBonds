#include "FrameSelection.h"
#include <algorithm>
#include <limits>
#include <random>
#include <string>

int main()
{
    FrameSelection selection;
    const auto last = std::to_string(std::numeric_limits<size_t>::max());
    if (!selection.parse(("1-" + last + ":2,2-" + last + ":2").c_str()) ||
        !selection.contiguous() || !selection.parse(("2-99," + last).c_str()) ||
        selection.contiguous())
        return 1;

    // Compare the periodic shortcut with explicit enumeration on small unions.
    std::mt19937 random(2026);
    for (int trial = 0; trial < 10000; ++trial) {
        std::string list;
        bool selected[32] = {};
        const int terms = 1 + random() % 12;
        for (int i = 0; i < terms; ++i) {
            int a = random() % 32, b = random() % 32, step = 1 + random() % 8;
            if (a > b)
                std::swap(a, b);
            if (i)
                list += ",";
            list += std::to_string(a+1) + "-" + std::to_string(b+1) + ":" + std::to_string(step);
            for (int j = a; j <= b; j += step)
                selected[j] = true;
        }
        const auto first = std::find(selected, selected+32, true);
        const auto gap = std::find(first, selected+32, false);
        const bool contiguous = std::find(gap, selected+32, true) == selected+32;
        if (!selection.parse(list.c_str()) || selection.contiguous() != contiguous)
            return 1;
    }
}
