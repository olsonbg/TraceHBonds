/** @file
 * @brief Parse frame lists without expanding ranges or counting overlaps twice.
 */
#include "FrameSelection.h"
#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>

/// Consume one positive decimal number and advance to its delimiter.
bool readPositiveNumber(const char *&text, size_t &value)
{
	if (*text < '0' || *text > '9')
		return false;
	char *end;
	errno = 0;
	const auto number = std::strtoull(text, &end, 10);
	if (errno || !number || number > std::numeric_limits<size_t>::max())
		return false;
	value = number;
	text = end;
	return true;
}

// Store one interval per term, even for ranges far beyond the end of the dump.
bool FrameSelection::parse(const char *text)
{
	ranges.clear();
	if (std::strcmp(text, "all") == 0)
		return true;
	for (;;) {
		Range range;
		if (!readPositiveNumber(text, range.first))
			return false;
		range.last = range.first;
		range.stride = 1;
		if (*text == '-') {
			++text;
			if (!readPositiveNumber(text, range.last) || range.last < range.first)
				return false;
			if (*text == ':') {
				++text;
				if (!readPositiveNumber(text, range.stride))
					return false;
				// Only ordinals reached by the stride must exist.
				range.last -= (range.last - range.first) % range.stride;
			}
		}
		ranges.push_back(range);
		if (!*text)
			return true;
		if (*text++ != ',')
			return false;
	}
}

bool FrameSelection::contains(size_t number) const
{
	return ranges.empty() || std::any_of(ranges.begin(), ranges.end(),
	        [&](const Range &range) { return range.contains(number); });
}

bool FrameSelection::complete(const char *path, size_t total) const
{
	for (const auto &range : ranges) {
		if (range.last > total) {
			std::cerr << path << ": --frames requested frame " << range.last
			          << " but the trajectory contains " << total << " frames.\n";
			return false;
		}
	}
	return true;
}

// A full period of covered positions repeats until one of the contributing
// ranges ends. This also skips huge contiguous or interleaved ranges.
bool FrameSelection::contiguous() const
{
	if (ranges.empty())
		return true;
	size_t first = ranges.front().first, last = ranges.front().last;
	for (const auto &range : ranges) {
		first = std::min(first, range.first);
		last = std::max(last, range.last);
	}
	while (first < last) {
		size_t through = last, period = 1;
		for (size_t n = first; ; ++n) {
			const Range *cover = nullptr;
			for (const auto &range : ranges)
				if (range.contains(n) && (!cover || range.stride < cover->stride))
					cover = &range;
			if (!cover)
				return false;
			if (n == last)
				return true;
			through = std::min(through, cover->last);
			// Compute the common period only if it fits this span.
			size_t a = period, b = cover->stride;
			while (b) {
				const size_t remainder = a % b;
				a = b;
				b = remainder;
			}
			const size_t factor = cover->stride / a;
			if (period > (through - first + 1) / factor)
				period = through - first + 1;
			else
				period *= factor;
			if (n - first + 1 >= period) {
				if (through == last)
					return true;
				first = through + 1;
				break;
			}
		}
	}
	return true;
}
