/** @file
 * @brief Selection by one-based positions in trajectory file order.
 */
#pragma once
#include <cstddef>
#include <vector>

/// Consume a positive decimal integer, leaving the delimiter for the caller.
bool readPositiveNumber(const char *&text, std::size_t &value);

/// A union of inclusive ranges. An empty list denotes all frames.
class FrameSelection {
	// Doxygen 1.9.8 links this private type to a missing nested-classes section.
	/// @cond
	struct Range {
		std::size_t first, last, stride;
		bool contains(std::size_t n) const
		{
			return first <= n && n <= last && (n - first) % stride == 0;
		}
	};
	/// @endcond
	std::vector<Range> ranges;

public:
	/// Parse all or a list such as 1,5-9,10-50:5.
	bool parse(const char *text);
	/// Omitted selection and explicit all use the identity mapping.
	bool all() const { return ranges.empty(); }
	/// Test each fully validated input frame exactly once.
	bool contains(std::size_t number) const;
	/// True if the union contains no missing positions between its endpoints.
	bool contiguous() const;
	/// Diagnose unavailable positions after clean EOF.
	bool complete(const char *path, std::size_t total) const;
};
