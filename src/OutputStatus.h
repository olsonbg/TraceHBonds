/** @file
 * @brief Check analysis files on the thread that owns each stream.
 */
#pragma once

#include <cstdio>
#include <fstream>
#include <string>

/// Keep failures across successive files without interrupting cleanup or later jobs.
class OutputStatus
{
	const bool report;
	bool success = true;

public:
	explicit OutputStatus(bool dedicated) : report(dedicated) {}

	bool enabled() const { return report; }
	bool ok() const { return success; }

	/// Closing can reveal a buffered write failure. Frame numbers are one-based.
	bool finish(std::ofstream &out, const std::string &path, unsigned int frame = 0)
	{
		const bool opened = out.is_open();
		if (opened)
			out.close();
		if (!report || (opened && out))
			return true;

		success = false;
		const std::string where = frame ? " for frame " + std::to_string(frame) : "";
		std::fprintf(stderr, "Cannot %s output '%s'%s. Results are incomplete.\n",
		             opened ? "write or close" : "open", path.c_str(), where.c_str());
		return false;
	}
};
