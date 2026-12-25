/** @file
 * @brief Check analysis files on the thread that owns each stream.
 */
#pragma once

#include "ResultFile.h"
#include <cstdio>
#include <fstream>
#include <string>

/// Keep failures across successive files without interrupting cleanup or later jobs.
class OutputStatus
{
	const OutputPolicy *policy;
	ResultFile result;
	std::string error;
	bool success = true;

public:
	explicit OutputStatus(const OutputPolicy *settings) : policy(settings) {}

	void open(std::ofstream &out, const std::string &path)
	{
		if (!policy)
			out.open(path);
		else
		{
			error = result.prepare(path, *policy);
			if (error.empty())
				out.open(result.stagingPath());
		}
	}

	void skipped(const std::string &path)
	{
		struct stat info;
		if (policy && (lstat(path.c_str(), &info) == 0 || errno != ENOENT))
		{
			std::fprintf(stderr, "No new result for '%s'. Check for stale output. Existing files were left unchanged.\n", path.c_str());
			success = false;
		}
	}

	bool enabled() const { return policy != nullptr; }
	bool ok() const { return success; }

	/// Closing can reveal a buffered write failure. Frame numbers are one-based.
	bool finish(std::ofstream &out, const std::string &path, unsigned int frame = 0)
	{
		const bool opened = out.is_open();
		if (opened)
			out.close();
		if (!policy)
			return true;
		const bool written = opened && out;
		if (written)
			error = result.publish();
		result.discard();
		if (written && error.empty())
			return true;

		success = false;
		const std::string where = frame ? " for frame " + std::to_string(frame) : "";
		std::fprintf(stderr, "Cannot %s output '%s'%s%s%s. Results are incomplete.\n",
		             written ? "publish" : opened ? "write or close" : "open", path.c_str(), where.c_str(),
		             error.empty() ? "" : ": ", error.c_str());
		return false;
	}
};
