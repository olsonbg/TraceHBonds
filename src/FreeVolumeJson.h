/** @file
 * @brief Stream complete FreeVolume frame objects to a private trajectory file.
 */
#pragma once

#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <mutex>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

/// Owned by the command line until the reader and all frame jobs finish.
class FreeVolumeJson
{
	std::mutex mutex;
	std::ofstream output;
	std::string target, directory, temporary;
	bool first = true;

public:
	/// Reserve private storage beside the destination before starting workers.
	bool open(const char *path)
	{
		target = path;
		struct stat existing;
		if (lstat(path, &existing) == 0 || errno != ENOENT)
		{
			std::cerr << "--json requires a new output file: " << path << "\n";
			return false;
		}
		const auto slash = target.find_last_of('/');
		const auto parent = slash == std::string::npos ? "" : target.substr(0, slash + 1);
		const auto pattern = parent + ".freevolume-XXXXXX";
		std::vector<char> name(pattern.begin(), pattern.end());
		name.push_back('\0');
		if (!mkdtemp(name.data()))
		{
			std::cerr << "Cannot create --json output " << path << ": " << std::strerror(errno) << "\n";
			return false;
		}
		directory = name.data();
		temporary = directory + "/frames";
		output.open(temporary);
		if (!(output << "["))
		{
			std::cerr << "Cannot open --json output " << path << "\n";
			return false;
		}
		return true;
	}

	/// Stream under one lock without copying or retaining the worker's sites.
	template<class Writer>
	void append(Writer write)
	{
		std::lock_guard<std::mutex> lock(mutex);
		if (!first)
			output << ",\n";
		first = false;
		output << std::defaultfloat;
		output.precision(6);
		write(output);
	}

	/// Publish only after clean EOF and successful close. Never replace a racing writer.
	bool publish()
	{
		output << "]\n";
		output.close();
		if (!output || first)
		{
			std::cerr << "Failed writing --json output " << target << "\n";
			return false;
		}
		if (link(temporary.c_str(), target.c_str()) != 0)
		{
			std::cerr << "Cannot publish --json output " << target << ": " << std::strerror(errno) << "\n";
			return false;
		}
		return true;
	}

	/// Remove the private name on both success and failure.
	~FreeVolumeJson()
	{
		if (output.is_open())
			output.close();
		if (!temporary.empty())
			unlink(temporary.c_str());
		if (!directory.empty())
			rmdir(directory.c_str());
	}
};
