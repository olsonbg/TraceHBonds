/** @file
 * @brief Stream complete FreeVolume frame objects to a private trajectory file.
 */
#pragma once

#include <boost/iostreams/filtering_stream.hpp>
#include "ResultFile.h"
#include <fstream>
#include <mutex>
#include <string>

/// Owned by the command line until the reader and all frame jobs finish.
class FreeVolumeJson
{
	std::mutex mutex;
	ResultFile result;
	std::ofstream file;
	boost::iostreams::filtering_ostream filters;
	std::ostream *stream = &file;
	std::string target;
	bool first = true;

public:
	/// Reserve private storage beside the destination before starting workers.
	bool open(const char *path, const OutputPolicy &policy);

	/// Stream under one lock without copying or retaining the worker's sites.
	template<class Writer>
	void append(Writer write)
	{
		std::lock_guard<std::mutex> lock(mutex);
		auto &output = *stream;
		if (!first)
			output << ",\n";
		first = false;
		output << std::defaultfloat;
		output.precision(6);
		write(output);
	}

	/// Publish only after clean EOF and successful close. New paths use exclusive creation.
	bool publish();

};
