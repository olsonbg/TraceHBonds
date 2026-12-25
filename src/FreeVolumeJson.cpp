/** @file
 * @brief Stream plain or compressed trajectory JSON and publish after successful close.
 */
#include "FreeVolumeJson.h"
#include <boost/iostreams/concepts.hpp>
#ifdef USE_ZSTD
#include <boost/iostreams/filter/zstd.hpp>
#endif
#ifdef USE_ZLIB
#include <boost/iostreams/filter/gzip.hpp>
#endif
#ifdef USE_BZIP2
#include <boost/iostreams/filter/bzip2.hpp>
#endif
#ifdef USE_LZMA
#include <boost/iostreams/filter/lzma.hpp>
#endif
#include <iostream>

namespace {
/// Write through the file stream so its error state also records short filter writes.
struct JsonSink : boost::iostreams::sink
{
	std::ofstream &file;
	explicit JsonSink(std::ofstream &dest) : file(dest) {}

	std::streamsize write(const char *bytes, std::streamsize count)
	{
		if (!file.write(bytes, count))
			throw std::ios_base::failure("short JSON write");
		return count;
	}
};
}

bool FreeVolumeJson::open(const char *path, const OutputPolicy &policy)
{
	target = path;
	const auto problem = result.prepare(path, policy);
	if (!problem.empty())
	{
		std::cerr << "Cannot create --json output " << path << ": " << problem << "\n";
		return false;
	}
	file.open(result.stagingPath(), std::ios::binary);
	const auto dot = target.find_last_of('.');
	const auto suffix = dot == std::string::npos ? "" : target.substr(dot);
	try
	{
		if (suffix == ".gz" || suffix == ".bz2" || suffix == ".xz" || suffix == ".zst")
		{
#ifdef USE_ZSTD
			if (suffix == ".zst")
				filters.push(boost::iostreams::zstd_compressor());
#endif
#ifdef USE_ZLIB
			if (suffix == ".gz")
				filters.push(boost::iostreams::gzip_compressor());
#endif
#ifdef USE_BZIP2
			if (suffix == ".bz2")
				filters.push(boost::iostreams::bzip2_compressor());
#endif
#ifdef USE_LZMA
			if (suffix == ".xz")
				filters.push(boost::iostreams::lzma_compressor());
#endif
			if (filters.empty())
			{
				std::cerr << "This build lacks " << suffix << " compression for --json " << path << "\n";
				return false;
			}
			filters.push(JsonSink(file));
			stream = &filters;
		}
		if (file && (*stream << "["))
			return true;
	}
	catch (const std::exception &error)
	{
		std::cerr << "Cannot initialize --json output " << path << ": " << error.what() << "\n";
		return false;
	}
	std::cerr << "Cannot open --json output " << path << "\n";
	return false;
}

bool FreeVolumeJson::publish()
{
	*stream << "]\n";
	const bool written = stream->good() && !first;
	try
	{
		// Finalize the compressor including its trailer before checking the file.
		filters.reset();
	}
	catch (const std::exception &error)
	{
		std::cerr << "Failed writing --json output " << target << ": " << error.what() << "\n";
		return false;
	}
	file.close();
	if (!written || !file)
	{
		std::cerr << "Failed writing --json output " << target << "\n";
		return false;
	}
	const auto error = result.publish();
	if (!error.empty())
	{
		std::cerr << "Cannot publish --json output " << target << ": " << error << "\n";
		return false;
	}
	return true;
}
