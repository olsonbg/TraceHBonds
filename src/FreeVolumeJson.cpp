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
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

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

bool FreeVolumeJson::open(const char *path)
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
	file.open(temporary, std::ios::binary);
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
	if (link(temporary.c_str(), target.c_str()) != 0)
	{
		std::cerr << "Cannot publish --json output " << target << ": " << std::strerror(errno) << "\n";
		return false;
	}
	return true;
}

FreeVolumeJson::~FreeVolumeJson()
{
	// Unlink private storage even on reader failure. The stream members
	// then close in reverse declaration order, filters before file.
	if (!temporary.empty())
		unlink(temporary.c_str());
	if (!directory.empty())
		rmdir(directory.c_str());
}
