/** @file
 * @brief Publish one complete analysis result beside its destination.
 */
#pragma once

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

/// Immutable during analysis. Remember input identities even through path aliases.
struct OutputPolicy
{
	bool overwrite = false;
	std::vector<struct stat> inputs;

	void protect(const char *path)
	{
		struct stat info;
		if (path && stat(path, &info) == 0)
			inputs.push_back(info);
	}
};

/// A private sibling directory keeps partial writes away from earlier results.
class ResultFile
{
	std::string directory, temporary, target;
	// Doxygen 1.9.8 mistakes the braced initializer for a nested type.
	/// @cond
	struct stat previous{};
	/// @endcond
	bool replace = false;

	static bool same(const struct stat &a, const struct stat &b)
	{
		return a.st_dev == b.st_dev && a.st_ino == b.st_ino;
	}

public:
	ResultFile() = default;
	ResultFile(const ResultFile &) = delete;
	ResultFile &operator=(const ResultFile &) = delete;

	void discard()
	{
		if (!temporary.empty())
			unlink(temporary.c_str());
		if (!directory.empty())
			rmdir(directory.c_str());
		temporary.clear();
		directory.clear();
	}

	~ResultFile() { discard(); }

	/// Return an empty error string on success. Never follow destination links.
	std::string prepare(const std::string &path, const OutputPolicy &policy)
	{
		discard();
		target = path;
		replace = lstat(path.c_str(), &previous) == 0;
		if (!replace && errno != ENOENT)
			return std::strerror(errno);
		if (replace)
		{
			if (!S_ISREG(previous.st_mode) || previous.st_nlink != 1)
				return "expected a regular file without links";
			for (const auto &input : policy.inputs)
				if (same(previous, input))
					return "refusing to replace an input file";
			if (!policy.overwrite)
				return "already exists. Choose a new path or use --overwrite";
			if (access(path.c_str(), W_OK) != 0)
				return std::strerror(errno);
		}
		const auto slash = path.find_last_of('/');
		const auto pattern = path.substr(0, slash + 1) + ".tracecore-XXXXXX";
		std::vector<char> name(pattern.begin(), pattern.end());
		name.push_back(0);
		if (!mkdtemp(name.data()))
			return std::strerror(errno);
		directory = name.data();
		temporary = directory + "/result";
		return {};
	}

	const std::string &stagingPath() const { return temporary; }

	/// New destinations use exclusive publication even when overwrite was requested.
	std::string publish()
	{
		if (replace)
		{
			struct stat current;
			if (lstat(target.c_str(), &current) || !same(previous, current) || current.st_nlink != 1)
				return "destination changed during calculation";
			if (chmod(temporary.c_str(), previous.st_mode & 0777) ||
			    rename(temporary.c_str(), target.c_str()))
				return std::strerror(errno);
		}
		else if (link(temporary.c_str(), target.c_str()))
			return std::strerror(errno);
		return {};
	}
};
