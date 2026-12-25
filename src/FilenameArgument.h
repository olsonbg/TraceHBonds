/** @file
 * @brief Detect an option accidentally consumed as a separate filename.
 */
#pragma once

#include <cstring>
#include <getopt.h>
#include <iostream>

/// Match the active parser without calling getopt_long again or changing its state.
inline bool IsOptionToken(const char *token, const char *shortOptions, const option *options)
{
	if (token[0] != '-' || !token[1])
		return false;
	if (token[1] != '-')
	{
		const auto *entry = std::strchr(shortOptions, token[1]);
		return token[1] != ':' && entry && (!token[2] || entry[1] == ':');
	}
	// The terminator and standalone version switch are outside the option table.
	if (!token[2] || std::strcmp(token, "--version") == 0)
		return true;
	const char *name = token + 2;
	const auto length = std::strcspn(name, "=");
	if (!length)
		return false;
	unsigned matches = 0;
	for (auto *entry = options; entry->name; ++entry)
	{
		if (std::strncmp(name, entry->name, length) != 0)
			continue;
		if (!entry->name[length])
			return true;
		++matches;
	}
	return matches == 1;
}

/// Call just after parsing a filename. Attached values such as --json=--help
/// are explicit. For a separate token getopt points at the start of argv[optind-1].
inline bool MissingFilename(char *argv[], const char *shortOptions, const option *options)
{
	if (optind < 3 || optarg != argv[optind - 1] || !IsOptionToken(optarg, shortOptions, options))
		return false;
	const char *flag = argv[optind - 2];
	std::cerr << flag << " requires a filename before " << optarg
	          << ". For a literal value use " << flag << (flag[1] == '-' ? "=" : "")
	          << optarg << ".\n";
	return true;
}
