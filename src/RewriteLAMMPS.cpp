/** @file
 * @brief Stream text dumps without converting coordinates or discarding columns.
 */
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include "OpenFile.h"
#include "ReadLAMMPS.h"

namespace {

struct Field {
	size_t start, length;
};

// Keep offsets into the original line, including its unmodified separators.
void split(const std::string &line, std::vector<Field> &fields)
{
	fields.clear();
	const char *space = " \t\r\n";
	size_t pos = 0;
	while ((pos = line.find_first_not_of(space, pos)) != std::string::npos) {
		auto end = line.find_first_of(space, pos);
		if (end == std::string::npos)
			end = line.size();
		fields.push_back({pos, end - pos});
		pos = end;
	}
}

bool rewrite(boost::iostreams::filtering_istream &input, const char *path,
             FILE *out, const LammpsMoleculeMap &ids, const std::set<unsigned int> &selected)
{
	// A frame stamp avoids clearing a set or indexing an array by external ID.
	struct Assignment { unsigned int molecule; bool keep; size_t seen; };
	std::unordered_map<unsigned int, Assignment> assignments;
	assignments.reserve(ids.size());
	size_t retained = 0;
	for (const auto &entry : ids) {
		const bool keep = selected.empty() || selected.count(entry.second);
		assignments.emplace(entry.first, Assignment{entry.second, keep, 0});
		if (keep)
			++retained;
	}

	size_t frame = 0, fileLine = 0, frameLine = 0;
	std::string line;
	std::vector<Field> fields;
	auto error = [&](const std::string &reason) {
		if (std::ferror(out))
			return false;
		std::cerr << "Error reading " << path << ", frame " << frame
		          << ", frame line " << frameLine << ": " << reason
		          << " (file line " << fileLine << ")\n";
		return false;
	};
	auto next = [&]() {
		++fileLine;
		++frameLine;
		if (!std::getline(input, line))
			return false;
		if (!input.eof())
			line.push_back('\n');
		split(line, fields);
		return true;
	};
	auto emit = [&]() {
		return std::fwrite(line.data(), 1, line.size(), out) == line.size();
	};
	auto token = [&](size_t i) {
		return line.substr(fields[i].start, fields[i].length);
	};
	auto integer = [&](long long &value) {
		std::istringstream stream(line);
		char extra;
		return (stream >> value) && !(stream >> extra);
	};

	for (;;) {
		++frame;
		frameLine = 0;
		while (true) {
			if (!next()) {
				if (!completeInputStream(input))
					return error("input stream failure or incomplete compressed data");
				return frame > 1 || error("empty LAMMPS trajectory");
			}
			if (!fields.empty())
				break;
			if (!emit())
				return false;
		}
		long long timestep, count;
		if (fields.size() != 2 || token(0) != "ITEM:" || token(1) != "TIMESTEP")
			return error("expected ITEM: TIMESTEP");
		if (!emit() || !next() || !integer(timestep))
			return error("expected integer timestep");
		if (!emit() || !next() || fields.size() != 4 || token(0) != "ITEM:" ||
		    token(1) != "NUMBER" || token(2) != "OF" || token(3) != "ATOMS")
			return error("expected ITEM: NUMBER OF ATOMS");
		if (!emit() || !next() || !integer(count) || count <= 0 ||
		    static_cast<unsigned long long>(count) != ids.size())
			return error("frame atom count does not match topology");
		if (retained != ids.size())
			line.replace(fields[0].start, fields[0].length, std::to_string(retained));
		if (!emit() || !next() || fields.size() < 3 || token(0) != "ITEM:" ||
		    token(1) != "BOX" || token(2) != "BOUNDS")
			return error("expected ITEM: BOX BOUNDS");
		const size_t width = fields.size() > 3 && token(3) == "xy" ? 3 :
		                     fields.size() > 3 && token(3) == "abc" ? 4 : 2;
		for (int axis = 0; axis < 3; ++axis) {
			if (!emit() || !next() || fields.size() != width)
				return error("missing or invalid box bounds");
			std::istringstream bounds(line);
			double value;
			for (size_t i = 0; i < fields.size(); ++i)
				if (!(bounds >> value) || !std::isfinite(value))
					return error("invalid box bounds");
			char extra;
			if (bounds >> extra)
				return error("invalid box bounds");
		}
		if (!emit() || !next() || fields.size() < 2 || token(0) != "ITEM:" || token(1) != "ATOMS")
			return error("expected ITEM: ATOMS");
		const size_t columns = fields.size() - 2;
		size_t id = columns, mol = columns;
		for (size_t i = 0; i < columns; ++i) {
			const auto name = token(i + 2);
			if (name != "id" && name != "mol")
				continue;
			auto &column = name == "id" ? id : mol;
			if (column != columns)
				return error("duplicate " + name + " column");
			column = i;
		}
		if (id == columns || mol == columns)
			return error(id == columns ? "missing id column" : "missing mol column");
		if (!emit())
			return false;
		for (size_t row = 0; row < ids.size(); ++row) {
			if (!next() || fields.empty() || token(0) == "ITEM:")
				return error("missing atom rows in trajectory");
			if (fields.size() != columns)
				return error("atom row does not match column count");
			const char *start = line.c_str() + fields[id].start;
			char *end;
			errno = 0;
			const auto atom = std::strtoul(start, &end, 10);
			if (errno || *start == '-' || !atom || atom > std::numeric_limits<unsigned int>::max() ||
			    end != start + fields[id].length)
				return error("invalid atom ID " + token(id));
			auto found = assignments.find(static_cast<unsigned int>(atom));
			if (found == assignments.end())
				return error("unknown atom ID " + token(id));
			auto &assignment = found->second;
			if (assignment.seen == frame)
				return error("duplicate atom ID " + token(id));
			assignment.seen = frame;
			// Validate excluded rows too, so filtering cannot hide an invalid frame.
			if (!assignment.keep)
				continue;
			line.replace(fields[mol].start, fields[mol].length, std::to_string(assignment.molecule));
			if (!emit())
				return false;
		}
	}
}

} // namespace

bool RewriteLAMMPSTrajectory(const char *path, const char *output, const LammpsMoleculeMap &ids,
                             const std::set<unsigned int> &selected)
{
	std::ifstream file;
	boost::iostreams::filtering_istream input;
	if (!openfile(path, &input, &file))
		return false;
	auto *out = std::fopen(output, "wbx");
	if (!out) {
		std::cerr << output << ": Cannot create trajectory: " << std::strerror(errno) << "\n";
		return false;
	}
	const bool ok = rewrite(input, path, out, ids, selected);
	if (std::fclose(out) != 0 || !ok) {
		std::cerr << output << ": Trajectory rewrite failed. Output may be incomplete.\n";
		return false;
	}
	return true;
}
