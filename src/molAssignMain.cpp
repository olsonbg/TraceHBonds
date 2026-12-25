/** @file
 * @brief Export fixed molecule assignments and rewrite LAMMPS data and text dumps.
 */
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <getopt.h>
#include "deleteVectorPointers.h"
#include "help.h"
#include "ReadLAMMPS.h"
#include "OpenFile.h"

namespace {

void help()
{
	auto &out = std::cout;
	out << "MolAssign Version " << TraceHBonds_VERSION << "\n\n";
	HelpIndented("Usage: MolAssign -i DATA [--output-map FILE] [--output-data FILE] "
	             "[-t DUMP --output-trajectory FILE] [--select-molecule IDS] "
	             "(-m RANGES | --use-molecule-ids | --molecules-from-bonds)", 0, 76, out);
	out << "\n";
	HelpOption("--input FILE", "-i FILE", "LAMMPS data file with Atoms # full. No trajectory required.", out);
	HelpOption("--trajectory FILE", "-t FILE", "Text dump with id and mol columns in any order. "
	           "Requires --output-trajectory.", out);
	out << "Choose one or more outputs. Each path must be new.\n";
	HelpOption("--output-trajectory FILE", nullptr, "Write an uncompressed dump with assigned molecule IDs. "
	           "Each input frame must contain every topology atom exactly once.", out);
	HelpOption("--select-molecule IDS", nullptr, "Keep assigned molecule IDs in data, dump and optional map. "
	           "Specify once, e.g. 2,5-8. All IDs in inclusive ranges must exist. "
	           "Requires data or trajectory output.", out);
	HelpOption("--output-data FILE", nullptr, "Write uncompressed data with assigned molecule IDs "
	           "in Atoms # full. Selection also filters velocities and interactions. "
	           "Use positive IDs in a range file.", out);
	HelpOption("--output-map FILE", nullptr, "Write a new text file with header # AtomID MoleculeID "
	           "and one row per atom in ascending atom ID order.", out);
	out << "Choose one molecule source\n";
	HelpOption("--molecules FILE", "-m FILE", "Read inclusive atom ID ranges from a molecule file.", out);
	HelpOption("--use-molecule-ids", nullptr, "Read data file molecule IDs. Each zero-ID atom gets its own molecule.", out);
	HelpOption("--molecules-from-bonds", nullptr, "Group connected atoms by data file bonds. "
	           "Number groups from 1 by minimum atom ID. Crosslinks join groups.", out);
	out << "Options\n";
	HelpOption("--verbose", nullptr, "Report topology setup.", out);
	HelpOption("--version", nullptr, "Show the version and exit. Use alone.", out);
	HelpOption("--help", "-h", "Show this help.", out);
	out << "\nExample\n";
	HelpIndented("MolAssign -i system.data --molecules-from-bonds --select-molecule 1 "
	             "--output-data first.data -t run.dump --output-trajectory first.dump", 2, 76, out);
	HelpIndented("Keep inputs unchanged. Data selection reads the data file three times, "
	             "rejects unsupported sections and keeps interactions only when all atoms "
	             "are selected. Use --use-molecule-ids to preserve the assigned IDs on readback. "
	             "Discard partial outputs after failure. See TESTING.md (MA06) for regression "
	             "and timing results.", 0, 76, out);
}

bool readID(const char *&text, unsigned int &id)
{
	if (*text < '0' || *text > '9')
		return false;
	char *end;
	errno = 0;
	const auto value = std::strtoul(text, &end, 10);
	if (errno || value > std::numeric_limits<unsigned int>::max())
		return false;
	text = end;
	id = static_cast<unsigned int>(value);
	return true;
}

bool selectMolecules(const char *text, const LammpsMoleculeMap &ids, std::set<unsigned int> &selected)
{
	std::set<unsigned int> available;
	for (const auto &entry : ids)
		available.insert(entry.second);

	for (;;) {
		unsigned int first, last;
		if (!readID(text, first))
			break;
		last = first;
		if (*text == '-') {
			++text;
			if (!readID(text, last) || last < first)
				break;
		}
		if (*text && *text != ',')
			break;
		// Stop at the first gap. Never expand a range beyond the topology.
		auto it = available.lower_bound(first);
		for (auto id = first; ; ++id, ++it) {
			if (it == available.end() || *it != id) {
				std::cerr << "Unknown molecule ID " << id << " in --select-molecule.\n";
				return false;
			}
			selected.insert(id);
			if (id == last)
				break;
		}
		if (!*text)
			return true;
		++text;
	}
	std::cerr << "Invalid --select-molecule. Use unsigned IDs or ascending ranges, e.g. 2,5-8.\n";
	return false;
}

bool writeMap(const char *path, const LammpsMoleculeMap &ids, const std::set<unsigned int> &selected)
{
	// Exclusive creation also protects inputs reached through aliases or links.
	auto *file = std::fopen(path, "wx");
	if (!file) {
		std::cerr << path << ": Cannot create molecule map: " << std::strerror(errno) << "\n";
		return false;
	}
	bool ok = std::fprintf(file, "# AtomID MoleculeID\n") >= 0;
	for (const auto &entry : ids) {
		if (!ok)
			break;
		if (!selected.empty() && !selected.count(entry.second))
			continue;
		ok = std::fprintf(file, "%u %u\n", entry.first, entry.second) >= 0;
	}
	if (std::fclose(file) != 0 || !ok) {
		std::cerr << path << ": Failed writing molecule map. Output may be incomplete.\n";
		return false;
	}
	return true;
}

// TraceCore identifies the atom rows. Check their original IDs on the second
// pass and edit the token in place so no coordinate or comment is reformatted.
bool replaceMolecule(std::string &row, unsigned int atom, unsigned int molecule)
{
	const auto pos = row.find_first_not_of(" \t\r");
	if (pos == std::string::npos)
		return false;
	const char *start = row.c_str() + pos;
	char *end;
	errno = 0;
	const auto id = std::strtoul(start, &end, 10);
	if (errno || start == end || id != atom || (*end != ' ' && *end != '\t'))
		return false;
	const auto first = row.find_first_not_of(" \t", end - row.c_str());
	if (first == std::string::npos)
		return false;
	const auto last = row.find_first_of(" \t", first);
	if (last == std::string::npos)
		return false;
	row.replace(first, last - first, std::to_string(molecule));
	return true;
}

bool writeData(const char *data, const char *path, const std::vector<int> &lines,
               const std::vector<thbAtom *> &atoms, const LammpsMoleculeMap &ids,
               const LammpsDataSubset &plan)
{
	std::ifstream file;
	boost::iostreams::filtering_istream input;
	if (!openfile(data, &input, &file))
		return false;
	auto *output = std::fopen(path, "wbx");
	if (!output) {
		std::cerr << path << ": Cannot create data file: " << std::strerror(errno) << "\n";
		return false;
	}
	std::string row;
	size_t next = 0;
	int line = 0;
	bool ok = true;
	while (std::getline(input, row)) {
		++line;
		if (!plan.omit.empty()) {
			if (static_cast<size_t>(line) >= plan.omit.size()) {
				std::cerr << data << ":" << line << ": Data file changed during extraction\n";
				ok = false;
				break;
			}
			if (plan.omit[line]) {
				if (next < lines.size() && line == lines[next])
					++next;
				continue;
			}
			const auto count = plan.counts.find(line);
			if (count != plan.counts.end()) {
				const auto first = row.find_first_not_of(" \t\r");
				if (first == std::string::npos) {
					ok = false;
					break;
				}
				row.replace(first, row.find_first_of(" \t", first) - first, std::to_string(count->second));
			}
		}
		if (next < lines.size() && line == lines[next]) {
			const auto id = atoms[next]->ID;
			if (!replaceMolecule(row, id, ids.at(id))) {
				std::cerr << data << ":" << line << ": Expected atom " << id << " during rewrite\n";
				ok = false;
				break;
			}
			++next;
		}
		// getline retains CR and sets eof on a final line without LF.
		if (!input.eof())
			row.push_back('\n');
		if (std::fwrite(row.data(), 1, row.size(), output) != row.size()) {
			ok = false;
			break;
		}
	}
	if (ok && (!completeInputStream(input) || next != lines.size() ||
	           (!plan.omit.empty() && static_cast<size_t>(line) + 1 != plan.omit.size()))) {
		std::cerr << data << ":" << line + 1 << ": Incomplete input during rewrite\n";
		ok = false;
	}
	if (std::fclose(output) != 0 || !ok) {
		std::cerr << path << ": Data rewrite failed. Output may be incomplete.\n";
		return false;
	}
	return true;
}

} // namespace

/// Load topology once and export its numeric membership before exiting.
int main(int argc, char **argv)
{
	if (argc == 2 && std::strcmp(argv[1], "--version") == 0) {
		std::cout << "MolAssign Version " << TraceHBonds_VERSION << "\n";
		return 0;
	}
	const option options[] = {
		{"input", required_argument, nullptr, 'i'},
		{"trajectory", required_argument, nullptr, 't'},
		{"output-trajectory", required_argument, nullptr, 'T'},
		{"select-molecule", required_argument, nullptr, 's'},
		{"output-data", required_argument, nullptr, 'D'},
		{"output-map", required_argument, nullptr, 'o'},
		{"molecules", required_argument, nullptr, 'm'},
		{"use-molecule-ids", no_argument, nullptr, 'd'},
		{"molecules-from-bonds", no_argument, nullptr, 'b'},
		{"verbose", no_argument, nullptr, 'v'},
		{"help", no_argument, nullptr, 'h'},
		{nullptr, 0, nullptr, 0}
	};
	const char *data = nullptr;
	const char *output = nullptr;
	const char *trajectory = nullptr;
	const char *outputTrajectory = nullptr;
	const char *selection = nullptr;
	const char *outputData = nullptr;
	LammpsMoleculeSource source;
	unsigned int sources = 0;
	int c;
	while ((c = getopt_long(argc, argv, "i:m:t:h", options, nullptr)) != -1) {
		switch (c) {
		case 'i':
			if (data) {
				std::cerr << "Specify --input only once.\n";
				return 1;
			}
			data = optarg;
			break;
		case 't':
		case 'T': {
			auto &path = c == 't' ? trajectory : outputTrajectory;
			if (path || !*optarg) {
				std::cerr << "Specify each trajectory path once with a nonempty filename.\n";
				return 1;
			}
			path = optarg;
			break;
		}
		case 's':
			if (selection) {
				std::cerr << "Specify --select-molecule only once.\n";
				return 1;
			}
			selection = optarg;
			break;
		case 'D':
			if (outputData) {
				std::cerr << "Specify --output-data only once.\n";
				return 1;
			}
			outputData = optarg;
			break;
		case 'o':
			if (output) {
				std::cerr << "Specify --output-map only once.\n";
				return 1;
			}
			output = optarg;
			break;
		case 'm':
			++sources;
			source.file = optarg;
			break;
		case 'd':
			++sources;
			source.kind = LammpsMoleculeSource::DataIds;
			break;
		case 'b':
			++sources;
			source.kind = LammpsMoleculeSource::Bonds;
			break;
		case 'v':
			THB_VERBOSE = true;
			break;
		case 'h':
			help();
			return 1;
		default:
			return 1;
		}
	}
	if (selection && !outputTrajectory && !outputData) {
		std::cerr << "--select-molecule requires --output-trajectory or --output-data.\n";
		return 1;
	}
	if ((trajectory == nullptr) != (outputTrajectory == nullptr)) {
		std::cerr << "Use --trajectory FILE and --output-trajectory FILE together.\n";
		return 1;
	}
	if (!data || !*data || (!output && !outputData && !outputTrajectory) || sources != 1 ||
	    (output && !*output) || (outputData && !*outputData) ||
	    (source.file && !*source.file) || optind != argc) {
		std::cerr << "MolAssign requires --input FILE, at least one output and exactly one of "
		             "--molecules FILE, --use-molecule-ids or --molecules-from-bonds.\n";
		return 1;
	}

	if ((output && outputData && std::strcmp(output, outputData) == 0) ||
	    (outputTrajectory && ((output && std::strcmp(output, outputTrajectory) == 0) ||
	                          (outputData && std::strcmp(outputData, outputTrajectory) == 0)))) {
		std::cerr << "Use separate paths for all outputs.\n";
		return 1;
	}

	LammpsAtomIndex index;
	std::vector<thbAtom *> atoms;
	std::vector<thbMolecule *> molecules;
	std::vector<thbBond *> bonds;
	LammpsMoleculeMap ids;
	std::vector<int> lines;
	bool ok = ReadLAMMPSConnections(data, source, &atoms, index, &molecules, &bonds,
	                                &ids, outputData ? &lines : nullptr);
	std::set<unsigned int> selected;
	if (ok && selection)
		ok = selectMolecules(selection, ids, selected);
	// A zero in a range file is a literal label. In a data file it would
	// instead request an independent molecule for every such atom.
	if (ok && outputData && source.file) {
		for (const auto &entry : ids) {
			if (!entry.second && (selected.empty() || selected.count(0))) {
				std::cerr << source.file << ": Molecule ID zero for atom " << entry.first
				          << " cannot be preserved with --output-data. Use positive range IDs.\n";
				ok = false;
				break;
			}
		}
	}
	LammpsDataSubset plan;
	if (ok && outputData && selection)
		ok = PlanLAMMPSSubset(data, ids, selected, lines, plan);
	if (ok && outputTrajectory)
		ok = RewriteLAMMPSTrajectory(trajectory, outputTrajectory, ids, selected);
	if (ok && outputData)
		ok = writeData(data, outputData, lines, atoms, ids, plan);
	DeleteVectorPointers(bonds);
	DeleteVectorPointers(molecules);
	DeleteVectorPointers(atoms);
	return ok && (!output || writeMap(output, ids, selected)) ? 0 : 1;
}
