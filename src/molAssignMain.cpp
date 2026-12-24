/** @file
 * @brief Export fixed LAMMPS molecule assignments without processing frames.
 */
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <getopt.h>
#include "deleteVectorPointers.h"
#include "help.h"
#include "ReadLAMMPS.h"

namespace {

void help()
{
	auto &out = std::cout;
	out << "MolAssign Version " << TraceHBonds_VERSION << "\n\n";
	HelpIndented("Usage: MolAssign -i DATA --output-map FILE "
	             "(-m RANGES | --use-molecule-ids | --molecules-from-bonds)", 0, 76, out);
	out << "\n";
	HelpOption("--input FILE", "-i FILE", "LAMMPS data file with Atoms # full. No trajectory required.", out);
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
}

bool writeMap(const char *path, const LammpsMoleculeMap &ids)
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
		ok = std::fprintf(file, "%u %u\n", entry.first, entry.second) >= 0;
	}
	if (std::fclose(file) != 0 || !ok) {
		std::cerr << path << ": Failed writing molecule map. Output may be incomplete.\n";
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
	LammpsMoleculeSource source;
	unsigned int sources = 0;
	int c;
	while ((c = getopt_long(argc, argv, "i:m:h", options, nullptr)) != -1) {
		switch (c) {
		case 'i':
			if (data) {
				std::cerr << "Specify --input only once.\n";
				return 1;
			}
			data = optarg;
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
	if (!data || !*data || !output || !*output || sources != 1 ||
	    (source.file && !*source.file) || optind != argc) {
		std::cerr << "MolAssign requires --input FILE, --output-map FILE and exactly one of "
		             "--molecules FILE, --use-molecule-ids or --molecules-from-bonds.\n";
		return 1;
	}

	LammpsAtomIndex index;
	std::vector<thbAtom *> atoms;
	std::vector<thbMolecule *> molecules;
	std::vector<thbBond *> bonds;
	LammpsMoleculeMap ids;
	const bool loaded = ReadLAMMPSConnections(data, source, &atoms, index, &molecules, &bonds, &ids);
	DeleteVectorPointers(bonds);
	DeleteVectorPointers(molecules);
	DeleteVectorPointers(atoms);
	return loaded && writeMap(output, ids) ? 0 : 1;
}
