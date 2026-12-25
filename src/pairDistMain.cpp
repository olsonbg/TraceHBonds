/** @file
 * @brief Calculate total and molecular pair distributions for selected LAMMPS frames.
 */
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include "PairDistribution.h"
#include <cstring>
#include <getopt.h>
#include <limits>
#include "ReadLAMMPS.h"
#include "deleteVectorPointers.h"
#include "help.h"

namespace {
void help()
{
	auto &out = std::cout;
	out << "PairDist Version " << TraceHBonds_VERSION << "\n\n";
	HelpIndented("Usage: PairDist -i DATA -t DUMP (-m RANGES | --use-molecule-ids | "
	             "--molecules-from-bonds) [--frames LIST] [--bin-width H --rmax C] [--verbose]", 0, 76, out);
	out << "\n";
	HelpIndented("Specify both lengths for per-frame r and total, intramolecular and "
	             "intermolecular R(r), g(r) and G(r) on stdout. "
	             "Omit both to validate input and count selected frames.", 0, 76, out);
	HelpOption("--input FILE", "-i FILE", "LAMMPS data file with Atoms # full.", out);
	HelpOption("--trajectory FILE", "-t FILE", "Fully periodic orthorhombic dump beginning "
	           "with id mol x y z or id mol xs ys zs.", out);
	out << "Choose one molecule source\n";
	HelpMoleculeSources(out);
	out << "Options\n";
	HelpOption("--frames LIST", nullptr, "Use all (default) or comma-separated one-based frame "
	           "numbers and inclusive ranges with optional positive strides, e.g. 1,5-9,10-50:5. "
	           "Count overlaps once in file order. Frame numbers are independent of timesteps.", out);
	HelpOption("--bin-width H", nullptr, "Positive shell width in coordinate units. Shorten the "
	           "last shell at the cutoff. At most 1000000 shells.", out);
	HelpOption("--rmax C", nullptr, "Positive exclusive cutoff in coordinate units, at most half "
	           "the shortest box length of each selected frame.", out);
	HelpOption("--verbose", nullptr, "Report each selected frame number and LAMMPS timestep.", out);
	HelpOption("--version", nullptr, "Show the version and exit. Use alone.", out);
	HelpOption("--help", "-h", "Show this help.", out);
}

struct Range {
	size_t first, last, stride;

	bool contains(size_t n) const
	{
		return first <= n && n <= last && (n - first) % stride == 0;
	}
};

bool positive(const char *&text, size_t &value)
{
	if (*text < '0' || *text > '9')
		return false;
	char *end;
	errno = 0;
	const auto number = std::strtoull(text, &end, 10);
	if (errno || !number || number > std::numeric_limits<size_t>::max())
		return false;
	value = number;
	text = end;
	return true;
}

// Store one interval per term, even for ranges far beyond the end of the dump.
bool parseFrames(const char *text, std::vector<Range> &ranges)
{
	if (std::strcmp(text, "all") == 0)
		return true;
	for (;;) {
		Range range;
		if (!positive(text, range.first))
			return false;
		range.last = range.first;
		range.stride = 1;
		if (*text == '-') {
			++text;
			if (!positive(text, range.last) || range.last < range.first)
				return false;
			if (*text == ':') {
				++text;
				if (!positive(text, range.stride))
					return false;
				// Only ordinals reached by the stride must exist.
				range.last -= (range.last - range.first) % range.stride;
			}
		}
		ranges.push_back(range);
		if (!*text)
			return true;
		if (*text++ != ',')
			return false;
	}
}

bool lengthOption(const char *text, long double &value)
{
	char *end;
	errno = 0;
	value = std::strtold(text, &end);
	return !errno && !*end && std::isfinite(value) &&
	       value >= std::numeric_limits<double>::min() && value <= std::numeric_limits<double>::max();
}

bool selectFrames(const char *path, const std::vector<thbAtom *> &atoms,
                  const LammpsAtomIndex &index, const LammpsMoleculeMap &membership,
                  const std::vector<Range> &ranges,
                  long double width, double cutoff, std::ostream &out)
{
	size_t total = 0, selected = 0;
	// Resolve sparse atom IDs once, in the same order as frame coordinates.
	std::vector<unsigned int> moleculeIds;
	if (width > 0) {
		moleculeIds.reserve(atoms.size());
		for (const auto *atom : atoms)
			moleculeIds.push_back(membership.at(atom->ID));
	}
	std::vector<PairBin> bins;
	const bool ok = ReadLAMMPSFrames(path, atoms, index, [&](LammpsFrame &&frame) {
		total = frame.number;
		if (!ranges.empty() && !std::any_of(ranges.begin(), ranges.end(),
		        [&](const Range &range) { return range.contains(frame.number); }))
			return true;
		++selected;
		if (width > 0) {
			if (const char *error = PairDistribution(frame, moleculeIds, width, cutoff, bins)) {
				std::cerr << path << ", frame " << frame.number << ": " << error << "\n";
				return false;
			}
			out << "# Frame " << frame.number << " timestep " << frame.timestep
			    << "\n# r R(r) g(r) G(r) R_intra g_intra G_intra R_inter g_inter G_inter\n"
			    << std::setprecision(std::numeric_limits<double>::max_digits10);
			for (const auto &bin : bins) {
				out << bin.center;
				for (const auto *part : {&bin.total, &bin.intra, &bin.inter})
					out << ' ' << part->radial << ' ' << part->pair << ' ' << part->reduced;
				out << '\n';
			}
			if (!out)
				return false;
		} else if (THB_VERBOSE)
			out << "Frame " << frame.number << " timestep " << frame.timestep << "\n";
		return true;
	});
	if (!ok)
		return false;
	for (const auto &range : ranges) {
		if (range.last > total) {
			std::cerr << path << ": --frames requested frame " << range.last
			          << " but the trajectory contains " << total << " frames.\n";
			return false;
		}
	}
	if (width > 0)
		out << "# ";
	out << "Selected " << selected << " of " << total << " frames.\n";
	return static_cast<bool>(out.flush());
}
}

/// Parse PairDist options and validate the requested frames without analysis workers.
int main(int argc, char **argv)
{
	if (argc == 2 && std::strcmp(argv[1], "--version") == 0) {
		std::cout << "PairDist Version " << TraceHBonds_VERSION << "\n";
		return 0;
	}
	const option options[] = {
		{"input", required_argument, nullptr, 'i'},
		{"trajectory", required_argument, nullptr, 't'},
		{"molecules", required_argument, nullptr, 'm'},
		{"use-molecule-ids", no_argument, nullptr, 'd'},
		{"molecules-from-bonds", no_argument, nullptr, 'b'},
		{"frames", required_argument, nullptr, 'f'},
		{"bin-width", required_argument, nullptr, 'w'},
		{"rmax", required_argument, nullptr, 'r'},
		{"verbose", no_argument, nullptr, 'v'},
		{"help", no_argument, nullptr, 'h'},
		{nullptr, 0, nullptr, 0}
	};
	const char *data = nullptr, *dump = nullptr, *frames = nullptr;
	long double width = 0, cutoff = 0;
	LammpsMoleculeSource source;
	unsigned int sources = 0;
	int c;
	while ((c = getopt_long(argc, argv, "i:m:t:h", options, nullptr)) != -1) {
		switch (c) {
		case 'i':
		case 't':
		case 'f': {
			auto &arg = c == 'i' ? data : (c == 't' ? dump : frames);
			if (arg || !*optarg) {
				std::cerr << "Specify each of --input, --trajectory and --frames at most once "
				             "with a nonempty value.\n";
				return 1;
			}
			arg = optarg;
			break;
		}
		case 'w':
		case 'r': {
			auto &value = c == 'w' ? width : cutoff;
			if (value || !lengthOption(optarg, value)) {
				std::cerr << "Specify --bin-width and --rmax once each with finite positive lengths.\n";
				return 1;
			}
			break;
		}
		case 'm':
			++sources;
			source.file = optarg;
			break;
		case 'd':
		case 'b':
			++sources;
			source.kind = c == 'd' ? LammpsMoleculeSource::DataIds : LammpsMoleculeSource::Bonds;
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
	if (!data || !dump || sources != 1 || (source.file && !*source.file) || optind != argc) {
		std::cerr << "PairDist requires --input FILE, --trajectory FILE and exactly one of "
		             "--molecules FILE, --use-molecule-ids or --molecules-from-bonds.\n";
		return 1;
	}
	if ((width == 0) != (cutoff == 0)) {
		std::cerr << "Use --bin-width and --rmax together.\n";
		return 1;
	}
	std::vector<Range> ranges;
	if (frames && !parseFrames(frames, ranges)) {
		std::cerr << "Invalid --frames. Use all or positive frame numbers and ascending "
		             "ranges with positive strides, e.g. 1,5-9,10-50:5.\n";
		return 1;
	}

	LammpsAtomIndex index;
	LammpsMoleculeMap membership;
	std::vector<thbAtom *> atoms;
	std::vector<thbMolecule *> molecules;
	std::vector<thbBond *> bonds;
	// TraceCore writes setup messages to cout. Keep the original stream for
	// numeric output and route setup messages to stderr during calculations.
	std::ostream output(std::cout.rdbuf());
	if (width > 0)
		std::cout.rdbuf(std::cerr.rdbuf());
	const bool ok = ReadLAMMPSConnections(data, source, &atoms, index, &molecules, &bonds, &membership)
	                && selectFrames(dump, atoms, index, membership, ranges, width, cutoff, output);
	std::cout.rdbuf(output.rdbuf());
	if (!output)
		std::cerr << "PairDist failed writing standard output.\n";
	DeleteVectorPointers(bonds);
	DeleteVectorPointers(molecules);
	DeleteVectorPointers(atoms);
	return ok ? 0 : 1;
}
