/** @file
 * @brief Calculate total and molecular pair distributions for selected LAMMPS frames.
 */
#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include "PairJob.h"
#include "WorkerThreads.h"
#include "cpu.h"
#include "queue.h"
#include <memory>
#include <set>
#include <utility>
#include <cstring>
#include <getopt.h>
#include <limits>
#include <new>
#include "ReadLAMMPS.h"
#include "deleteVectorPointers.h"
#include "help.h"

extern Queue<worker_data_s> inQueue;
extern Queue<worker_data_s> outQueue;

namespace {
void help()
{
	auto &out = std::cout;
	out << "PairDist Version " << TraceHBonds_VERSION << "\n\n";
	HelpIndented("Usage: PairDist -i DATA -t DUMP (-m RANGES | --use-molecule-ids | "
	             "--molecules-from-bonds) [--frames LIST] [--bin-width H --rmax C "
	             "[--include-types IDS | --exclude-types IDS] [--per-frame] [--type-partials]] "
	             "[--verbose]", 0, 76, out);
	out << "\n";
	HelpIndented("Specify both lengths to average total, intramolecular and "
	             "intermolecular R(r), g(r) and G(r) over selected frames on stdout. "
	             "Omit both to validate input and count selected frames.", 0, 76, out);
	HelpOption("--input FILE", "-i FILE", "LAMMPS data file with Atoms # full.", out);
	HelpOption("--trajectory FILE", "-t FILE", "Orthorhombic dump with BOX BOUNDS pp pp pp. "
	           "Start atom columns with id mol x y z or id mol xs ys zs. "
	           "Every frame must contain every topology atom exactly once.", out);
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
	HelpOption("--include-types IDS", nullptr, "Keep only these data-file atom types. Use positive "
	           "comma-separated IDs present in Atoms, e.g. 1,3,4. Requires both lengths.", out);
	HelpOption("--exclude-types IDS", nullptr, "Omit these types using the same list syntax. Choose "
	           "at most one filter. Retain at least one atom. Both filters preserve molecule "
	           "membership and use the retained population for normalization.", out);
	HelpOption("--per-frame", nullptr, "Write separate tables instead of the equal-weight mean. "
	           "Requires --bin-width and --rmax.", out);
	HelpOption("--type-partials", nullptr, "Append additive tables for each unordered pair of "
	           "retained types. Use the retained density and split the G background "
	           "by type fractions. Requires both lengths. At most 1000000 bins across tables.", out);
	HelpOption("--verbose", nullptr, "Report each selected frame number and LAMMPS timestep.", out);
	HelpOption("--version", nullptr, "Show the version and exit. Use alone.", out);
	HelpOption("--help", "-h", "Show this help.", out);
	out << "\nUnit-weight distributions\n";
	HelpIndented("For each shell [a,b), r is its midpoint, w=b-a, V is frame volume, "
	             "N is retained atom count and rho=N/V. Count both directions of each distinct "
	             "minimum-image pair in H. R=H/(N*w), g=H/(N*rho*S) for shell volume "
	             "S=4*pi*(b^3-a^3)/3, and G=4*pi*r*rho*(g-1). Only the inter component "
	             "subtracts the background. Average normalized frames equally. "
	             "PIB and BigTest checks against Debyer account for its midpoint "
	             "shell approximation. See docs/PairDist.md for details.", 0, 76, out);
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

struct TypeFilter {
	const char *list = nullptr;
	bool include = false;
	std::set<unsigned int> ids;

	bool parse(const char *text, bool keep)
	{
		if (list)
			return false;
		list = text;
		include = keep;
		for (;;) {
			size_t id;
			if (!positive(text, id) || id > std::numeric_limits<unsigned int>::max())
				return false;
			ids.insert(static_cast<unsigned int>(id));
			if (!*text)
				return true;
			if (*text++ != ',')
				return false;
		}
	}
};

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

using Columns = std::array<long double, 9>;

Columns values(const PairBin &bin)
{
	return {bin.total.radial, bin.total.pair, bin.total.reduced,
	        bin.intra.radial, bin.intra.pair, bin.intra.reduced,
	        bin.inter.radial, bin.inter.pair, bin.inter.reduced};
}

void writeTables(std::ostream &out, const std::vector<PairBin> &bins,
                 const std::vector<Columns> &sums, size_t frames, const PairTypes &types, bool filtered)
{
	const auto &labels = types.labels();
	const size_t shells = bins.size() / types.tables();
	size_t offset = 0;
	auto write = [&] {
		out << "# r R(r) g(r) G(r) R_intra g_intra G_intra R_inter g_inter G_inter\n"
		    << std::setprecision(std::numeric_limits<double>::max_digits10);
		for (size_t k = offset; k < offset + shells; ++k) {
			out << bins[k].center;
			for (auto value : sums.empty() ? values(bins[k]) : sums[k])
				out << ' ' << static_cast<double>(value / frames);
			out << '\n';
		}
		offset += shells;
	};
	if (!labels.empty())
		out << (filtered ? "# Retained atoms\n" : "# All atoms\n");
	write();
	for (size_t high = 0; high < labels.size(); ++high)
		for (size_t low = 0; low <= high; ++low) {
			out << "# Types " << labels[low] << ' ' << labels[high] << '\n';
			write();
		}
}

// Keep filenames with embedded line breaks inside the comment header.
std::string pathLabel(const char *path)
{
	std::string label(path);
	std::replace_if(label.begin(), label.end(), [](char c) { return c == '\n' || c == '\r'; }, '?');
	return label;
}

bool selectFrames(const char *path, const std::vector<thbAtom *> &atoms,
                  const LammpsAtomIndex &index, const LammpsMoleculeMap &membership,
                  const std::vector<Range> &ranges, const TypeFilter &filter,
                  long double width, double cutoff, bool perFrame, bool partials, std::ostream &out)
{
	size_t total = 0, selected = 0;
	// Resolve sparse atom IDs once, in the same order as frame coordinates.
	std::vector<unsigned int> moleculeIds, atomTypes;
	std::vector<size_t> retained;
	if (width > 0) {
		moleculeIds.reserve(atoms.size());
		auto missing = filter.ids;
		for (size_t i = 0; i < atoms.size(); ++i) {
			const auto *atom = atoms[i];
			if (filter.list) {
				missing.erase(atom->AtomTypeID);
				if ((filter.ids.count(atom->AtomTypeID) != 0) != filter.include)
					continue;
				retained.push_back(i);
			}
			moleculeIds.push_back(membership.at(atom->ID));
			if (partials)
				atomTypes.push_back(atom->AtomTypeID);
		}
		if (filter.list) {
			if (!missing.empty()) {
				std::cerr << "Atom type " << *missing.begin() << " is absent from the data file's Atoms section.\n";
				return false;
			}
			if (retained.empty()) {
				std::cerr << "PairDist type filter retains no atoms.\n";
				return false;
			}
			out << (filter.include ? "# --include-types " : "# --exclude-types ") << filter.list
			    << " (retained " << retained.size() << " of " << atoms.size() << " atoms)\n";
		}
	}
	const PairTypes types(atomTypes);
	// One stable slot per worker plus the frame currently being read.
	// Only this thread touches ready, sums, output and the ring indices.
	std::vector<PairJob> slots(width > 0 ? NumberOfCPUs() : 0);
	std::vector<Columns> sums;
	std::unique_ptr<WorkerPool> workers;
	if (width > 0)
		workers.reset(new WorkerPool(0));
	size_t front = 0, pending = 0;
	bool success = true;
	auto consume = [&](const PairJob &job) {
		const auto &frame = job.frame;
		const auto &bins = job.bins;
		if (job.error) {
			std::cerr << path << ", frame " << frame.number << ": " << job.error << "\n";
			return false;
		}
		if (perFrame || THB_VERBOSE)
			out << "# Frame " << frame.number << " timestep " << frame.timestep << "\n";
		if (perFrame) {
			writeTables(out, bins, sums, 1, types, filter.list != nullptr);
		} else {
			// Fixed edges across frames. Accumulate normalized curves, never raw counts.
			if (sums.empty()) {
				try {
					sums.resize(bins.size());
				} catch (const std::bad_alloc &) {
					std::cerr << "Cannot allocate PairDist averages. Increase --bin-width.\n";
					return false;
				}
			}
			for (size_t k = 0; k < bins.size(); ++k) {
				const auto row = values(bins[k]);
				for (size_t c = 0; c < row.size(); ++c)
					sums[k][c] += row[c];
			}
		}
		return static_cast<bool>(out);
	};
	// Pop in completion order, but retire exactly the oldest selected frame.
	auto collect = [&] {
		PairJob &oldest = slots[front];
		while (!oldest.ready)
			outQueue.pop().pairJob->ready = true;
		if (success)
			success = consume(oldest);
		oldest.ready = false;
		front = (front + 1) % slots.size();
		--pending;
	};
	const bool ok = ReadLAMMPSFrames(path, atoms, index, [&](LammpsFrame &&frame) {
		total = frame.number;
		if (!ranges.empty() && !std::any_of(ranges.begin(), ranges.end(),
		        [&](const Range &range) { return range.contains(frame.number); }))
			return true;
		++selected;
		if (!width) {
			if (THB_VERBOSE)
				out << "Frame " << frame.number << " timestep " << frame.timestep << "\n";
			return true;
		}
		if (pending == slots.size())
			collect();
		if (!success)
			return false;
		// The reader validated every row. Increasing source slots allow in-place compaction.
		if (filter.list) {
			for (size_t i = 0; i < retained.size(); ++i)
				frame.coordinates[i] = frame.coordinates[retained[i]];
			frame.coordinates.resize(retained.size());
		}
		PairJob &job = slots[(front + pending) % slots.size()];
		job.frame = std::move(frame);
		job.ids = &moleculeIds;
		job.types = &types;
		job.width = width;
		job.cutoff = cutoff;
		worker_data_s work{};
		work.jobtype = THREAD_JOB_PAIRDIST;
		work.pairJob = &job;
		inQueue.push(work);
		++pending;
		return true;
	});
	// Even on input, calculation or output failure, reclaim every queued slot.
	while (pending)
		collect();
	if (!ok || !success)
		return false;
	for (const auto &range : ranges) {
		if (range.last > total) {
			std::cerr << path << ": --frames requested frame " << range.last
			          << " but the trajectory contains " << total << " frames.\n";
			return false;
		}
	}
	if (width > 0 && !perFrame) {
		out << "# Mean of " << selected << (selected == 1 ? " frame\n" : " equally weighted frames\n");
		writeTables(out, slots.front().bins, sums, selected, types, filter.list != nullptr);
	}
	if (width > 0)
		out << "# ";
	out << "Selected " << selected << " of " << total << " frames.\n";
	return static_cast<bool>(out.flush());
}
}

/// Parse PairDist options and run selection or concurrent frame analysis.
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
		{"include-types", required_argument, nullptr, 'I'},
		{"exclude-types", required_argument, nullptr, 'E'},
		{"type-partials", no_argument, nullptr, 'a'},
		{"per-frame", no_argument, nullptr, 'p'},
		{"verbose", no_argument, nullptr, 'v'},
		{"help", no_argument, nullptr, 'h'},
		{nullptr, 0, nullptr, 0}
	};
	const char *data = nullptr, *dump = nullptr, *frames = nullptr;
	TypeFilter filter;
	bool perFrame = false, partials = false;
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
		case 'I':
		case 'E':
			if (!filter.parse(optarg, c == 'I')) {
				std::cerr << "Specify --include-types or --exclude-types once with comma-separated "
				             "positive atom type IDs.\n";
				return 1;
			}
			break;
		case 'a':
			partials = true;
			break;
		case 'p':
			perFrame = true;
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
	if ((width == 0) != (cutoff == 0) || ((perFrame || partials || filter.list) && !width)) {
		std::cerr << "Use --bin-width and --rmax together. Both are required for --per-frame, --type-partials or type filters.\n";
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
	if (width > 0) {
		std::cout.rdbuf(std::cerr.rdbuf());
		output << "# Input " << pathLabel(data) << "\n# Trajectory " << pathLabel(dump)
		       << "\n# Molecules ";
		if (source.file)
			output << "--molecules " << pathLabel(source.file);
		else
			output << (source.kind == LammpsMoleculeSource::DataIds ? "--use-molecule-ids" : "--molecules-from-bonds");
		output << "\n# Frames " << (frames ? frames : "all") << " (one-based, unique, file order)"
		       << std::setprecision(std::numeric_limits<long double>::max_digits10)
		       << "\n# --bin-width " << width << " --rmax " << cutoff
		       << "\n# Minimum image, unit weights, no self pairs, half-open shells, radius at midpoint"
		       << "\n# Per-frame density N/V, exact shell volume, G background in inter only\n";
	}
	const bool ok = ReadLAMMPSConnections(data, source, &atoms, index, &molecules, &bonds, &membership)
	                && selectFrames(dump, atoms, index, membership, ranges, filter, width, cutoff,
	                                perFrame, partials, output);
	std::cout.rdbuf(output.rdbuf());
	if (!output)
		std::cerr << "PairDist failed writing standard output.\n";
	DeleteVectorPointers(bonds);
	DeleteVectorPointers(molecules);
	DeleteVectorPointers(atoms);
	return ok ? 0 : 1;
}
