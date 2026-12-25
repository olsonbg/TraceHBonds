/** @file
 * @brief LAMMPS topology and frame validation.
 */
#include <climits>
#include "FreeVolumeProfile.h"
#include "freeVolume.h"
#include <algorithm>
#include <utility>
#include <vector>
#include <set>
#include <cerrno>
#include <cctype>
#include <fstream>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <sstream>
#include <limits>
#include <time.h>
#include "MessageDefines.h"
#include "deleteVectorPointers.h"
#include "OpenFile.h"
#include "WorkerThreads.h"
#include "ReadLAMMPS.h"
#include "cpu.h"
#include "flags.h"

bool MoleculeSourceChoice::addRanges(const char *file)
{
	++count;
	if (selected.file || !file || !*file)
		return false;
	selected.file = file;
	return true;
}

bool MoleculeSourceChoice::resolve(LammpsMoleculeSource &source) const
{
	if (count != 1 || (selected.kind == LammpsMoleculeSource::Ranges && !selected.file))
		return false;
	source = selected;
	return true;
}

// %u accepts negative and overflowing values. Validate whole ID tokens.
static bool readID(const char *&row, unsigned int &value)
{
	row += std::strspn(row, " \t\r");
	if (*row < '0' || *row > '9')
		return false;
	char *end;
	errno = 0;
	const auto number = std::strtoul(row, &end, 10);
	if (errno || number > std::numeric_limits<unsigned int>::max() ||
	    (*end && !std::strchr(" \t\r", *end)))
		return false;
	value = static_cast<unsigned int>(number);
	row = end;
	return true;
}

// Count before writing: interaction counts precede the rows that determine them.
// The output plan uses one bit per line plus the few changed header values.
bool PlanLAMMPSSubset(const char *path, const LammpsMoleculeMap &ids,
                      const std::set<unsigned int> &selected, const std::vector<int> &atomLines,
                      LammpsDataSubset &plan)
{
	std::ifstream file;
	boost::iostreams::filtering_istream input;
	if (!openfile(path, &input, &file))
		return false;

	struct Section {
		size_t header = 0, countLine = 0, declared = 0, rows = 0, kept = 0;
	};
	std::map<std::string, Section> sections;
	const std::map<std::string, unsigned int> references = {
		{"Atoms", 1}, {"Velocities", 1}, {"Bonds", 2}, {"Angles", 3},
		{"Dihedrals", 4}, {"Impropers", 4}
	};
	// These contain type information only. Unknown sections may refer to atoms.
	const std::set<std::string> types = {
		"Masses", "Pair Coeffs", "PairIJ Coeffs", "Bond Coeffs", "Angle Coeffs",
		"Dihedral Coeffs", "Improper Coeffs", "BondBond Coeffs", "BondAngle Coeffs",
		"MiddleBondTorsion Coeffs", "EndBondTorsion Coeffs", "AngleTorsion Coeffs",
		"AngleAngleTorsion Coeffs", "BondBond13 Coeffs", "AngleAngle Coeffs",
		"Atom Type Labels", "Bond Type Labels", "Angle Type Labels",
		"Dihedral Type Labels", "Improper Type Labels"
	};
	std::set<unsigned int> velocities;
	std::string row, name;
	size_t line = 0;
	auto error = [&](size_t where, const std::string &reason) {
		std::cerr << path << ":" << where << ": " << reason << "\n";
		return false;
	};
	plan.omit.assign(1, false);
	plan.counts.clear();
	while (std::getline(input, row)) {
		++line;
		plan.omit.push_back(false);
		if (line == 1)
			continue; // Title
		const auto comment = row.find('#');
		if (comment != std::string::npos)
			row.resize(comment);
		const auto start = row.find_first_not_of(" \t\r");
		if (start == std::string::npos)
			continue;
		row = row.substr(start, row.find_last_not_of(" \t\r") - start + 1);
		if (std::isalpha(static_cast<unsigned char>(row.front()))) {
			if (!references.count(row) && !types.count(row))
				return error(line, "Unsupported section for molecule selection: " + row);
			name = row;
			auto &section = sections[name];
			if (section.header)
				return error(line, "Duplicate section " + name);
			section.header = line;
			continue;
		}

		const char *field = row.c_str();
		unsigned int id;
		if (name.empty()) {
			// Leave box dimensions, type counts and extra capacities untouched.
			if (!readID(field, id))
				continue;
			field += std::strspn(field, " \t\r");
			std::string key(field);
			if (id && (key == "ellipsoids" || key == "lines" || key == "triangles" || key == "bodies"))
				return error(line, "Unsupported atom representation: " + key);
			if (key.empty())
				continue;
			key[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(key[0])));
			if (!references.count(key) || key == "Velocities")
				continue;
			auto &section = sections[key];
			if (section.countLine)
				return error(line, "Duplicate count for " + key);
			section.countLine = line;
			section.declared = id;
			continue;
		}
		if (types.count(name))
			continue;
		auto &section = sections[name];
		const auto width = references.at(name);
		if (width > 1) {
			unsigned int type;
			if (!readID(field, id) || !id || !readID(field, type) || !type)
				return error(line, "Invalid record ID or type in " + name);
		}
		bool keep = true;
		for (unsigned int i = 0; i < width; ++i) {
			if (!readID(field, id) || !id)
				return error(line, "Invalid atom ID in " + name);
			const auto atom = ids.find(id);
			if (atom == ids.end())
				return error(line, "Unknown atom ID " + std::to_string(id) + " in " + name);
			if (!selected.count(atom->second))
				keep = false;
		}
		if (width > 1 && field[std::strspn(field, " \t\r")])
			return error(line, "Extra fields in " + name);
		if (width == 1) {
			unsigned int columns = 1;
			while (*(field += std::strspn(field, " \t\r"))) {
				++columns;
				field += std::strcspn(field, " \t\r");
			}
			if ((name == "Velocities" && columns != 4) ||
			    (name == "Atoms" && columns != 7 && columns != 10))
				return error(line, "Invalid field count in " + name);
		}
		if (name == "Atoms" && (section.rows >= atomLines.size() ||
		    static_cast<size_t>(atomLines[section.rows]) != line))
			return error(line, "Atom row does not match topology");
		if (name == "Velocities" && !velocities.insert(id).second)
			return error(line, "Duplicate velocity for atom " + std::to_string(id));
		++section.rows;
		if (keep)
			++section.kept;
		else
			plan.omit[line] = true;
	}
	if (!completeInputStream(input))
		return error(line + 1, "Incomplete data file during molecule selection");
	for (const auto &entry : sections) {
		const auto &key = entry.first;
		const auto &section = entry.second;
		if (types.count(key))
			continue;
		if (key == "Velocities") {
			if (section.rows != ids.size())
				return error(section.header, "Expected one velocity per atom");
			continue;
		}
		if (!section.countLine || section.declared != section.rows ||
		    (key == "Atoms" && section.rows != ids.size()))
			return error(section.countLine ? section.countLine : section.header,
			             "Missing or inconsistent count for " + key);
		if (section.kept != section.declared)
			plan.counts[section.countLine] = section.kept;
		if (!section.kept && section.header)
			plan.omit[section.header] = true;
	}
	return true;
}

// Count the separator, comments and blank lines as well as the parsed rows.
template<class Parse>
static bool readSection(std::istream &in, int &line, Parse parse)
{
	std::string row;
	++line;
	if (!std::getline(in, row))
		return false;
	while (std::getline(in, row)) {
		++line;
		const auto first = row.find_first_not_of(" \t\r");
		if (first == std::string::npos)
			break;
		if (row[first] != '#' && !parse(row.c_str()))
			return false;
	}
	// The caller checks for decoder or stream failures at EOF.
	return true;
}

/// Return the first matching mass record or null when the type is missing.
struct AtomTypes *ReadLAMMPSAtomTypeWithID(std::vector<struct AtomTypes *> *atomtype,
                                 unsigned int ID) {

	for(auto it = std::begin(*atomtype) ; it < std::end(*atomtype); ++it)
		if ( (*it)->id == ID ) return((*it));

	return(NULL);
}

LammpsAtomIndex::LammpsAtomIndex(const std::vector<thbAtom *> &atoms)
{
	byID.reserve(atoms.size());
	for (auto *atom : atoms)
		byID.emplace(atom->ID, atom); // Preserve the first match of the old search.
}

thbAtom *LammpsAtomIndex::find(unsigned int id) const
{
	const auto it = byID.find(id);
	return it == byID.end() ? nullptr : it->second;
}

/// Attach each bond to the molecule of its first atom. Return false if that molecule is missing.
bool ReadLAMMPSBondsToMolecule(std::vector<thbBond *> *bonds, const DataLines &source) {

	DEBUG_MSG("Starting ReadLAMMPSBondsToMolecule()");
	for(auto it = std::begin(*bonds) ; it < std::end(*bonds); ++it) {
		if ( (*it)->A->Molecule == NULL )
		{
			std::cerr << source.filename << ":" << source.bonds[it - bonds->begin()]
			          << ": Error: No molecule defined for atom "
				      << (*it)->A->ID
				      << "!\n";
			return(false);
		}

		(*it)->A->Molecule->bonds.push_back(*it);
	}
	DEBUG_MSG("Ending ReadLAMMPSBondsToMolecule()");

    return(true);
}

// The ordered map visits each component's minimum atom ID first. Mark atoms
// when pushing so rings and crosslinks cannot queue the same atom twice.
static void numberComponents(const LammpsAtomIndex &index, LammpsMoleculeMap &ids)
{
	unsigned int component = 0;
	std::vector<const thbAtom *> pending;
	for (auto &root : ids) {
		if (root.second)
			continue;
		root.second = ++component;
		pending.push_back(index.find(root.first));
		while (!pending.empty()) {
			const auto *atom = pending.back();
			pending.pop_back();
			for (const auto *neighbor : atom->ConnectedAtom) {
				auto &id = ids.at(neighbor->ID);
				if (!id) {
					id = component;
					pending.push_back(neighbor);
				}
			}
		}
	}
}

// Preserve input order for range files. Topology sources use ascending atom order.
static bool assignMolecules(const std::vector<thbAtom *> &atoms, const LammpsAtomIndex &index,
                            const DataLines &source, LammpsMoleculeSource selection,
                            const std::vector<MoleculeDefs *> &ranges,
                            std::vector<thbMolecule *> &molecules, LammpsMoleculeMap &ids,
                            bool membershipRequested)
{
	const bool legacy = selection.kind == LammpsMoleculeSource::LegacyRanges;
	auto create = [&](unsigned int id) {
		auto *molecule = new thbMolecule;
		molecule->Name = "Molecule" + std::to_string(id);
		molecules.push_back(molecule);
		return molecule;
	};
	std::unordered_map<unsigned int, thbMolecule *> groups;
	auto attach = [&](thbAtom *atom, unsigned int id, thbMolecule *group) {
		if (!group) {
			auto &entry = groups[id];
			if (!entry)
				entry = create(id);
			group = entry;
		}
		group->atoms.push_back(atom);
		atom->Molecule = group;
	};
	if (selection.kind == LammpsMoleculeSource::Bonds) {
		for (auto *atom : atoms)
			ids.emplace(atom->ID, 0);
		if (source.bonds.empty())
			std::cerr << source.filename << ": Warning: no bonds found. Each atom is a separate molecule.\n";
		numberComponents(index, ids);
		for (const auto &entry : ids)
			attach(index.find(entry.first), entry.second, nullptr);
	} else if (selection.kind == LammpsMoleculeSource::DataIds) {
		std::set<unsigned int> used;
		for (auto *atom : atoms) {
			ids.emplace(atom->ID, atom->ResidueNum);
			used.insert(atom->ResidueNum);
		}
		// Reserve all supplied IDs first. Each unassigned atom gets its own
		// lowest free positive ID, independent of topology and dump row order.
		unsigned int next = 1;
		for (auto &entry : ids) {
			if (!entry.second) {
				while (used.count(next))
					++next;
				entry.second = next++;
			}
			attach(index.find(entry.first), entry.second, nullptr);
		}
	} else {
		for (auto *range : ranges) {
			// The combined executable keeps a separate molecule for each row.
			auto *group = legacy ? create(range->id) : nullptr;
			for (unsigned int i = range->atomFirst; i <= range->atomLast; ++i) {
				auto *atom = index.find(i);
				if (!atom) {
					std::cerr << selection.file << ":" << range->line
					          << ": Error, could not find atom with ID = " << i << " when assigning molecules!\n";
					return false;
				}
				if (legacy && membershipRequested)
					ids[i] = range->id;
				if (!legacy && !ids.emplace(i, range->id).second) {
					std::cerr << selection.file << ":" << range->line
					          << ": Duplicate molecule assignment for atom " << i << "\n";
					return false;
				}
				attach(atom, range->id, group);
				if (i == range->atomLast)
					break; // Avoid wrapping after UINT_MAX.
			}
		}
	}
	if (!legacy) {
		for (size_t i = 0; i < atoms.size(); ++i) {
			auto *atom = atoms[i];
			if (!atom->Molecule) {
				std::cerr << source.filename << ":" << source.atoms[i]
				          << (index.find(atom->ID) != atom ? ": Duplicate atom ID " : ": No molecule defined for atom ")
				          << atom->ID << "\n";
				return false;
			}
		}
	}
	return true;
}

/// Resolve atom types and bond endpoints. Return false and report the source line on a missing reference.
bool ReadLAMMPSProcessData(std::vector<struct thbAtom      *> *atom,
                       const LammpsAtomIndex &index,
                       std::vector<struct thbBond      *> *bonds,
                       std::vector<struct AtomTypes    *> *atomtype, const DataLines &source) {

	for(auto it = std::begin(*atom) ; it < std::end(*atom); ++it)
	{
		(*it)->Name = "Atom" + std::to_string((*it)->ID);
		(*it)->Residue = std::string("Residue");
		auto *type = ReadLAMMPSAtomTypeWithID(atomtype, (*it)->AtomTypeID);
		if (!type) {
			std::cerr << source.filename << ":" << source.atoms[it - atom->begin()]
			          << ": No Masses entry for atom type " << (*it)->AtomTypeID << "\n";
			return false;
		}
		(*it)->ForceField = type->comment;

	}

	for(auto it = std::begin(*bonds); it < std::end(*bonds); ++it) {
		struct thbAtom *A = index.find((*it)->A_ID);
		struct thbAtom *B = index.find((*it)->B_ID);

		(*it)->A = A;
		(*it)->B = B;

		if (!A || !B) {
			std::cerr << source.filename << ":" << source.bonds[it - bonds->begin()]
			          << ": Error, could not find atom with ID = "
			          << (!A ? (*it)->A_ID : (*it)->B_ID) << "\n";
			return false;
		}

		// If ForceField of either atom of this bond contains a '=', then
		// assume this bond is a second order.
		if ( (A->ForceField.find("=") != std::string::npos) ||
			 (B->ForceField.find("=") != std::string::npos) ) {
			(*it)->Order = 2;
		}

		A->Bonds.push_back(*it);
		B->Bonds.push_back(*it);

		A->ConnectedAtom.push_back(B);
		B->ConnectedAtom.push_back(A);

		A->ConnectedAtomName.push_back(B->Name);
		B->ConnectedAtomName.push_back(A->Name);

		A->ConnectedAtomResidue.push_back(B->Residue);
		B->ConnectedAtomResidue.push_back(A->Residue);

		A->ConnectedAtomResidueNum.push_back(B->ResidueNum);
		B->ConnectedAtomResidueNum.push_back(A->ResidueNum);

		A->ConnectedAtomBondOrder.push_back((*it)->Order);
		B->ConnectedAtomBondOrder.push_back((*it)->Order);
	}

	/*
	 * for(auto it = std::begin(*bonds) ; it < std::end(*bonds); ++it)
	 *     std::cout << ": "
	 *               << (*it)->A->Name
	 *               << " ("
	 *               << (*it)->A->ForceField
	 *               << ") -- "
	 *               << (*it)->B->Name
	 *               << " ("
	 *               << (*it)->B->ForceField
	 *               << ")"
	 *               << "\n";
	 */

    return(true);
}

bool ReadLAMMPSData(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                    std::vector<struct thbAtom      *> *atom,
                    std::vector<struct thbBond      *> *bonds,
                    LammpsAtomIndex &index, DataLines &source, bool useDataIds) {

	std::string header;
	int n; // To check number of assigned values in sscanf
	int lineno=0; // Line number of datafile, used for error messages.
	unsigned int val; // temporary value to be stored later.
	std::vector<struct AtomTypes *> atomtype;

	while (std::getline(*in, header))
	{
		++lineno;
		const char *line = header.c_str();
		if ( strstr(line, "atoms") != NULL ) {
			n = sscanf( line, "%u", &val );
			if (n != 1) {
				std::cerr << source.filename << ": Error on line " << lineno << ". Expected integer for # of atoms.\n";
				DeleteVectorPointers(atomtype);
				return(false);
			}
			std::cout << "Atoms: " << line << "\n";
			atom->reserve(val);
		} else if ( strstr(line, "bonds") != NULL ) {
			n = sscanf( line, "%u", &val );
			if (n != 1) {
				std::cerr << source.filename << ": Error on line " << lineno << ". Expected integer for # of bonds\n";
				DeleteVectorPointers(atomtype);
				return(false);
			}
			std::cout << "Bonds: " << line << "\n";
			bonds->reserve(val);

		} else if ( strstr(line, "atom types") != NULL ) {
			n = sscanf( line, "%u", &val );
			if (n != 1) {
				std::cerr << source.filename << ": Error on line " << lineno << ". Expected integer for # of atom types\n";
				DeleteVectorPointers(atomtype);
				return(false);
			}
			std::cout << "Atom types: " << line << "\n";
			atomtype.reserve(val);
			DEBUG_MSG("Capacity/size of atomtypes: " << atomtype.capacity() << "/" << atomtype.size());
		} else if ( strstr(line, "Masses") != NULL ) {
			DEBUG_MSG("Masses section.");
			if (!readSection(*in, lineno, [&](const char *row) {
				unsigned int id;
				double mass;
				if (sscanf(row, "%u %lf", &id, &mass) != 2)
					return false;
				auto *type = new AtomTypes{id, mass, {}};
				if (const char *comment = strchr(row, '#')) {
					++comment;
					comment += strspn(comment, " \t");
					strncpy(type->comment, comment, sizeof(type->comment) - 1);
				}
				atomtype.push_back(type);
				return true;
			})) {
				std::cerr << source.filename << ": Error on line " << lineno << ". Expected 2 values in Masses\n";
				DeleteVectorPointers(atomtype);
				return(false);
			}
			DEBUG_MSG("Capacity/size of atomtypes: " << atomtype.capacity() << "/" << atomtype.size());
		} else if ( strstr(line, "Atoms") != NULL ) {
			DEBUG_MSG("Atoms section.");
			if ( strstr(line,"# full") == NULL ) {
				std::cerr << source.filename << ":" << lineno << ": Error: Data file needs to be in full atom style.\n";
				DeleteVectorPointers(atomtype);
				return(false);
			}
			if (!readSection(*in, lineno, [&](const char *row) {
				unsigned int id, residue, type;
				if (useDataIds) {
					if (!readID(row, id) || !id || !readID(row, residue) || !readID(row, type))
						return false;
				} else if (sscanf(row, "%u %u %u", &id, &residue, &type) != 3)
					return false;
				auto *entry = new thbAtom;
				entry->ID = id;
				entry->Molecule = nullptr;
				entry->ResidueNum = residue;
				entry->AtomTypeID = type;
				atom->push_back(entry);
				source.atoms.push_back(lineno);
				return true;
			})) {
				std::cerr << source.filename << ": Error on line " << lineno
				          << (useDataIds ? ". Expected positive atom ID, nonnegative molecule ID and atom type in Atoms\n"
				                         : ". Expected 3 values in Atoms\n");
				DeleteVectorPointers(atomtype);
				return(false);
			}
		} else if ( strstr(line, "Bonds") != NULL ) {
			DEBUG_MSG("Bonds section.");
			if (!readSection(*in, lineno, [&](const char *row) {
				unsigned int a, b;
				if (sscanf(row, "%*u %*u %u %u", &a, &b) != 2)
					return false;
				auto *bond = new thbBond;
				bond->A_ID = a;
				bond->B_ID = b;
				bond->Order = 1; // LAMMPS does not store bond order.
				bonds->push_back(bond);
				source.bonds.push_back(lineno);
				return true;
			})) {
				std::cerr << source.filename << ": Error on line " << lineno << ". Expected 2 atom IDs in Bonds\n";
				DeleteVectorPointers(atomtype);
				return(false);
			}
		}

	}

	const bool complete = completeInputStream(*in);
	if (!complete || atom->empty()) {
		std::cerr << source.filename << ":" << lineno + 1 << ": "
		          << (!complete ? "LAMMPS data stream failure" : "No LAMMPS atoms found") << "\n";
		DeleteVectorPointers(atomtype);
		return false;
	}

	index = LammpsAtomIndex(*atom);
	if ( !ReadLAMMPSProcessData( atom, index, bonds, &atomtype, source)) {
		DeleteVectorPointers(atomtype);
		return(false);
	}

	DeleteVectorPointers(atomtype);

    return(true);
}

bool ReadLAMMPSMolDefs(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                 std::vector<struct MoleculeDefs *> *moldefs, const char *filename, bool strict) {

	std::string row;
	int n; // To check number of assigned values in sscanf
	int lineno=0; // Line number of datafile, used for error messages.
	unsigned int molID, atomA, atomB;
	struct MoleculeDefs *NewMolDef;

	while (std::getline(*in, row))
	{
		++lineno;
		const char *line = row.c_str();
		if (line[0] != '#') {
			if (strict) {
				// Preserve optional positive signs and trailing comments accepted
				// by the original range reader, without accepting unsigned wrap.
				const auto comment = row.find('#');
				if (comment != std::string::npos) {
					row.resize(comment);
					line = row.c_str();
				}
				n = 0;
				for (auto *value : {&molID, &atomA, &atomB}) {
					line += std::strspn(line, " \t\r");
					if (*line == '+' && line[1] >= '0' && line[1] <= '9')
						++line;
					if (!readID(line, *value))
						break;
					++n;
				}
			} else {
				n = sscanf(line, "%u %u %u", &molID, &atomA, &atomB);
			}

			if ( n != 3 )
			{
				std::cerr << filename << ": Error on line " << lineno << ". Expected 3 arguments, read "
				          << n << ".\n";
				return(false);
			}
			if (strict && atomA > atomB) {
				std::cerr << filename << ":" << lineno << ": Reversed molecule range\n";
				return false;
			}
			NewMolDef = new struct MoleculeDefs;
			NewMolDef->line = lineno;
			NewMolDef->id = molID;
			NewMolDef->atomFirst = atomA;
			NewMolDef->atomLast = atomB;

			moldefs->push_back(NewMolDef);

		}
	}

	const bool complete = completeInputStream(*in);
	if (!complete || moldefs->empty()) {
		std::cerr << filename << ":" << lineno + 1 << ": "
		          << (!complete ? "Molecule input stream failure" : "No molecule definitions found") << "\n";
		return false;
	}
	return true;
}

#ifdef THB_PROFILE_FREEVOLUME
// The reader owns these counters and resets them before each frame.
static thread_local fvprofile::Clock::duration lookupTime, storeTime;
#endif

namespace {
enum class FramePolicy { PeriodicOrthorhombic, ExistingAnalysis };
enum class FrameResult { Frame, End, Error };

// The frame stays private until all topology slots have been filled once.
FrameResult ReadLAMMPSFrame(boost::iostreams::filtering_istream &in, const LammpsAtomIndex &index,
                            LammpsFrame &data, FramePolicy policy, const char *path, size_t &fileLine)
{
	auto &coordinates = data.coordinates;
	auto &box = data.box;
	const auto frame = data.number;
	std::string line;
	unsigned int lineno = 0;
	auto error = [&](const std::string &reason) {
		// Emit the whole line together while workers may print sampling warnings.
		std::ostringstream message;
		message << "Error reading " << path << ", frame " << frame
		        << ", frame line " << lineno << ": " << reason
		        << " (file line " << fileLine << ")\n";
		std::cerr << message.str();
		return FrameResult::Error;
	};
	auto next = [&]() {
		++lineno;
		++fileLine;
		if (!std::getline(in, line))
			return false;
		line.erase(line.find_last_not_of(" \t\r") + 1);
		return true;
	};
	do {
		if (!next()) {
			if (!completeInputStream(in))
				return error("input stream failure or incomplete compressed data");
			if (frame == 1)
				return error("empty LAMMPS trajectory");
			return FrameResult::End;
		}
	} while (line.empty());

	auto integer = [&](long long &value) {
		std::istringstream input(line);
		char extra;
		return (input >> value) && !(input >> extra);
	};
	long long count;
	if (line != "ITEM: TIMESTEP" || !next() || !integer(data.timestep))
		return error("expected ITEM: TIMESTEP and an integer");
	if (!next() || line != "ITEM: NUMBER OF ATOMS" || !next() || !integer(count))
		return error("expected ITEM: NUMBER OF ATOMS and an integer");
	if (count <= 0 || static_cast<unsigned long long>(count) != coordinates.size())
		return error("LAMMPS frame atom count does not match topology");

	auto header = [&](const std::string &prefix) {
		return line == prefix || line.compare(0, prefix.size() + 1, prefix + " ") == 0;
	};
	if (!next() || !header("ITEM: BOX BOUNDS"))
		return error("expected ITEM: BOX BOUNDS");
	// Existing tools historically accept unspecified boundaries and extra fields.
	const bool strict = policy == FramePolicy::PeriodicOrthorhombic;
	if (strict) {
		std::istringstream bounds(line.substr(std::strlen("ITEM: BOX BOUNDS")));
		std::string x, y, z, extra;
		if (!(bounds >> x >> y >> z) || x != "pp" || y != "pp" || z != "pp" || bounds >> extra)
			return error("expected fully periodic orthorhombic LAMMPS box");
	}
	double lo[3], hi[3];
	for (int axis = 0; axis < 3; ++axis) {
		int split = 0, end = 0;
		if (!next() || sscanf(line.c_str(), "%lf%n %lf%n", &lo[axis], &split, &hi[axis], &end) != 2 ||
		    (strict && (line[end] || (line[split] != ' ' && line[split] != '\t'))) ||
		    !std::isfinite(hi[axis] - lo[axis]) || hi[axis] <= lo[axis])
			return error("invalid LAMMPS box bounds");
	}
	data.origin = Point(lo[0], lo[1], lo[2]);
	const Point &offset = data.origin;
	box = Point(hi[0], hi[1], hi[2]) - offset;
	if (!next())
		return error("missing ITEM: ATOMS");
	const bool scaled = header("ITEM: ATOMS id mol xs ys zs");
	if (!scaled && !header("ITEM: ATOMS id mol x y z"))
		return error("expected ITEM: ATOMS id mol x y z or id mol xs ys zs");

	std::vector<unsigned char> seen(coordinates.size());
	for (size_t i = 0; i < coordinates.size(); ++i) {
		if (!next())
			return error("Incomplete LAMMPS coordinate row for atom " + std::to_string(i + 1));
		const char *row = line.c_str();
		unsigned int id;
		double x, y, z;
		int end = 0;
		if (strict) {
			if (!readID(row, id) || !id)
				return error("invalid LAMMPS atom ID");
			// Numeric conversions alone accept adjacent fields such as -8-10.
			int molEnd, xEnd, yEnd;
			if (sscanf(row, " %*u%n %lf%n %lf%n %lf%n",
			           &molEnd, &x, &xEnd, &y, &yEnd, &z, &end) != 3)
				return error("invalid LAMMPS coordinate row");
			for (int pos : {molEnd, xEnd, yEnd})
				if (row[pos] != ' ' && row[pos] != '\t')
					return error("invalid LAMMPS coordinate row");
		} else {
			unsigned long long rawID;
			if (sscanf(row, "%llu %*u %lf %lf %lf%n", &rawID, &x, &y, &z, &end) != 4 ||
			    rawID > std::numeric_limits<unsigned int>::max())
				return error("invalid LAMMPS coordinate row");
			id = rawID;
		}
		if (row[end] && row[end] != ' ' && row[end] != '\t')
			return error("invalid LAMMPS coordinate row");
		Point position = scaled ? Point(x*box.x(), y*box.y(), z*box.z())
		                        : Point(x, y, z) - offset;
		if (!std::isfinite(position.x()) || !std::isfinite(position.y()) ||
		    !std::isfinite(position.z()))
			return error("nonfinite LAMMPS coordinate");

#ifdef THB_PROFILE_FREEVOLUME
		const auto start = fvprofile::Clock::now();
#endif
		auto *target = index.find(id);
		if (!target)
			return error("Unknown LAMMPS atom ID " + std::to_string(id) + " in trajectory");
#ifdef THB_PROFILE_FREEVOLUME
		const auto found = fvprofile::Clock::now();
		lookupTime += found - start;
#endif
		const auto slot = target->snapshotIndex;
		if (seen[slot])
			return error("Duplicate LAMMPS atom ID " + std::to_string(id) + " in trajectory");
		seen[slot] = 1;
		coordinates[slot] = position;
#ifdef THB_PROFILE_FREEVOLUME
		storeTime += fvprofile::Clock::now() - found;
#endif
	}
	return FrameResult::Frame;
}

// Keep one parser and decoder lifetime for synchronous visits and queued jobs.
template<class Visit>
bool streamFrames(const char *path, const std::vector<thbAtom *> &atoms,
                  const LammpsAtomIndex &index, FramePolicy policy,
                  bool dedicatedVolume, Visit visit)
{
	std::ifstream file;
	boost::iostreams::filtering_istream in;
	if (!openfile(path, &in, &file))
		return false;
	VERBOSE_MSG("Reading atom coordinates from " << path);
	for (size_t i = 0; i < atoms.size(); ++i)
		atoms[i]->snapshotIndex = i;
	if (policy == FramePolicy::PeriodicOrthorhombic) {
		for (size_t i = 0; i < atoms.size(); ++i)
			if (atoms[i]->snapshotIndex != i || index.find(atoms[i]->ID) != atoms[i]) {
				std::cerr << "Error reading " << path << ": mismatched LAMMPS atom index\n";
				return false;
			}
	}

	size_t fileLine = 0;
	for (size_t number = 1; ; ++number) {
		LammpsFrame frame;
		frame.number = number;
#ifdef THB_PROFILE_FREEVOLUME
		const auto allocation = fvprofile::Clock::now();
#endif
		frame.coordinates.resize(atoms.size());
#ifdef THB_PROFILE_FREEVOLUME
		lookupTime = storeTime = fvprofile::Clock::duration::zero();
		const auto start = fvprofile::Clock::now();
#else
		(void)dedicatedVolume;
#endif
		const auto result = ReadLAMMPSFrame(in, index, frame, policy, path, fileLine);
		if (result != FrameResult::Frame)
			return result == FrameResult::End;
#ifdef THB_PROFILE_FREEVOLUME
		const auto loaded = fvprofile::Clock::now();
		if (dedicatedVolume)
			std::fprintf(stderr, "\nFV_READ frame=%zu input_s=%.9f lookup_s=%.9f history_s=0 snapshot_s=%.9f\n",
			             number, fvprofile::Seconds(loaded - start - lookupTime - storeTime).count(),
			             fvprofile::Seconds(lookupTime).count(),
			             fvprofile::Seconds(start - allocation + storeTime).count());
#endif
		if (!visit(std::move(frame)))
			return false;
	}
}
}

bool ReadLAMMPSFrames(const char *path, const std::vector<thbAtom *> &atoms,
                      const LammpsAtomIndex &index,
                      const std::function<bool(LammpsFrame &&)> &visit)
{
	if (!visit || atoms.empty() || index.size() != atoms.size() ||
	    std::find(atoms.begin(), atoms.end(), nullptr) != atoms.end()) {
		std::cerr << "Error reading " << path << ": missing visitor or invalid LAMMPS topology\n";
		return false;
	}
	return streamFrames(path, atoms, index, FramePolicy::PeriodicOrthorhombic, false, visit);
}

bool ReadLAMMPSConnections(const char *fileData, LammpsMoleculeSource selection,
                           std::vector<thbAtom *> *atoms, LammpsAtomIndex &index,
                           std::vector<thbMolecule *> *molecules, std::vector<thbBond *> *bonds,
                           LammpsMoleculeMap *membership, std::vector<int> *atomLines)
{
	const bool fromData = selection.kind == LammpsMoleculeSource::DataIds;
	const bool needsFile = !fromData && selection.kind != LammpsMoleculeSource::Bonds;
	if (needsFile != (selection.file != nullptr))
		return false;

	std::vector<MoleculeDefs *> ranges;
	if (needsFile) {
		std::ifstream file;
		boost::iostreams::filtering_istream input;
		if (!openfile(selection.file, &input, &file))
			return false;
		VERBOSE_MSG("Reading molecule configuration from " << selection.file);
		if (!ReadLAMMPSMolDefs(&input, &ranges, selection.file,
		                       selection.kind == LammpsMoleculeSource::Ranges)) {
			DeleteVectorPointers(ranges);
			return false;
		}
		VERBOSE_MSG("Read " << ranges.size() << " molecule configuations");
	}

	DataLines source{fileData, {}, {}};
	std::ifstream file;
	boost::iostreams::filtering_istream input;
	LammpsMoleculeMap ids;
	if (!openfile(fileData, &input, &file)) {
		DeleteVectorPointers(ranges);
		return false;
	}
	VERBOSE_MSG("Reading LAMMPS data file from " << fileData);
	const bool ok = ReadLAMMPSData(&input, atoms, bonds, index, source, fromData) &&
	                assignMolecules(*atoms, index, source, selection, ranges, *molecules, ids, membership != nullptr) &&
	                ReadLAMMPSBondsToMolecule(bonds, source);
	DeleteVectorPointers(ranges);
	if (ok && membership)
		membership->swap(ids);
	if (ok && atomLines)
		atomLines->swap(source.atoms);
	return ok;
}

bool ReadLAMMPSPositions(const char *fileTrj,
                         std::vector<struct thbAtom *> *atom,
                         const LammpsAtomIndex &index,
                         struct PBC *Cell,
                         std::vector<struct thbAtom *> *hydrogens,
                         std::vector<struct thbAtom *> *acceptors,
                         double rCutoff, double angleCutoff, bool SaveMemory,
                         unsigned int flags, FreeVolumeOptions volume,
                         const FrameSelection &selection) {

	const bool dedicatedVolume = (flags & Flags::FREEVOLUME) && volume.maxSamples;
	const bool retain = !SaveMemory && !dedicatedVolume;
	time_t timer = time(NULL);
	size_t total = 0;
	const bool ok = streamFrames(fileTrj, *atom, index, FramePolicy::ExistingAnalysis,
	                             dedicatedVolume, [&](LammpsFrame &&frame) {
		total = frame.number;
		if (!selection.contains(total))
			return true;
		if (dedicatedVolume && total > UINT_MAX) {
			std::cerr << fileTrj << ": FreeVolume frame " << total << " exceeds output limit.\n";
			return false;
		}
		if (!dedicatedVolume && !selection.all())
			Cell->sourceFrames.push_back(total);
		struct worker_data_s wd;
		wd.coordinates = new std::vector<Point>(std::move(frame.coordinates));
		wd.saveMemory = SaveMemory;
		wd.jobtype = (flags & Flags::FREEVOLUME) ? THREAD_JOB_FREEVOLUME : THREAD_JOB_HBS;

		if (retain)
			for (auto *a : *atom)
				a->p.push_back((*wd.coordinates)[a->snapshotIndex]);
		Cell->p.push_back(frame.box);
		Cell->angles.emplace_back(90.0, 90.0, 90.0);
		++Cell->frames;

		// Do not update message more often then once per second.
		if ( difftime(time(NULL), timer) > 1.0 )
		{
			if (dedicatedVolume) {
				if (THB_VERBOSE)
					freevolume::console(std::cout, "Frames Read: " + std::to_string(Cell->frames) + "\n");
			} else
				VERBOSE_RMSG("Frames Read: " << Cell->frames);
			timer = time(NULL);
		}

		if (wd.jobtype == THREAD_JOB_FREEVOLUME) {
			wd.atom = atom;
			wd.hb = nullptr;
		} else {
			wd.hb = new HBVec;
			wd.hb->reserve(acceptors->size()*2);
		}

		wd.flags = flags;
		wd.jobnum = Cell->frames;
		wd.num_threads = NumberOfCPUs();
		wd.cell = Cell->p.back();
		wd.hydrogens = hydrogens;
		wd.acceptors = acceptors;
		wd.TrjIdx = dedicatedVolume ? total - 1 : Cell->frames - 1;
		wd.rCutoff = rCutoff;
		wd.angleCutoff = angleCutoff;
		wd.volume = volume;

		inQueue.push(wd);
		return true;
	});
	if (!ok || !selection.complete(fileTrj, total))
		return false;

	if (dedicatedVolume) {
		if (THB_VERBOSE)
			freevolume::console(std::cout, "Frames Read: " + std::to_string(Cell->frames) + "\n");
	} else
		VERBOSE_MSG("Frames Read: " << Cell->frames);
	return(true);
}

