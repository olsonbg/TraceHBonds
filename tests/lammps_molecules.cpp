// Read topology alone and check that the numeric mapping agrees with the objects.
#include <cassert>
#include <iostream>
#include <set>
#include "ReadLAMMPS.h"
#include "deleteVectorPointers.h"

int main(int argc, char **argv)
{
	assert(argc == 2 || argc == 3);
	LammpsMoleculeSource source;
	if (argc == 3 && std::string(argv[2]) == "--molecules-from-bonds")
		source.kind = LammpsMoleculeSource::Bonds;
	else if (argc == 3)
		source.file = argv[2];
	else
		source.kind = LammpsMoleculeSource::DataIds;
	std::vector<thbAtom *> atoms;
	std::vector<thbMolecule *> molecules;
	std::vector<thbBond *> bonds;
	LammpsAtomIndex index;
	LammpsMoleculeMap ids;
	bool ok = ReadLAMMPSConnections(argv[1], source, &atoms, index, &molecules, &bonds, &ids);
	if (ok) {
		assert(ids.size() == atoms.size());
		std::set<std::string> names;
		std::set<thbAtom *> seen;
		std::set<thbBond *> attached;
		for (auto *group : molecules) {
			assert(names.insert(group->Name).second);
			for (auto *atom : group->atoms) {
				assert(seen.insert(atom).second && atom->Molecule == group);
				assert(group->Name == "Molecule" + std::to_string(ids.at(atom->ID)));
			}
			for (auto *bond : group->bonds)
				assert(attached.insert(bond).second && bond->A->Molecule == group);
		}
		assert(seen.size() == atoms.size() && attached.size() == bonds.size());
		for (auto entry : ids)
			std::cout << "MAP " << entry.first << " " << entry.second << "\n";
	}
	DeleteVectorPointers(bonds);
	DeleteVectorPointers(molecules);
	DeleteVectorPointers(atoms);
	return ok ? 0 : 1;
}
