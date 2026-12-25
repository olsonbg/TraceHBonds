// Exercise every explicit instantiation in TraceCore, including a null slot.
#include <cassert>
#include "ListOfHBonds.h"
#include "ReadLAMMPS.h"
#include "deleteVectorPointers.h"

template<class T>
void checkCleanup()
{
	std::vector<T *> owned;
	DeleteVectorPointers(owned);
	assert(owned.empty());

	owned = {new T(), nullptr, new T()};
	DeleteVectorPointers(owned);
	assert(owned.empty());
	DeleteVectorPointers(owned);
	assert(owned.empty());
}

int main()
{
	checkCleanup<ListOfHBonds>();
	checkCleanup<thbAtom>();
	checkCleanup<thbMolecule>();
	checkCleanup<thbBond>();
	checkCleanup<HydrogenBond>();
	checkCleanup<MoleculeDefs>();
	checkCleanup<AtomTypes>();

	std::vector<thbBond *> bonds;
	std::vector<thbMolecule *> molecules;
	std::vector<thbAtom *> atoms{new thbAtom(), nullptr};
	DeleteTopology(bonds, molecules, atoms);
	assert(bonds.empty() && molecules.empty() && atoms.empty());

	bonds.push_back(new thbBond());
	molecules.push_back(new thbMolecule());
	atoms.push_back(new thbAtom());
	DeleteTopology(bonds, molecules, atoms);
	assert(bonds.empty() && molecules.empty() && atoms.empty());
	DeleteTopology(bonds, molecules, atoms);
}
