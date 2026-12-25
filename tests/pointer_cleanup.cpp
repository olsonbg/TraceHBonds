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
}
