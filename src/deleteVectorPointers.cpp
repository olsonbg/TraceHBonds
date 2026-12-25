/// @file
/// @brief Cleanup for the owning pointer vectors used by TraceCore.
#include "deleteVectorPointers.h"
#include "ListOfHBonds.h"
#include "ReadLAMMPS.h"

template<class T>
void DeleteVectorPointers(std::vector<T *> &v)
{
	for (T *element : v)
		delete element;
	v.clear();
}

void DeleteTopology(std::vector<thbBond *> &bonds, std::vector<thbMolecule *> &molecules,
                    std::vector<thbAtom *> &atoms)
{
	DeleteVectorPointers(bonds);
	DeleteVectorPointers(molecules);
	DeleteVectorPointers(atoms);
}

// Emit the seven specializations in TraceCore. Document the template once.
/// @cond
template void DeleteVectorPointers<ListOfHBonds>(std::vector<ListOfHBonds *> &);
template void DeleteVectorPointers<thbAtom>(std::vector<thbAtom *> &);
template void DeleteVectorPointers<thbMolecule>(std::vector<thbMolecule *> &);
template void DeleteVectorPointers<thbBond>(std::vector<thbBond *> &);
template void DeleteVectorPointers<HydrogenBond>(std::vector<HydrogenBond *> &);
template void DeleteVectorPointers<MoleculeDefs>(std::vector<MoleculeDefs *> &);
template void DeleteVectorPointers<AtomTypes>(std::vector<AtomTypes *> &);
/// @endcond
