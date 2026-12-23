// Compile with -include and the header under test. Compare both reports
// on the same toolchain so the test does not assume a particular ABI.
#include <cstddef>
#include <iostream>

#define LAYOUT(T) std::cout << #T << ' ' << sizeof(T) << ' ' << alignof(T) << '\n'
#define FIELD(T, member) std::cout << #member << ' ' << offsetof(T, member) << '\n'

int main()
{
	LAYOUT(PBC);
	FIELD(PBC, p);
	FIELD(PBC, angles);
	FIELD(PBC, frames);

	LAYOUT(thbBond);
	FIELD(thbBond, A);
	FIELD(thbBond, B);
	FIELD(thbBond, Order);
	FIELD(thbBond, A_ID);
	FIELD(thbBond, B_ID);

	LAYOUT(thbMolecule);
	FIELD(thbMolecule, Name);
	FIELD(thbMolecule, atoms);
	FIELD(thbMolecule, bonds);

	LAYOUT(thbAtom);
	FIELD(thbAtom, p);
	FIELD(thbAtom, ID);
	FIELD(thbAtom, Type);
	FIELD(thbAtom, Name);
	FIELD(thbAtom, Residue);
	FIELD(thbAtom, ResidueNum);
	FIELD(thbAtom, Molecule);
	FIELD(thbAtom, ForceField);
	FIELD(thbAtom, AtomTypeID);
	FIELD(thbAtom, HydrogenBondMax);
	FIELD(thbAtom, Bonds);
	FIELD(thbAtom, ConnectedAtom);
	FIELD(thbAtom, ConnectedAtomName);
	FIELD(thbAtom, ConnectedAtomResidue);
	FIELD(thbAtom, ConnectedAtomResidueNum);
	FIELD(thbAtom, ConnectedAtomBondOrder);

	return PBC().frames != 0 || thbAtom().HydrogenBondMax != 0;
}
