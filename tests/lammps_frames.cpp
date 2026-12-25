// Exercise the synchronous TraceCore API without workers or analysis dispatch.
#include "ReadLAMMPS.h"
#include "deleteVectorPointers.h"
#include <cassert>
#include <iostream>
#include <utility>

int main(int argc, char **argv)
{
	assert(argc == 3 || argc == 4);
	LammpsMoleculeSource source;
	source.kind = LammpsMoleculeSource::DataIds;
	std::vector<thbAtom *> atoms;
	std::vector<thbMolecule *> molecules;
	std::vector<thbBond *> bonds;
	LammpsAtomIndex index;
	if (!ReadLAMMPSConnections(argv[1], source, &atoms, index, &molecules, &bonds))
		return 2;

	std::vector<LammpsFrame> frames;
	const bool ok = ReadLAMMPSFrames(argv[2], atoms, index, [&](LammpsFrame &&frame) {
		frames.push_back(std::move(frame));
		return argc == 3;
	});
	for (auto &frame : frames) {
		assert(frame.coordinates.size() == atoms.size());
		std::cout << "FRAME " << frame.number << " " << frame.timestep;
		auto print = [](Point p) {
			std::cout << " " << p.x() << " " << p.y() << " " << p.z();
		};
		print(frame.origin);
		print(frame.box);
		for (size_t i = 0; i < atoms.size(); ++i) {
			assert(atoms[i]->p.empty() && atoms[i]->snapshotIndex == i);
			std::cout << " " << atoms[i]->ID;
			print(frame.coordinates[i]);
		}
		std::cout << "\n";
	}
	DeleteVectorPointers(bonds);
	DeleteVectorPointers(molecules);
	DeleteVectorPointers(atoms);
	return ok ? 0 : 1;
}
