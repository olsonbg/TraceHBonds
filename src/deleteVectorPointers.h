/// @file
/// @brief Cleanup of owned objects.
#ifndef TRACEHBONDS_DELETEVECTORPOINTERS_H
#define TRACEHBONDS_DELETEVECTORPOINTERS_H

#include <vector>

struct thbBond;
struct thbMolecule;
struct thbAtom;

/// Delete the owned objects and empty the vector. Null entries are allowed.
/// Each non-null pointer must own a distinct object. Finish all borrowers first.
template<class T>
void DeleteVectorPointers(std::vector<T *> &v);

/// After all borrowers finish, release bonds, then molecules, then atoms.
/// Only pass owning vectors. Partially populated and empty vectors are valid.
void DeleteTopology(std::vector<thbBond *> &bonds, std::vector<thbMolecule *> &molecules,
                    std::vector<thbAtom *> &atoms);

#endif
