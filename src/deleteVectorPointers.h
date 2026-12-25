/// @file
/// @brief Cleanup of owned objects.
#ifndef TRACEHBONDS_DELETEVECTORPOINTERS_H
#define TRACEHBONDS_DELETEVECTORPOINTERS_H

#include <vector>

/// Delete the owned objects and empty the vector. Null entries are allowed.
/// Each non-null pointer must own a distinct object. Finish all borrowers first.
template<class T>
void DeleteVectorPointers(std::vector<T *> &v);

#endif
