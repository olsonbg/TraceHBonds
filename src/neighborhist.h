#ifndef _neighborhist_h
#define _neighborhist_h
#include "OutputStatus.h"
void neighborhist(OutputStatus &output, unsigned int NumFramesInTrajectory,
                  char *ofPrefix, char *ofSuffix,
                  struct PBC *Cell,
                  std::vector<ListOfHBonds *>*HBStrings);

#endif // _neighborhist_h
