#ifndef _sizehist_h
#define _sizehist_h
#include "OutputStatus.h"
void sizehist(OutputStatus &output, unsigned int NumFramesInTrajectory,
              char *ofPrefix, char *ofSuffix,
              HBVec *hb,
              struct PBC *Cell,
              int NumBins,
              unsigned int flags,
              std::vector<ListOfHBonds *>*HBStrings);

#endif // _sizehist_h
