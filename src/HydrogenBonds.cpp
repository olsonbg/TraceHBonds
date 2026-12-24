/** @file
 * @brief Hydrogen-bond candidate tests.
 */
#include "HydrogenBonds.h"

void getHydrogenBondElements( std::vector<struct thbAtom *> *atom,
                              std::vector<struct thbAtom *> *hydrogendonors,
                              std::vector<struct thbAtom *> *acceptors,
                              struct HydrogenBondMatching *match)
{
	std::vector<struct thbAtom *>::iterator it_a1;

	// The user may have specified a match more than once, when an acceptor may
	// hydrogen bond more than once. I don't think a hydrogen can hydrogen bond
	// more than once, but I'll leave the option here.
	std::map<std::string,unsigned int>H;
	std::map<std::string,unsigned int>A;

	for(unsigned int i=0; i < match->Hydrogens.size(); ++i) {
		H[ match->Hydrogens.at(i) ]++; }

	for(unsigned int i=0; i < match->Acceptors.size(); ++i) {
		A[ match->Acceptors.at(i) ]++; }

	for( it_a1 = atom->begin(); it_a1 < atom->end(); ++it_a1)
	{
		if ( H.find((*it_a1)->ForceField) != H.end())
		{
			(*it_a1)->HydrogenBondMax = H[(*it_a1)->ForceField];
			hydrogendonors->push_back( *it_a1 );
			// hydrogendonors->insert(hydrogendonors->end(),
			//                        H[(*it_a1)->ForceField],
			//                        *it_a1);
		}
		else if( A.find((*it_a1)->ForceField) != A.end())
		{
			(*it_a1)->HydrogenBondMax = A[(*it_a1)->ForceField];
			acceptors->push_back( *it_a1 );
			// acceptors->insert(acceptors->end(),
			//                   A[(*it_a1)->ForceField],
			//                   *it_a1);
		}
	}
	DEBUG_MSG("Capacity/size of hydrogens: " << hydrogendonors->capacity() << "/" << hydrogendonors->size());
	if ( hydrogendonors->size() != hydrogendonors->capacity() ) {
		std::vector<struct thbAtom *>(*hydrogendonors).swap(*hydrogendonors);
		DEBUG_MSG("Capacity/size of hydrogens: " << hydrogendonors->capacity() << "/" << hydrogendonors->size());
	}

	DEBUG_MSG("Capacity/size of acceptors: " << acceptors->capacity() << "/" << acceptors->size());
	if ( acceptors->size() != acceptors->capacity() ) {
		std::vector<struct thbAtom *>(*acceptors).swap(*acceptors);
		DEBUG_MSG("Capacity/size of acceptors: " << acceptors->capacity() << "/" << acceptors->size());
	}

	std::vector<std::string>::iterator it;

	BRIEF_CMSG("Hydrogen donors : " << hydrogendonors->size() << " [ ");
	for(it=match->Hydrogens.begin(); it != match->Hydrogens.end();++it)
		BRIEF_CMSG(*it << " ");
	BRIEF_MSG("]");

	BRIEF_CMSG("Acceptors       : " << acceptors->size() << " [ ");
	for(it=match->Acceptors.begin(); it != match->Acceptors.end();++it)
		BRIEF_CMSG(*it << " ");
	BRIEF_MSG("]");
}

/// Return true when A and B share a topology bond.
bool Connected( struct thbAtom *A, struct thbAtom *B )
{
	for ( std::vector<struct thbBond *>::iterator it = A->Bonds.begin();
	      it < A->Bonds.end();
	      ++it )
	{
		if (std::find(B->Bonds.begin(), B->Bonds.end(), *it) != B->Bonds.end())
		{
			// VERBOSE_MSG("Connected");
			return(true);
		}
	}

	// VERBOSE_MSG("Not Connected");
	return(false);
}

/// Return borrowed neighbors in bond order. The first neighbor of a hydrogen supplies its donor.
std::vector<struct thbAtom *>ConnectedAtoms( struct thbAtom *atom )
{
	std::vector<struct thbAtom *> c;

	for( std::vector<struct thbBond *>::iterator it = atom->Bonds.begin();
	     it < atom->Bonds.end();
	     ++it)
	{
		( (*it)->A == atom )?c.push_back( (*it)->B ):c.push_back( (*it)->A );
	}

	return(c);
}

// Both readers provide a private frame snapshot.
void HBs( HBVec *hb,
          Point cell,
          std::vector<struct thbAtom *>*hydrogens,
          std::vector<struct thbAtom *>*acceptors,
          const std::vector<Point> *Coordinates, bool SaveMemory,
          double TrjIdx,
          double rCutoff, double angleCutoff, bool periodicAngles)
{

	std::vector<struct thbAtom *>::iterator it_h;
	std::vector<struct thbAtom *>::iterator it_a;

	Point r;

	double rCutoff2 = pow(rCutoff,2.0);
	double r2;

	// Location of the Hydrogen (H) atom, the Acceptor (A) atom, and the Donor
	// (D) covalently bonded to the Hydrogen.
	Point H,A,D;

	for( it_h = hydrogens->begin(); it_h < hydrogens->end(); ++it_h)
	{
		// location of the hydrogen of interest.
		H = Coordinates->at( (*it_h)->snapshotIndex );

		for( it_a = acceptors->begin(); it_a < acceptors->end(); ++it_a)
		{
			// Make sure this acceptor is not covalently bonded to the hydrogen
			// we are looking at.  The angle check would catch this, but this
			// will skip a few calculations.
			if ( Connected(*it_a, *it_h) )
				continue;

			// location of the acceptor atom of interest.
			A = Coordinates->at( (*it_a)->snapshotIndex );

			r = H.minimumImage( A, cell );
			r2 = r.magnitudeSquared();

			if ( r2 < rCutoff2)
			{
				// Distance cutoff is good, now check the angle.
				std::vector<struct thbAtom *>donors = ConnectedAtoms(*it_h);

				// Only one atom can be bonded to a hydrogen, so we know
				// element zero (0) is the one we want.
				// D is the location of the donor atom connected to the
				// Hydrogen.
				D = Coordinates->at( donors.at(0)->snapshotIndex );

				// Use the same H-to-A image as the distance test. The
				// combined legacy executable keeps its raw-coordinate angle.
				const double angle = periodicAngles
					? Point().angle(r, H.minimumImage(D, cell))
					: H.angle(A,D);
				if ( angle > angleCutoff )
				{
					struct HydrogenBond *NewHB;
					NewHB = new struct HydrogenBond;

					NewHB->length   = sqrt(r2);
					NewHB->angle    = angle;
					NewHB->hydrogen = *it_h;
					NewHB->acceptor = *it_a;
					NewHB->donor    = donors.at(0);
					NewHB->TrajIdx  = TrjIdx;
					if (!SaveMemory)
						NewHB->acceptorDonorDistance=D.minimumImageDistance(A,cell);

					hb->push_back(NewHB);
				}
			}
		}
	}
}
