#include "FreeVolumeProfile.h"
#include <vector>
#include <time.h>
#include "MessageDefines.h"
#include "deleteVectorPointers.h"
#include "OpenFile.h"
#include "WorkerThreads.h"
#include "ReadLAMMPS.h"
#include "cpu.h"
#include "flags.h"

#define GETLINE_BUF    1023

bool ReadLAMMPSBonds(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                     std::vector<struct thbBond *> *bonds,
                     int *lineno) {

	char line[GETLINE_BUF+1];
	int n; // To check number of assigned values in sscanf
	struct thbBond *NewBond;
	unsigned int A_id; // Atom ID number
	unsigned int B_id; // Atom ID number

	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); (*lineno)++;
	// Skip mandatory blank line after the 'Bonds' keyword
	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); (*lineno)++;
	// Make sure line is null terminated.
	line[GETLINE_BUF]='\0';

	while ( ! in->eof() )
	{
		n = sscanf( line, "%*u %*u %u %u", &A_id, &B_id);

		if (n <= 0)
			return(true); // End of Bonds section.

		if (n != 2)
			return(false); // Wrong number of arguments.

		NewBond = new struct thbBond;
		NewBond->A_ID = A_id;
		NewBond->B_ID = B_id;
		// LAMMPS does not store bond order, so set to 1 for now.
		NewBond->Order = 1;

		bonds->push_back(NewBond);

		in->getline(line,GETLINE_BUF); (*lineno)++;
		// Make sure line is null terminated.
		line[GETLINE_BUF]='\0';
	}
	(*lineno)--;

	return(true);
}
bool ReadLAMMPSAtoms(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                     std::vector<struct thbAtom   *> *atom,
                     int *lineno) {

	char line[GETLINE_BUF+1];
	int n; // To check number of assigned values in sscanf
	struct thbAtom *NewAtom;
	unsigned int id; // Atom ID number
	unsigned int resnum; // Residue number (molecule-ID in LAMMPS).
	unsigned int atomtypeid; // Atom Type ID

	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); (*lineno)++;
	// Skip mandatory blank line after the 'Atoms' keyword
	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); (*lineno)++;
	// Make sure line is null terminated.
	line[GETLINE_BUF]='\0';

	while ( ! in->eof() )
	{
		n = sscanf( line, "%u %u %u", &id, &resnum, &atomtypeid );

		if (n <= 0)
			return(true); // End of Atoms section.

		if (n != 3)
			return(false); // Wrong number of values.

		NewAtom = new struct thbAtom;
		NewAtom->ID = id;
		NewAtom->ResidueNum = resnum;
		NewAtom->AtomTypeID = atomtypeid;

		atom->push_back(NewAtom);

		in->getline(line,GETLINE_BUF); (*lineno)++;
		// Make sure line is null terminated.
		line[GETLINE_BUF]='\0';
	}
	(*lineno)--;

	return(true);
}

bool ReadLAMMPSMasses(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                      std::vector<struct AtomTypes *> *atomtype,
                      int *lineno) {

	char line[GETLINE_BUF+1];
	int n; // To check number of assigned values in sscanf
	struct AtomTypes *NewMass;
	int id; // Masses ID number
	double mass; // Mass
	char *comment;

	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); (*lineno)++;
	// Skip mandatory blank line after the 'Masses' keyword
	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); (*lineno)++;
	// Make sure line is null terminated.
	line[GETLINE_BUF]='\0';

	while ( ! in->eof() )
	{
		n = sscanf( line, "%u %lf", &id, &mass );
		if (n <= 0)
			return(true); // End of Masses section.

		if (n != 2)
			return(false); // Wrong number of values.

		NewMass = new struct AtomTypes;
		NewMass->id = id;
		NewMass->mass = mass;

		// Check for a comment.
		if ( (comment = strstr(line,"#")) != NULL ){
			comment++; // Skip the '#' character

			// Skip leading whitespace
			for(; isspace(*comment) && *comment != '\0'; comment++ );

			strncpy(NewMass->comment, comment, 1023);
		} else {
			NewMass->comment[0] = '\0';
		}
		atomtype->push_back(NewMass);

		in->getline(line,GETLINE_BUF); (*lineno)++;
		// Make sure line is null terminated.
		line[GETLINE_BUF]='\0';
	}

	(*lineno)--;

	return(true);
}

struct AtomTypes *ReadLAMMPSAtomTypeWithID(std::vector<struct AtomTypes *> *atomtype,
                                 unsigned int ID) {

	for(auto it = std::begin(*atomtype) ; it < std::end(*atomtype); ++it)
		if ( (*it)->id == ID ) return((*it));

	return(NULL);
}

LammpsAtomIndex::LammpsAtomIndex(const std::vector<thbAtom *> &atoms)
{
	byID.reserve(atoms.size());
	for (auto *atom : atoms)
		byID.emplace(atom->ID, atom); // Preserve the first match of the old search.
}

thbAtom *LammpsAtomIndex::find(unsigned int id) const
{
	const auto it = byID.find(id);
	return it == byID.end() ? nullptr : it->second;
}

bool ReadLAMMPSBondsToMolecule(std::vector<struct thbBond      *> *bonds) {

	DEBUG_MSG("Starting ReadLAMMPSBondsToMolecule()");
	for(auto it = std::begin(*bonds) ; it < std::end(*bonds); ++it) {
		if ( (*it)->A->Molecule == NULL )
		{
			std::cout << "Error: No molecule defined for atom "
				      << (*it)->A->ID
				      << "!\n";
			return(false);
		}

		(*it)->A->Molecule->bonds.push_back(*it);
	}
	DEBUG_MSG("Ending ReadLAMMPSBondsToMolecule()");

    return(true);
}

bool ReadLAMMPSAssignMolecules(const LammpsAtomIndex &index,
                     std::vector<struct thbMolecule  *> *molecules,
                     std::vector<struct MoleculeDefs *> *moldefs ) {

	struct thbMolecule *NewMolecule;
	struct thbAtom *A;

	DEBUG_MSG("Starting ReadLAMMPSAssignMolecules()");
	for(auto it = std::begin(*moldefs) ; it < std::end(*moldefs); ++it)
	{
		NewMolecule = new struct thbMolecule;

		NewMolecule->Name = std::string("Molecule") + std::to_string((*it)->id);

		for(unsigned int i=(*it)->atomFirst; i <= (*it)->atomLast; ++i)
		{
			A = index.find(i);
			if ( A == NULL ) {
				std::cerr << "Error, could not find atom with ID = " << i << " when assigning molecules!\n";
				return(false);
			}
			NewMolecule->atoms.push_back(A);
			A->Molecule = NewMolecule;
		}

		molecules->push_back(NewMolecule);
	}

	DEBUG_MSG("Ending ReadLAMMPSAssignMolecules()");
	return(true);
}

bool ReadLAMMPSProcessData(std::vector<struct thbAtom      *> *atom,
                       const LammpsAtomIndex &index,
                       std::vector<struct thbBond      *> *bonds,
                       std::vector<struct AtomTypes    *> *atomtype) {

	for(auto it = std::begin(*atom) ; it < std::end(*atom); ++it)
	{
		(*it)->Name = "Atom" + std::to_string((*it)->ID);
		(*it)->Residue = std::string("Residue");
		(*it)->ForceField = ReadLAMMPSAtomTypeWithID(atomtype, (*it)->AtomTypeID)->comment;

	}

	for(auto it = std::begin(*bonds); it < std::end(*bonds); ++it) {
		struct thbAtom *A = index.find((*it)->A_ID);
		struct thbAtom *B = index.find((*it)->B_ID);

		(*it)->A = A;
		(*it)->B = B;

		if ( A == NULL ) {
			std::cerr << "Error, could not find atom with ID = " << (*it)->A_ID << "\n";
			return(false);
		}
		if ( B == NULL ) {
			std::cerr << "Error, could not find atom with ID = " << (*it)->B_ID << "\n";
			return(false);
		}

		// If ForceField of either atom of this bond contains a '=', then
		// assume this bond is a second order.
		if ( (A->ForceField.find("=") != std::string::npos) ||
			 (B->ForceField.find("=") != std::string::npos) ) {
			(*it)->Order = 2;
		}

		A->Bonds.push_back(*it);
		B->Bonds.push_back(*it);

		A->ConnectedAtom.push_back(B);
		B->ConnectedAtom.push_back(A);

		A->ConnectedAtomName.push_back(B->Name);
		B->ConnectedAtomName.push_back(A->Name);

		A->ConnectedAtomResidue.push_back(B->Residue);
		B->ConnectedAtomResidue.push_back(A->Residue);

		A->ConnectedAtomResidueNum.push_back(B->ResidueNum);
		B->ConnectedAtomResidueNum.push_back(A->ResidueNum);

		A->ConnectedAtomBondOrder.push_back((*it)->Order);
		B->ConnectedAtomBondOrder.push_back((*it)->Order);
	}

	/*
	 * for(auto it = std::begin(*bonds) ; it < std::end(*bonds); ++it)
	 *     std::cout << ": "
	 *               << (*it)->A->Name
	 *               << " ("
	 *               << (*it)->A->ForceField
	 *               << ") -- "
	 *               << (*it)->B->Name
	 *               << " ("
	 *               << (*it)->B->ForceField
	 *               << ")"
	 *               << "\n";
	 */

    return(true);
}

bool ReadLAMMPSData(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                    std::vector<struct thbAtom      *> *atom,
                    std::vector<struct thbBond      *> *bonds,
                    LammpsAtomIndex &index) {

	char line[GETLINE_BUF+1];
	int n; // To check number of assigned values in sscanf
	int lineno=0; // Line number of datafile, used for error messages.
	unsigned int val; // temporary value to be stored later.
	std::vector<struct AtomTypes *> atomtype;

	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); lineno++;
	// Make sure line is null terminated.
	line[GETLINE_BUF]='\0';

	while ( ! in->eof() )
	{
		if ( strstr(line, "atoms") != NULL ) {
			n = sscanf( line, "%u", &val );
			if (n != 1) {
				std::cerr << "Error on line " << lineno << ". Expected integer for # of atoms.\n";
				return(false);
			}
			std::cout << "Atoms: " << line << "\n";
			atom->reserve(val);
		} else if ( strstr(line, "bonds") != NULL ) {
			n = sscanf( line, "%u", &val );
			if (n != 1) {
				std::cerr << "Error on line " << lineno << ". Expected integer for # of bonds\n";
				return(false);
			}
			std::cout << "Bonds: " << line << "\n";
			bonds->reserve(val);

		} else if ( strstr(line, "atom types") != NULL ) {
			n = sscanf( line, "%u", &val );
			if (n != 1) {
				std::cerr << "Error on line " << lineno << ". Expected integer for # of bond types\n";
				return(false);
			}
			std::cout << "Atom types: " << line << "\n";
			atomtype.reserve(val);
			DEBUG_MSG("Capacity/size of atomtypes: " << atomtype.capacity() << "/" << atomtype.size());
		} else if ( strstr(line, "Masses") != NULL ) {
			DEBUG_MSG("Masses section.");
			if (!ReadLAMMPSMasses( in, &atomtype, &lineno )) {
				std::cerr << "Error on line " << lineno << ". Expected 2 values\n";
				DeleteVectorPointers( atomtype ); atomtype.clear();
				return(false);
			}
			DEBUG_MSG("Capacity/size of atomtypes: " << atomtype.capacity() << "/" << atomtype.size());
		} else if ( strstr(line, "Atoms") != NULL ) {
			DEBUG_MSG("Atoms section.");
			if ( strstr(line,"# full") == NULL ) {
				std::cerr << "Error: Data file needs to be in full atom style.\n";
				DeleteVectorPointers( atomtype ); atomtype.clear();
				return(false);
			}
			if (!ReadLAMMPSAtoms(in, atom, &lineno)) {
				std::cerr << "Error on line " << lineno << ". Expected 3 values\n";
				return(false);
			}
		} else if ( strstr(line, "Bonds") != NULL ) {
			DEBUG_MSG("Bonds section.");
			if (!ReadLAMMPSBonds( in, bonds, &lineno)) {
				std::cerr << "Error on line " << lineno << ". Expected 2 values\n";
				DeleteVectorPointers( atomtype ); atomtype.clear();
				return(false);
			}
		}

		in->getline(line,GETLINE_BUF); lineno++;
		// Make sure line is null terminated.
		line[GETLINE_BUF]='\0';
	}

	DEBUG_MSG("Read " << lineno-1 << " lines.");

	index = LammpsAtomIndex(*atom);
	if ( !ReadLAMMPSProcessData( atom, index, bonds, &atomtype)) {
		std::cerr << "Error: Can not process LAMMPS data.\n";
		DeleteVectorPointers( atomtype ); atomtype.clear();
		return(false);
	}

	DeleteVectorPointers( atomtype ); atomtype.clear();

    return(true);
}

bool ReadLAMMPSMolDefs(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                 std::vector<struct MoleculeDefs *> *moldefs) {

	char line[GETLINE_BUF+1];
	int n; // To check number of assigned values in sscanf
	int lineno=0; // Line number of datafile, used for error messages.
	unsigned int molID, atomA, atomB;
	struct MoleculeDefs *NewMolDef;

	if ( in->eof() ) { return(false);}
	in->getline(line,82); lineno++;
	// Make sure line is null terminated.
	line[GETLINE_BUF]='\0';

	while ( ! in->eof() )
	{
		if ( line[0] == '#' )
		{}//	std::cout << "# Found a comment." << "\n";
		else {
			n = sscanf( line, "%u %u %u", &molID, &atomA, &atomB );

			if ( n != 3 )
			{
				std::cerr << "Error on line " << lineno << ". Expected 3 arguments, read "
				          << n << ".\n";
				return(false);
			}
			NewMolDef = new struct MoleculeDefs;
			NewMolDef->id = molID;
			NewMolDef->atomFirst = atomA;
			NewMolDef->atomLast = atomB;

			moldefs->push_back(NewMolDef);

			// std::cout << "L: " << NewMolDef->id << " / " << atomA << " / " << atomB << "\n";
		}
		in->getline(line,82); lineno++;
		// Make sure line is null terminated.
		line[GETLINE_BUF]='\0';
	}

    return(true);
}

#ifdef THB_PROFILE_FREEVOLUME
// The reader owns these counters and resets them before each frame.
static thread_local fvprofile::Clock::duration lookupTime, storeTime;
#endif

bool ReadLAMMPSFrameCoordinates(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                                const LammpsAtomIndex &index,
                                std::vector<Point> *Coordinates,
                                FrameStorage storage,
                                class Point CellDimensions,
                                class Point Offset,
                                unsigned int N,
                                unsigned int *lineno) {

	char line[GETLINE_BUF+1];
	unsigned int n;
	unsigned int ID;
	double x, y, z;
	Point theOffset = Offset;

	bool isScaled = false;

	// If CellDimensions is not all zeros, then we must be reading a file
	// with scaled coordinates. Also, use a 0,0,0 offset when reading
	// scaled coordinates.
	if ( (CellDimensions.x() != 0.0) &&
	     (CellDimensions.y() != 0.0) &&
	     (CellDimensions.z() != 0.0) )
	{
		isScaled = true;
		theOffset = Point(0,0,0);
	}

	const bool direct = storage == FrameStorage::TopologyOrder;
	if (direct && N != Coordinates->size()) {
		std::cerr << "LAMMPS frame atom count does not match topology\n";
		return false;
	}
	// With N distinct known IDs every slot is written exactly once.
	std::vector<unsigned char> seen(direct ? N : 0);
	for (unsigned int i=0; i < N && (direct || !in->eof()); ++i)
	{
		in->getline(line,GETLINE_BUF);
		if (direct && !*in) {
			std::cerr << "Incomplete LAMMPS coordinate row for atom " << i + 1 << "\n";
			return false;
		}
		(*lineno)++;

		n = sscanf(line, "%u %*u %lf %lf %lf", &ID, &x, &y, &z);
		if (n != 4)
		{
			std::cerr << "Error on line " << *lineno << ". Expected at least 5 numbers.\n";
			return(false);
		}

		// Convert to real coordinate by multiplying by the cell dimensions.
		if ( isScaled ) {
			x = x*CellDimensions.x();
			y = y*CellDimensions.y();
			z = z*CellDimensions.z();
		}

		if (storage == FrameStorage::DumpOrder)
			Coordinates->push_back( Point(x,y,z) - theOffset );
		else
		{
#ifdef THB_PROFILE_FREEVOLUME
			const auto start = fvprofile::Clock::now();
#endif
			auto *target = index.find(ID);
			if (!target) {
				std::cerr << "Unknown LAMMPS atom ID " << ID << " in trajectory\n";
				return false;
			}
#ifdef THB_PROFILE_FREEVOLUME
			const auto found = fvprofile::Clock::now();
			lookupTime += found - start;
#endif
			if (direct) {
				const auto slot = target->snapshotIndex;
				if (seen[slot]) {
					std::cerr << "Duplicate LAMMPS atom ID " << ID << " in trajectory\n";
					return false;
				}
				seen[slot] = 1;
				(*Coordinates)[slot] = Point(x,y,z) - theOffset;
			} else {
				target->p.push_back(Point(x,y,z) - theOffset);
			}
#ifdef THB_PROFILE_FREEVOLUME
			storeTime += fvprofile::Clock::now() - found;
#endif
		}
	}

	return(true);
}
bool ReadLAMMPSFrame(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
                          const LammpsAtomIndex &index,
                          struct PBC *Cell,
                          std::vector<Point> *Coordinates,
                          FrameStorage storage) {

	char line[GETLINE_BUF+1];
	int n; // To check number of assigned values in sscanf
	double Xmin, Xmax;
	double Ymin, Ymax;
	double Zmin, Zmax;
	class Point PointOffset;
	unsigned int lineno = 0;
	unsigned int NumberOfAtoms = 0;
	unsigned int timestep = 0;

	if ( in->eof() ) { return(false);}
	in->getline(line,GETLINE_BUF); lineno++;
	// Make sure line is null terminated.
	line[GETLINE_BUF]='\0';


	while ( ! in->eof() )
	{
		if( !strncmp(line, "ITEM: TIMESTEP", 14) ) {
			in->getline(line,GETLINE_BUF); lineno++;
			// Make sure line is null terminated.
			line[GETLINE_BUF]='\0';
			n = sscanf(line, "%u", &timestep);
			if (n != 1)
			{
				std::cerr << "Error on line " << lineno
				          << ". Expected 1 number.";
				return(false);
			}
		}
		else if( !strncmp(line, "ITEM: NUMBER OF ATOMS", 21) ) {
			in->getline(line,GETLINE_BUF); lineno++;
			// Make sure line is null terminated.
			line[GETLINE_BUF]='\0';
			n = sscanf(line, "%u", &NumberOfAtoms);
			if (n != 1)
			{
				std::cerr << "Error on line " << lineno
				          << ". Expected 1 number.";
				return(false);
			}
		}
		else if( !strncmp(line, "ITEM: BOX BOUNDS", 16) ) {
			in->getline(line,GETLINE_BUF); lineno++;
			// Make sure line is null terminated.
			line[GETLINE_BUF]='\0';
			n = sscanf(line, "%lf %lf", &Xmin, &Xmax);
			if (n != 2)
			{
				std::cerr << "Error on line " << lineno
				          << ". Expected 2 numbers.";
				return(false);
			}

			in->getline(line,GETLINE_BUF); lineno++;
			// Make sure line is null terminated.
			line[GETLINE_BUF]='\0';
			n = sscanf(line, "%lf %lf", &Ymin, &Ymax);
			if (n != 2)
			{
				std::cerr << "Error on line " << lineno
				          << ". Expected 2 numbers.";
				return(false);
			}

			in->getline(line,GETLINE_BUF); lineno++;
			// Make sure line is null terminated.
			line[GETLINE_BUF]='\0';
			n = sscanf(line, "%lf %lf", &Zmin, &Zmax);
			if (n != 2)
			{
				std::cerr << "Error on line " << lineno
				          << ". Expected 2 numbers.\n";
				return(false);
			}

			// This will be subtracted from all coordinates.
			PointOffset = Point(Xmin, Ymin, Zmin);

			// Shift PBC box to start at origin.
			Cell->p.push_back(Point(Xmax,Ymax,Zmax) - PointOffset);
			Cell->angles.push_back(Point(90.0, 90.0, 90.0));
			Cell->frames++;

		} else if (!strncmp(line, "ITEM: ATOMS", 11)) {

			if (!strncmp(line, "ITEM: ATOMS id mol x y z", 24)) {
				return(ReadLAMMPSFrameCoordinates(in,
				                                  index,
				                                  Coordinates,
				                                  storage,
				                                  Point(0,0,0),
				                                  PointOffset,
				                                  NumberOfAtoms,
				                                  &lineno));
			} else if (!strncmp(line, "ITEM: ATOMS id mol xs ys zs", 27)) {
				return(ReadLAMMPSFrameCoordinates(in,
				                                  index,
				                                  Coordinates,
				                                  storage,
				                                  Cell->p.back(),
				                                  PointOffset,
				                                  NumberOfAtoms,
				                                  &lineno));
			} else {
				std::cerr << "Error on line " << lineno
				          << ". Expected to start with either 'ITEM: ATOMS id mol x y z', or 'ITEM:ATOMS id mol xs ys zs'.\n";
				return(false);
			}
		}

		in->getline(line,GETLINE_BUF); lineno++;
		// Make sure line is null terminated.
		line[GETLINE_BUF]='\0';
	}

	// Nothing left to read in this file, so signal done with a return false.
	return(false);
}


bool ReadLAMMPSConnections( char *fileData,
                            char *fileMols,
                            std::vector<struct thbAtom     *> *atom,
                            LammpsAtomIndex &index,
                            std::vector<struct thbMolecule *> *molecules,
                            std::vector<struct thbBond     *> *bonds ) {


	std::vector<struct MoleculeDefs *> moldefs;
	struct PBC Cell;

	// Open LAMMPS molecular definitions file.
	std::ifstream ifpMols;
	boost::iostreams::filtering_stream<boost::iostreams::input> inMols;

	if ( !openfile(fileMols, &inMols, &ifpMols) ) {
		return(false);
	} else {
		VERBOSE_MSG("Reading molecule configuration from " << fileMols);
		// ReadMdf( &MDFin, atom, molecules );
		if ( !ReadLAMMPSMolDefs(&inMols, &moldefs) ) {
			ifpMols.close();
			return(false);
		}
		VERBOSE_MSG("Read " << moldefs.size() << " molecule configuations");
		ifpMols.close();
	}

	DEBUG_MSG("Capacity/size of moldefs: " << moldefs.capacity() << "/" << moldefs.size());

	// Open LAMMPS data file.
	std::ifstream ifpData;
	boost::iostreams::filtering_stream<boost::iostreams::input> inData;

	if ( !openfile(fileData, &inData, &ifpData) ) {
		DeleteVectorPointers( moldefs ); moldefs.clear();
		return(false);
	} else {
		VERBOSE_MSG("Reading LAMMPS data file from " << fileData);

		if ( !ReadLAMMPSData(&inData, atom, bonds, index) ) {
			ifpData.close();
			// Do not need moldefs anymore.
			DeleteVectorPointers( moldefs ); moldefs.clear();
			return(false);
		}

		ifpData.close();

		if ( !ReadLAMMPSAssignMolecules(index, molecules, &moldefs ) ) {
			DeleteVectorPointers( moldefs ); moldefs.clear();
			return(false);
		}
		if ( !ReadLAMMPSBondsToMolecule(bonds) ) {
			DeleteVectorPointers( moldefs ); moldefs.clear();
			return(false);
		}

	}

	DEBUG_MSG("Capacity/size of atoms: " << atom->capacity() << "/" << atom->size());
	DEBUG_MSG("Capacity/size of bonds: " << bonds->capacity() << "/" << bonds->size());


	DeleteVectorPointers( moldefs ); moldefs.clear();

	return(true);
}

bool ReadLAMMPSPositions(const char *fileTrj,
                         std::vector<struct thbAtom *> *atom,
                         const LammpsAtomIndex &index,
                         struct PBC *Cell,
                         std::vector<struct thbAtom *> *hydrogens,
                         std::vector<struct thbAtom *> *acceptors,
                         double rCutoff, double angleCutoff, bool SaveMemory,
                         unsigned int flags, FreeVolumeOptions volume) {

	// Open LAMMPS trajectory file
	std::ifstream ifpTrj;
	boost::iostreams::filtering_stream<boost::iostreams::input> inTrj;

	if ( !openfile(fileTrj, &inTrj, &ifpTrj) ) {
		return(false);
	}

	VERBOSE_MSG("Reading atom coordinates from " << fileTrj);

	// Only dedicated FreeVolume has a positive sample limit. Legacy and
	// retained hydrogen-bond jobs still need the history-and-copy path.
	const bool direct = (flags & Flags::FREEVOLUME) && volume.maxSamples;
	const auto storage = direct ? FrameStorage::TopologyOrder :
	                     SaveMemory ? FrameStorage::DumpOrder : FrameStorage::History;
	for (unsigned int i = 0; i < atom->size(); ++i)
		atom->at(i)->snapshotIndex = storage == FrameStorage::DumpOrder ? atom->at(i)->ID : i;

	time_t timer = time(NULL);

	while ( 1 ) {

		struct worker_data_s wd;

		wd.coordinates = new std::vector<Point>;
#ifdef THB_PROFILE_FREEVOLUME
		const auto allocation = fvprofile::Clock::now();
#endif
		if (direct)
			wd.coordinates->resize(atom->size());
		else
			wd.coordinates->reserve(atom->size());
		wd.saveMemory = SaveMemory;
		wd.jobtype = (flags & Flags::FREEVOLUME) ? THREAD_JOB_FREEVOLUME : THREAD_JOB_HBS;

#ifdef THB_PROFILE_FREEVOLUME
		lookupTime = storeTime = fvprofile::Clock::duration::zero();
		const auto start = fvprofile::Clock::now();
#endif
		const auto queued = Cell->frames;
		if (!ReadLAMMPSFrame(&inTrj, index, Cell, wd.coordinates, storage)) {
			delete wd.coordinates;
			// A rejected ID follows the box header. Only count jobs actually
			// published, so collection can drain earlier frames and finish.
			if (Cell->frames != queued) {
				Cell->frames = queued;
				Cell->p.resize(queued);
				Cell->angles.resize(queued);
				return false;
			}
			break;
		}

#ifdef THB_PROFILE_FREEVOLUME
		const auto loaded = fvprofile::Clock::now();
#endif
		// Only the reader may access growing history. The frame reader
		// has already resolved dump IDs, so copy in topology order.
		if (storage == FrameStorage::History) {
			for (auto *a : *atom)
				wd.coordinates->push_back(a->p.at(Cell->frames - 1));
		}

#ifdef THB_PROFILE_FREEVOLUME
		if (direct)
			std::fprintf(stderr, "\nFV_READ frame=%u input_s=%.9f lookup_s=%.9f history_s=0 snapshot_s=%.9f\n",
			             Cell->frames, fvprofile::Seconds(loaded - start - lookupTime - storeTime).count(),
			             fvprofile::Seconds(lookupTime).count(),
			             fvprofile::Seconds(start - allocation + storeTime).count());
#endif
		// Do not update message more often then once per second.
		if ( difftime(time(NULL), timer) > 1.0 )
		{
			VERBOSE_RMSG("Frames Read: " << Cell->frames);
			timer = time(NULL);
		}

		if (wd.jobtype == THREAD_JOB_FREEVOLUME) {
			wd.atom = atom;
			wd.hb = nullptr;
		} else {
			wd.hb = new HBVec;
			wd.hb->reserve(acceptors->size()*2);
		}

		wd.flags = flags;
		wd.jobnum = Cell->frames;
		wd.num_threads = NumberOfCPUs();
		wd.cell = Cell->p.back();
		wd.hydrogens = hydrogens;
		wd.acceptors = acceptors;
		wd.TrjIdx = Cell->frames - 1;
		wd.rCutoff = rCutoff;
		wd.angleCutoff = angleCutoff;
		wd.volume = volume;

		inQueue.push(wd);
	}

	ifpTrj.close();

	VERBOSE_MSG("Frames Read: " << Cell->frames);
	return(true);
}

