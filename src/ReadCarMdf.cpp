/** @file
 * @brief CAR/ARC input and MDF topology.
 */
#include "MagicNumber.h"
#include "ReadCarMdf.h"
#include "WorkerThreads.h"
#include "cpu.h"
#include "MessageDefines.h"
#include <time.h>
#include <cmath>

/// Extract an unsigned value from a valid numeric MDF field.
unsigned int toUInt(std::string s)
{
	std::stringstream in(s, std::ios_base::in);
	unsigned int result;

	in >> result;

	return result;
};

/// Extract a floating-point value from a valid numeric MDF field.
float toFloat(std::string s)
{
	std::stringstream in(s, std::ios_base::in);
	float result;

	in >> result;


	return result;
};

/// Split MDF connection specifications into residue, number, atom name and bond order fields.
std::vector< std::string >connectedAtoms( const char *connected)
{
	// First split string by spaces.
	std::stringstream ss(connected);

	// Copy from the stream into a vector.
	std::vector< std::string >tokens;
	std::copy(std::istream_iterator< std::string >(ss),
              std::istream_iterator< std::string >(),
              std::back_inserter(tokens) );

	// Each element of vector can have a string like:
	// 1) xxxx_XX:YYYY/zzzz
	// 2) YYYY/zzzz
	// 3) xxxx_xx:YYYY
	// 4) YYYY
	//
	// xxxx_XX, and zzzz are optional
	//
	// The connection vectors with be in groups of 4 for the xxxx ("" if not
	// present), _XX (0 if not present), YYYY (always present), and zzzz (1.0
	// is no present)
	std::vector< std::string > connections;
	for( unsigned int i=0; i< tokens.size(); ++i)
	{
		std::string residue="";
		std::string residueNum="0";
		std::string atomName="";
		std::string bondOrder="1.0";

		std::size_t foundSlash      = tokens.at(i).find("/");
		std::string remaining1;
		if( foundSlash != std::string::npos )
		{
			bondOrder.assign( tokens.at(i), foundSlash+1, std::string::npos );
			remaining1.assign( tokens.at(i), 0, foundSlash );
		}
		else
			remaining1.assign( tokens.at(i) );

		// remaining1 can have one of the following formats:
		// 1) xxxx_XX:YYYY
		// 2) YYYY
		std::size_t foundColon      = remaining1.find(":");
		std::string remaining2 = "";
		if( foundColon != std::string::npos )
		{
			atomName.assign( tokens.at(i), foundColon, std::string::npos);
			remaining2.assign( remaining1, 0, foundColon );
		}
		else
		{
			atomName = remaining1;
			remaining2 = "";
		}

		// remaining2 can have one of the following formats:
		// 1) xxxx_XX
		// 2) <empty string>
		std::size_t foundUnderscore = tokens.at(i).find("_");
		if ( foundUnderscore != std::string::npos )
		{
			residue.assign(remaining2, 0, foundUnderscore );
			residueNum.assign(remaining2, foundUnderscore+1, std::string::npos);
		}


		connections.push_back(residue);
		connections.push_back(residueNum);
		connections.push_back(atomName);
		connections.push_back(bondOrder);
	}

	return(connections);
}

bool ReadMdf(boost::iostreams::filtering_stream<boost::iostreams::input> *in,
             std::vector<struct thbAtom     *> *atom,
             std::vector<struct thbMolecule *> *mol, const char *filename)
{
	struct thbAtom *NewAtom;
	struct thbMolecule *NewMolecule;
	int lineno=0; // Line number of datafile, used for error messages.

	std::string row;
	char molecule[80];
	char residue[5];
	unsigned int residueNum;
	unsigned int ID=0;
	char name[80];
	char type[4];
	char forcefield[4];
	char connected[256];

	bool ReadingMolecule = false;
	while (std::getline(*in, row))
	{
		++lineno;
		const char *line = row.c_str();
		if (line[0] == '!' || line[0] == ' ')
			continue;

		if( line[0] == '@' ) //A Parameter line.
		{
			//Check for '@molecule' parameter.
			if ( !strncmp(line,"@molecule ", 10) )
			{
				/* If we were reading a molecule, then we are done now and can
				 * push to the vector.
				 */
				if ( ReadingMolecule ) {
					mol->push_back(NewMolecule);
				}

				/* Make sure ReadingMolecule is true */
				ReadingMolecule = true;
				if( sscanf(line, "%*s %79s", molecule) != 1 )
				{
					std::cerr << filename << ":" << lineno << ": Error determining molecule name!\n";
					return(false);
				}
				NewMolecule = new struct thbMolecule;
				NewMolecule->Name = molecule;
			}
			else
			{
				/* If we were reading a molecule, then we are done now and can
				 * push to the vector.
				 */
				if ( ReadingMolecule ) {
					mol->push_back(NewMolecule);
				}

				ReadingMolecule = false;
			}
		}
		else if( (line[0] != '#') && ReadingMolecule ) //Must be an atom line.
		{
			int n = sscanf( line,
			                "%4s_%d:%12s %2s %3s %*s %*s %*s %*s %*s %*s %*s %*s %*s %255[^\n]",
			                residue, &residueNum, name, type, forcefield,
			                connected);

			if ( n != 6 )
			{
				std::cerr << filename << ":" << lineno << ": Error. Expected 6 arguments, read "
				          << n << "." << "\n"
						  << " L" << lineno <<": '" << line << "'" << "\n";

				delete NewMolecule;
				return false;
			}
			std::vector<std::string> cA = connectedAtoms(connected);

			NewAtom = new struct thbAtom;
			NewAtom->ID         = ID; ID++;
			NewAtom->Name       = name;
			NewAtom->Type       = type;
			NewAtom->Molecule   = NewMolecule;
			NewAtom->Residue    = residue;
			NewAtom->ResidueNum = residueNum;
			NewAtom->ForceField = forcefield;

			NewMolecule->atoms.push_back(NewAtom);

			for (unsigned int i=0; i< cA.size(); i=i+4)
			{
				NewAtom->ConnectedAtomBondOrder.push_back (toFloat(cA.at(i+3)));
				NewAtom->ConnectedAtomName.push_back      ( cA.at(i+2));

				if( cA.at(i) == "" )
				{ // Its the same as the main atom.
					NewAtom->ConnectedAtomResidue.push_back(NewAtom->Residue);
					NewAtom->ConnectedAtomResidueNum.push_back(NewAtom->ResidueNum);
				}
				else
				{
					NewAtom->ConnectedAtomResidue.push_back( cA.at(i) );
					NewAtom->ConnectedAtomResidueNum.push_back(toUInt(cA.at(i+1)));
				}
			}
			// Save the NewAtom to the list.
			atom->push_back(NewAtom);

		}

	}

	/* If we were reading a molecule, then we are done now and can
	 * push to the vector.
	 */
	if ( ReadingMolecule ) {
		mol->push_back(NewMolecule);
	}

	const bool complete = completeInputStream(*in);
	if (!complete || atom->empty()) {
		std::cerr << filename << ":" << lineno + 1 << ": "
		          << (!complete ? "MDF input stream failure" : "No MDF atoms found") << "\n";
		return false;
	}
	return(true);
}
// Is b connected to a
/// Test whether b matches connection i of a within the same molecule and residue specification.
bool isConnectedAtom( struct thbAtom *a, struct thbAtom *b, unsigned int i)
{
	// Compare the first characters of Name initially, to speed this up a
	// little bit.
	if( (a->ConnectedAtomName.at(i).at(0) == b->Name[0] ) &&
	    (a->ConnectedAtomName.at(i)       == b->Name ) &&
	    (a->Molecule                      == b->Molecule) &&
	    (a->ConnectedAtomResidue.at(i)    == b->Residue) &&
	    (a->ConnectedAtomResidueNum.at(i) == b->ResidueNum) )
		return(true);

	return(false);
}

/// Resolve MDF connections and attach each new bond to both participating atoms.
void doAtomConnections( std::vector<struct thbAtom *> *atom,
                        std::vector<struct thbBond *> *bonds )
{
	struct thbBond *NewBond;
	std::vector<struct thbAtom *>::iterator it_a;
	std::vector<struct thbAtom *>::iterator it_b;

	// All atoms.
	for(it_a = atom->begin() ; it_a < atom->end(); ++it_a)
	{
		// All connections of atom *it_a.
		for(int i=(*it_a)->ConnectedAtomName.size()-1; i >=0 ; --i)
		{
			// Search all atoms for a match to connection.
			for(it_b = atom->begin(); it_b < atom->end(); ++it_b)
			{
				if ( isConnectedAtom( *it_a, *it_b, i ) )
				{
					NewBond = new struct thbBond;
					NewBond->A = *it_a;
					NewBond->B = *it_b;
					NewBond->Order = (*it_a)->ConnectedAtomBondOrder.back();

					bonds->push_back(NewBond);

					// Save the bond in the thbAtom->Bonds vector.
					(*it_a)->Bonds.push_back(NewBond);
					(*it_b)->Bonds.push_back(NewBond);
					// Save the bond in the thbMolecule->bonds vector.
					(*it_a)->Molecule->bonds.push_back(NewBond);

					// We don't need these anymore.
					(*it_a)->ConnectedAtomName.pop_back();
					(*it_a)->ConnectedAtomResidue.pop_back();
					(*it_a)->ConnectedAtomResidueNum.pop_back();
					(*it_a)->ConnectedAtomBondOrder.pop_back();

					// Need to find appropriate element to delete from *it_b->
					// ConnectedAtom* vectors. I am losing the BondOrder value
					// with this methond, but I don't need it.
					int j = (*it_b)->ConnectedAtomName.size()-1;
					for(; j>=0; --j)
					{
						if ( isConnectedAtom( *it_b, *it_a, j ) )
						{
							(*it_b)->ConnectedAtomName.erase(
							        (*it_b)->ConnectedAtomName.begin()+j);
							(*it_b)->ConnectedAtomResidue.erase(
							        (*it_b)->ConnectedAtomResidue.begin()+j);
							(*it_b)->ConnectedAtomResidueNum.erase(
							        (*it_b)->ConnectedAtomResidueNum.begin()+j);
							(*it_b)->ConnectedAtomBondOrder.erase(
							        (*it_b)->ConnectedAtomBondOrder.begin()+j);
							break;
						}
					}
					break;
				}
			}
		}
	}
}

std::string MdfPath(const char *filename)
{
	std::string MDFfile = filename;

	// The user may specify either a .arc, or .car file. They both use a .mdf
	// file for connections.
	size_t tag = MDFfile.rfind(".arc");
	if ( tag == std::string::npos )
		tag = MDFfile.rfind(".car");

	if ( tag != std::string::npos )
		MDFfile.replace(tag, 4, ".mdf");

	return MDFfile;
}

bool ConnectionsMDF(const char *filename,
                    std::vector<struct thbAtom *> *atom,
                    std::vector<struct thbMolecule *> *molecules,
                    std::vector<struct thbBond *> *bonds)
{
	//
	// Read atoms from MDF files.
	//

	const auto MDFfile = MdfPath(filename);
	std::ifstream MDFifp;
	// if (MDFifp == NULL)
	//     return(false);
    boost::iostreams::filtering_stream<boost::iostreams::input> MDFin;

    if ( !openfile( MDFfile.c_str(), &MDFin, &MDFifp ) ) {
	    return(false); }
    else {
		VERBOSE_MSG("Reading atom configuration from " << MDFfile);
		if (!ReadMdf(&MDFin, atom, molecules, MDFfile.c_str()))
			return false;
		MDFifp.close();
    }

	// Free up some space, if possible.
	if ( atom->size() != atom->capacity() )
		std::vector<struct thbAtom *>(*atom).swap(*atom);
	DEBUG_MSG("Capacity/size of atom: " << atom->capacity() << "/" << atom->size());

	bonds->reserve( atom->size() );
	DEBUG_MSG("Capacity/size of bonds: " << bonds->capacity() << "/" << bonds->size());

	VERBOSE_MSG("Determining atom connections.");
	doAtomConnections( atom, bonds );

	// Free up some space, if possible.
	if ( bonds->size() != bonds->capacity() )
		std::vector<struct thbBond *>(*bonds).swap(*bonds);
	DEBUG_MSG("Capacity/size of bonds: " << bonds->capacity() << "/" << bonds->size());

	return(true);
}

namespace {
enum class CarResult { Frame, End, Error };

// Parse into private storage. A box header alone does not promise a worker job.
CarResult ReadCar(boost::iostreams::filtering_istream &in, size_t expected, std::vector<Point> &coordinates,
                  Point &box, Point &angles, const char *filename, size_t frame, size_t &fileLine)
{
	std::string line;
	unsigned int lineno = 0;
	bool started = false, haveBox = false, previousEnd = false;
	auto error = [&](const char *reason) {
		std::cerr << "Error reading " << filename << ", frame " << frame
		          << ", frame line " << lineno << ": " << reason
		          << " (file line " << fileLine << ")\n";
		return CarResult::Error;
	};

	while (true) {
		++lineno;
		++fileLine;
		if (!std::getline(in, line))
			break;
		if (line.find_first_not_of(" \t\r") == std::string::npos)
			continue;
		if (line.compare(0, 3, "end") == 0 &&
		    line.find_first_not_of(" \t\r", 3) == std::string::npos) {
			if (!haveBox)
				return error("end before periodic box");
			if (previousEnd) {
				if (coordinates.size() != expected)
					return error("too few atoms for MDF topology");
				return CarResult::Frame;
			}
			previousEnd = true;
			continue;
		}
		previousEnd = false;
		if (line.find("!DATE") == 0 || line.find("Materials Studio Generated CAR File") == 0 ||
		    line.find("Configurations") == 0 || line.find("PBC=ON") == 0 ||
		    line.find("PBC=OFF") == 0) {
			started = true;
			continue;
		}
		if (line[0] == '!')
			continue;

		double x, y, z;
		if (line.find("PBC ") == 0) {
			if (haveBox)
				return error("duplicate periodic box or missing frame terminator");
			double alpha, beta, gamma;
			if (sscanf(line.c_str(), "%*s %le %le %le %le %le %le",
			           &x, &y, &z, &alpha, &beta, &gamma) != 6 ||
			    !std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z) ||
			    x <= 0 || y <= 0 || z <= 0 ||
			    !(alpha > 0 && alpha < 180 && beta > 0 && beta < 180 &&
			      gamma > 0 && gamma < 180))
				return error("invalid periodic box");
			box = Point(x, y, z);
			angles = Point(alpha, beta, gamma);
			haveBox = true;
			continue;
		}
		if (!haveBox)
			return error("coordinate before periodic box");
		if (coordinates.size() >= expected)
			return error("too many atoms for MDF topology");
		if (sscanf(line.c_str(), "%*s %le %le %le", &x, &y, &z) != 3 ||
		    !std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
			return error("invalid atom coordinates");
		coordinates.emplace_back(x, y, z);
	}
	if (!completeInputStream(in))
		return error("input stream failure or incomplete compressed data");
	if (haveBox)
		return error("missing double end at EOF");
	if (started)
		return error("missing periodic box at EOF");
	if (frame == 1)
		return error("empty CAR/ARC trajectory");
	return CarResult::End;
}
}

bool PositionsCAR(const char *filename,
                  std::vector<struct thbAtom *> *atom,
                  struct PBC *Cell,
                  std::vector<struct thbAtom *> *hydrogens,
                  std::vector<struct thbAtom *> *acceptors,
                  double rCutoff, double angleCutoff, bool SaveMemory, unsigned int flags,
                  const FrameSelection &selection)
{
	// Read coordinates from CAR files.
	std::string CARfile = filename;

	std::ifstream CARifp;
	// if (CARifp == NULL)
	//     return(false);
    boost::iostreams::filtering_stream<boost::iostreams::input> CARin;

	if ( !openfile( CARfile.c_str(), &CARin, &CARifp ) ) {
		return(false); }
	else {
		VERBOSE_MSG("Reading atom coordinates from " << CARfile);
		for (auto *a : *atom)
			a->snapshotIndex = a->ID;

		size_t fileLine = 0, total = 0;
		time_t timer = time(NULL);

		while ( 1 ) {

			struct worker_data_s wd;
			// Workers must not read atom->p while the reader appends later
			// frames. collectFrames releases this snapshot after HBs finishes.
			wd.coordinates = new std::vector<Point>;
			wd.coordinates->reserve(atom->size());
			wd.saveMemory = SaveMemory;
			wd.jobtype = THREAD_JOB_HBS;

			Point box, angles;
			const auto result = ReadCar(CARin, atom->size(), *wd.coordinates,
			                            box, angles, filename, total + 1, fileLine);
			if (result != CarResult::Frame) {
				delete wd.coordinates;
				return result == CarResult::End && selection.complete(filename, total);
			}
			++total;
			if (!selection.contains(total)) {
				delete wd.coordinates;
				continue;
			}
			if (!selection.all())
				Cell->sourceFrames.push_back(total);

			// CAR coordinates follow MDF order. Commit only complete frames.
			if (!SaveMemory)
				for (size_t i = 0; i < atom->size(); ++i)
					(*atom)[i]->p.push_back((*wd.coordinates)[i]);
			Cell->p.push_back(box);
			Cell->angles.push_back(angles);
			++Cell->frames;

			// Update the message every second.
			if ( difftime(time(NULL), timer) > 1.0 )
			{
				VERBOSE_RMSG("Frames : " << Cell->frames);
				timer = time(NULL);
			}

			wd.jobnum = Cell->frames;
			wd.num_threads = NumberOfCPUs();
			wd.cell = Cell->p.back();
			wd.hydrogens = hydrogens;
			wd.acceptors = acceptors;
			wd.TrjIdx = Cell->frames - 1;
			wd.rCutoff = rCutoff;
			wd.angleCutoff = angleCutoff;
			wd.flags = flags;
			wd.hb = new HBVec;
			wd.hb->reserve(acceptors->size()*2);

			inQueue.push(wd);
		}
	}
}
