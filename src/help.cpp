#include "help.h"

char * word_wrap (char* string, int line_width) {
	int i = 0;
	int k, counter;

	while( (i+line_width-1) < (int)strlen( string ) )
	{
		counter = i+line_width-1;

		// check for nearest whitespace back in string
		for ( k = counter; k > i; k--)
		{
			if ( isspace( string[k] ) )
			{
				string[k] = '\n';
				i = k + 1;
				break;
			}
		}
		if ( k == i ) // No white space found, then search forward.
		{
			for ( k = counter; k < (int)strlen(string); k++)
			{
				if ( isspace( string[k] ) )
				{
					string[k] = '\n';
					i = k+1;
					break;
				}
			}
			if ( k >= (int)strlen(string) )
				return(string);
		}
	}

	return(string);
}

void HelpIndented(const char *text, unsigned int indent, unsigned int wrap, std::ostream &out)
{
	char wrapped_text[strlen(text)+1];
	strcpy(wrapped_text,text);

	word_wrap(wrapped_text,wrap-indent);

	for( unsigned int i = 0; i < indent; i++)
		out << " ";

	for(unsigned int i=0; i < strlen(wrapped_text); i++)
	{
		out << wrapped_text[i];
		if ( wrapped_text[i] == '\n')
		{
			for( unsigned int ii = 0; ii < indent; ii++)
				out << " ";
		}
	}
	out << "\n";
}

void HelpOption(const char *v1, const char *v2, const char *text, std::ostream &out)
{
	int INDENT=8;
	int WRAP=76;

	if (v1 != NULL) HelpIndented(v1, INDENT, WRAP, out);
	if (v2 != NULL) HelpIndented(v2, INDENT, WRAP, out);
	if (text != NULL) HelpIndented(text, 2*INDENT, WRAP, out);

	out << "\n";
}

void HelpExample(std::ostream &out, std::initializer_list<const char *> lines)
{
	for (auto line = lines.begin(); line != lines.end(); ++line)
	{
		out << (line == lines.begin() ? "    " : "      ") << *line;
		if (line + 1 != lines.end())
			out << " \\";
		out << "\n";
	}
	out << "\n";
}

static void BondExample(std::ostream &out)
{
	HelpExample(out, {"TraceHBonds -i molecule.arc -p HBonds -s .dat",
	                  "-r 2.5 -a 90 -H h1o -A o2h --list"});
}

static void PocketExample(std::ostream &out)
{
	HelpExample(out, {"FreeVolume -i PIB.data -m molecules.txt -t dump.lammpstrj.gz",
	                  "--atom-radii examples/PIB.radii --analyze-pockets"});
}

void HelpMoleculeSources(std::ostream &out)
{
	HelpOption("--molecules FILE", "-m FILE", "Give a molecule ID and inclusive atom ID range per row. "
	           "Cover every atom exactly once. Repeated molecule IDs join ranges.", out);
	HelpOption("--use-molecule-ids", nullptr, "Read the second field of Atoms # full. Each zero-ID atom "
	           "gets its own molecule. Dump mol values never determine membership.", out);
	HelpOption("--molecules-from-bonds", nullptr, "Group atoms connected by data file bonds. "
	           "Number groups from 1 by minimum atom ID. Crosslinks join groups. "
	           "Isolated atoms form separate molecules. Membership stays fixed across frames.", out);
}

void FreeVolumeHelp(unsigned int defaultMaxSamples)
{
	auto &out = std::cout;
	out << "FreeVolume Version " << TraceHBonds_VERSION << "\n\n";
	HelpIndented("Usage: FreeVolume -i DATA (-m MOLS | --use-molecule-ids | --molecules-from-bonds) -t DUMP --atom-radii FILE [options]", 0, 76, out);
	out << "\n";
	HelpIndented("By default, report fractional free volume (FFV) for each frame without writing JSON.", 8, 76, out);
	out << "\nRequired inputs\n";
	HelpOption("--input FILE", "-i FILE", "LAMMPS data file.", out);
	HelpMoleculeSources(out);
	HelpOption("--trajectory FILE", "-t FILE", "LAMMPS trajectory.", out);
	HelpOption("--atom-radii FILE", nullptr,
	           "Give one LAMMPS type ID and radius in angstroms per row. "
	           "Every type in the data file needs a finite positive radius.", out);

	out << "Options\n";
	HelpOption("--frames LIST", nullptr,
	           "Use all (default) or one-based file positions, e.g. 2,5-10:2. "
	           "Ranges are inclusive. Overlaps count once in file order.", out);
	HelpOption("--probe-radius R", nullptr,
	           "Probe radius in angstroms (default 0.75). Use a finite positive value. "
	           "Values outside 0.1 to 3.0 angstroms trigger a warning.", out);
	const std::string limit = "Set a positive sample limit for each frame and each pocket "
	                          "integration (default " + std::to_string(defaultMaxSamples) + ").";
	HelpOption("--max-samples N", nullptr, limit.c_str(), out);
	HelpOption("--cell-stopping MODE", nullptr,
	           "Choose legacy (default) or confidence (2% relative error at "
	           "95% confidence). This rule applies only to whole-cell FFV.", out);
	HelpOption("--json FILE", nullptr,
	           "Write one JSON array to FILE. Use .json.gz (recommended), "
	           ".json.bz2, .json.xz or .json.zst for compression when available. "
	           "Each selected frame includes "
	           "its original number and sampling counts. Order can vary. "
	           "With --analyze-pockets, include pockets instead of separate files.", out);
	HelpOption("--analyze-pockets", nullptr,
	           "Group free sites, calculate pocket volumes and by default write a JSON "
	           "file per frame in the current directory (fv-FreeVolume1.json, "
	           "fv-FreeVolume2.json, ...). Pocket resolution remains unverified.", out);
	HelpOption("--overwrite", nullptr,
	           "Replace existing regular JSON files after successful writes. "
	           "By default all output paths must be new.", out);
	HelpOption("--freevolume", nullptr, "Optional. Free volume is already enabled.", out);
	HelpOption("--verbose", nullptr, "Show progress.", out);
	HelpOption("--brief", nullptr, "Disable verbose output.", out);
	HelpOption("--version", nullptr, "Show the version and exit. Use alone.", out);
	HelpOption("--help", "-h", "Show this help.", out);

	out << "Example:\n";
	HelpIndented("For PIB, verify that the example radii match your atom types. "
	             "Omit --analyze-pockets for whole-cell FFV only.", 0, 76, out);
	PocketExample(out);
}

void Help(char *name, bool hydrogenOnly)
{
	std::cerr << "\n" << name << " Version ";
	std::cerr << TraceHBonds_VERSION;
	std::cerr << "\n";
	std::cerr << "\n";

	std::cerr << "USAGE: " << "\n";
	const char *usage = "-i <file> [-t <file> -m <file>] -p <prefix> -s <suffix> -r <distance cutoff> -a <angle cutoff> -H <hydrogen forcefield> -A <acceptor forcefield> [-b <number>] [--verbose] [--brief] [--povray] [--lifetime] [--lengths] [--angles] [--list] [--sizehist] [--neighborhist] [--json] [--jsonall] [--incell] [--all]";
	std::string USAGE = name;
	USAGE += " ";
	USAGE += hydrogenOnly
	         ? "-i <file> [-t <trajectory> (-m <molecules> | --use-molecule-ids | --molecules-from-bonds)] -p <prefix> -s <suffix> -r <distance> -a <angle> -H <hydrogen> -A <acceptor> <mode> [options]"
	         : usage;
	HelpOption(USAGE.c_str(),
	           NULL,
	           NULL);
	if (hydrogenOnly)
	{
		HelpIndented("Select one or more of --lifetime, --lengths, --angles, --list, --sizehist and --neighborhist, or use --all for all six.", 8, 76);
		std::cerr << "\nEXAMPLE:\n";
		BondExample(std::cerr);
	}
	else
	{
		HelpIndented("TraceHBondsLegacy --freevolume -i DATA -m RANGES -t DUMP", 8, 76);
		std::cerr << "\nMIGRATION EXAMPLES:\n";
		HelpIndented("Hydrogen bonds with molecule.arc and molecule.mdf", 0, 76);
		HelpExample(std::cerr, {"TraceHBondsLegacy -i molecule.arc -p old -s .dat",
		                        "-r 2.5 -a 90 -H h1o -A o2h --list"});
		HelpIndented("TraceHBonds uses periodic angles. Choose a fresh output prefix.", 0, 76);
		BondExample(std::cerr);
		HelpIndented("Legacy free volume uses built-in PIB radii and a range file.", 0, 76);
		HelpExample(std::cerr, {"TraceHBondsLegacy --freevolume -i PIB.data",
		                        "-m molecules.txt -t dump.lammpstrj.gz"});
		HelpIndented("For FreeVolume, verify the radii for every atom type. Run in a "
		             "fresh directory to avoid existing pocket files. Omit "
		             "--analyze-pockets for whole-cell FFV only.", 0, 76);
		PocketExample(std::cerr);
	}
	std::cerr << "OPTIONS:" << "\n";
	HelpOption("--input <file>",
	           "-i <file>",
	           "Give the full Discover ARC or LAMMPS data filename, including the extension. "
	           "For molecule.arc, place molecule.mdf in the same directory.");
	HelpOption("--trajectory <file>",
	           "-t <file>",
	           "The trajectory file generated from LAMMPS. ");
	if (hydrogenOnly)
	{
		HelpMoleculeSources(std::cerr);
		HelpOption("--frames LIST", nullptr,
		           "Use all (default) or one-based file positions, e.g. 2,5-10:2. "
		           "Ranges are inclusive. Overlaps count once in file order. "
		           "--lifetime and --all require contiguous frames.");
		HelpOption("--overwrite", nullptr,
		           "Replace existing regular results after successful writes. "
		           "By default all output paths must be new. A stale file for an "
		           "empty result is preserved and reported as an error.");
	}
	else
	{
		HelpOption("--molecule <file>", "-m <file>",
		           "Required with -t. Give a molecule ID and inclusive atom ID range per row.");
		HelpOption("--freevolume", nullptr, "Use the legacy free-volume calculation with LAMMPS input.");
	}
	HelpOption("--outprefix <prefix>",
	           "-p <prefix>",
	           "All output will have this string as a prefix to the filenames. For example, to save data as `HBonds1.dat`, use `-p HBonds` as the prefix");
	HelpOption("--outsuffix <suffix>",
	           "-s <suffix>",
	           "All output will have this string as a suffix to the filenames. For example, to save data as 'HBonds1.dat', use `-s .dat` as the suffix");
	HelpOption("--rcutoff <Rc>",
	           "-r <Rc>",
	           hydrogenOnly ? "Required positive cutoff in angstroms. The H-A distance must be less than Rc."
	                        : "Set the cutoff length, in angstroms, for the determination of a hydrogen bond. ");
	HelpOption("--anglecutoff <Ac>",
	           "-a <Ac>",
	           hydrogenOnly ? "Required cutoff in degrees (0 <= Ac < 180). The D-H-A angle must exceed Ac."
	                        : "Set the cutoff angle, in degrees, for the determination of a hydrogen bond.");
	HelpOption("--hydrogen <force field>",
	           "-H <force field>",
	           "Set the force field of donor hydrogens for hydrogen bonding (e.g. -H h1o). More than one force field may be used by specifying additional -H force field parameters.  **NOTE** the short option is a capital 'H.'");
	HelpOption("--acceptor <force field>",
	           "-A <force field>",
	           "Set the force field of acceptor atoms for hydrogen bonding. More than one force field may be used by specifying additional -A force field parameters (e.g. -A o2h -A o1=). **NOTE** the short option is a capital 'A.'");
	HelpOption("--bins <number>",
	           "-b <number>",
	           "Minimum number of bins to show in histograms.");
	HelpOption("--povray",
	           NULL,
	           "Output in povray format, relevant for --sizehist only.");
	HelpOption("--json",
	           NULL,
	           "Output in json format, relevant for --sizehist only. Useful for processing with python, and blender scripts in the blender/ directory.");
	HelpOption("--jsonall",
	           NULL,
	           "Saves the chemical structure for all frames in json format. Useful for processing with python, and blender scripts in the blender/ directory.");
	HelpOption("--incell",
	           NULL,
	           "Apply PBC to all hydrogen bond chains (each chain will start inside the PBC cell). Relevant for --sizehist only.");
	HelpOption("--verbose",
	           NULL,
	           "Show verbose messages while running.");
	HelpOption("--brief",
	           NULL,
	           "Show brief messages while running.");
	HelpOption("--lifetime",
	           NULL,
	           "Calculate hydrogen bond lifetime correlations.");
	HelpOption("--lengths",
	           NULL,
	           "Save length of all hydrogen bonds.");
	HelpOption("--angles",
	           NULL,
	           "Save angle of all hydrogen bonds.");
	HelpOption("--list",
	           NULL,
	           "Save list of all hydrogen bonds.");
	HelpOption("--sizehist",
	           NULL,
	           "Save hydrogen bond strings and histograms.");
	HelpOption("--neighborhist",
	           NULL,
	           "Save neighbor length lists.");
	HelpOption("--all",
	           NULL,
	           "Do all calculations and save all data.");
	HelpOption("--version", nullptr, "Show the version and exit. Use alone.");
	HelpOption("--help",
	           "-h",
	           "This help screen");
	std::cerr << "\n";
	std::cerr << "Compiled on " << __DATE__;
	std::cerr << " at " << __TIME__ << "." <<"\n";
	std::cerr << "Author: Brian G. Olson (olsonbg@gmail.com)" <<"\n";
}

