#include <cstdlib>
#include <getopt.h>
#include "CommandLine.h"
#include "help.h"

int ParseCommandLine(int argc, char *argv[], CommandLineOptions &options)
{
	int flag[(unsigned int)Flags::COUNT] = {};
	struct option long_options[] =
	{
		/* These options set a flag. */
		{"verbose"     , no_argument, &flag[0],  (unsigned int)Flags::VERBOSE      },
		{"brief"       , no_argument, &flag[0],  0            },
		{"povray"      , no_argument, &flag[1],  (unsigned int)Flags::POVRAY       },
		{"lifetime"    , no_argument, &flag[2],  (unsigned int)Flags::LIFETIME     },
		{"lengths"     , no_argument, &flag[3],  (unsigned int)Flags::LENGTHS      },
		{"angles"      , no_argument, &flag[4],  (unsigned int)Flags::ANGLES       },
		{"sizehist"    , no_argument, &flag[5],  (unsigned int)Flags::SIZE_HIST    },
		{"neighborhist", no_argument, &flag[6],  (unsigned int)Flags::NEIGHBOR_HIST},
		{"json"        , no_argument, &flag[7],  (unsigned int)Flags::JSON         },
		{"incell"      , no_argument, &flag[8],  (unsigned int)Flags::INCELL       },
		{"jsonall"     , no_argument, &flag[9],  (unsigned int)Flags::JSONALL      },
		{"all"         , no_argument, &flag[10], (unsigned int)Flags::ALL          },
		{"list"        , no_argument, &flag[11],  (unsigned int)Flags::LIST       },
		{"freevolume"  , no_argument, &flag[12],  (unsigned int)Flags::FREEVOLUME },
		/* These options don’t set a flag.
		   We distinguish them by their indices. */
		{"input",       required_argument, 0, 'i'},
		{"trajectory",  required_argument, 0, 't'},
		{"molecules",   required_argument, 0, 'm'},
		{"outprefix",   required_argument, 0, 'p'},
		{"outsuffix",   required_argument, 0, 's'},
		{"bins",        required_argument, 0, 'b'},
		{"rcutoff",     required_argument, 0, 'r'},
		{"anglecutoff", required_argument, 0, 'a'},
		{"hydrogen",    required_argument, 0, 'H'},
		{"acceptor",    required_argument, 0, 'A'},
		{"help",        no_argument,       0, 'h'},
		{0, 0, 0, 0}
	};

	int c;
	while(1)
	{
		/* getopt_long stores the option index here. */
		int option_index = 0;

		c = getopt_long (argc, argv, "i:t:m:p:s:f:l:b:r:a:H:A:h",
		                 long_options, &option_index);

		/* Detect the end of the options. */
		if (c == -1)
			break;

		switch (c)
		{
			case 0:
				/* If this option set a flag, do nothing else now. */
				if (long_options[option_index].flag != 0)
					break;
				std::cout << "Option: " << long_options[option_index].name;
				if (optarg)
					std::cout << " with arg " <<  optarg <<"\n";
				break;
			case 'i':
				options.fileData = optarg;
				break;
			case 't':
				options.fileTrj = optarg;
				break;
			case 'm':
				options.fileMols = optarg;
				break;
			case 'p':
				options.ofPrefix = optarg;
				break;
			case 's':
				options.ofSuffix = optarg;
				break;
			case 'b':
				options.NumBins = atoi(optarg);
				break;
			case 'r':
				options.rCutoff = atof(optarg);
				break;
			case 'a':
				options.angleCutoff = atof(optarg);
				break;
			case 'H':
				options.match.Hydrogens.push_back(optarg);
				break;
			case 'A':
				options.match.Acceptors.push_back(optarg);
				break;
			case 'h':
			case '?':
			default:
				Help(argv[0]);
				return(1);
		}
	}

	for ( unsigned int i=0; i < (unsigned int)Flags::COUNT; i++ ) {
		options.flags |= flag[i];
	}
	return EXIT_SUCCESS;
}

int ValidateCommandLine(char *programName, const CommandLineOptions &options)
{
	// Free volume skips hydrogen and acceptor matching even with mixed flags.
	if ( (options.flags & Flags::FREEVOLUME) == 0 )
	{
		if ( options.match.Hydrogens.size() == 0 ) {
			Help(programName);
			BRIEF_MSG("\nError: Must specify at least one type of Hydrogen.");
			return EXIT_FAILURE;
		}
		if ( options.match.Acceptors.size() == 0 ) {
			Help(programName);
			BRIEF_MSG("\nError: Must specify at least one type of Acceptor.");
			return EXIT_FAILURE;
		}
	}

	if ( options.flags & Flags::VERBOSE ) THB_VERBOSE=true;

	if ( (options.fileData == NULL) )
	{
		Help(programName);
		BRIEF_MSG("\nError: Must specify an input file.");
		return EXIT_FAILURE;
	}

	if ( (options.fileTrj != NULL) && (options.fileMols == NULL) )
	{
		Help(programName);
		BRIEF_MSG("\nError: When specifying a trajectory file, must also specify a molecule file.");
		return EXIT_FAILURE;
	}

	if ( (options.fileMols != NULL) && (options.fileTrj == NULL) )
	{
		Help(programName);
		BRIEF_MSG("\nError: When specifying a molecule file, must also specify an trajectory file.");
		return EXIT_FAILURE;
	}

	if ( (options.flags & Flags::SIZE_HIST) && (options.ofPrefix == NULL) )
	{
		Help(programName);
		BRIEF_MSG("\nError: Must specify a prefix for the output file.");
		return EXIT_FAILURE;
	}
	return EXIT_SUCCESS;
}

void PrintCalculationSummary(const CommandLineOptions &options)
{
	const unsigned int flags = options.flags;
	VERBOSE_MSG("\t--- Calculations ---");
	if ( flags & Flags::LIFETIME )     VERBOSE_MSG("\tHydrogen bond lifetime correlations");
	if ( flags & Flags::SIZE_HIST)     VERBOSE_MSG("\tChain lengths in each frame");
	if ( flags & Flags::NEIGHBOR_HIST) VERBOSE_MSG("\t- Consolidated chain lengths");
	if ( flags & Flags::LENGTHS)       VERBOSE_MSG("\tHydrogen - Acceptor distances");
	if ( flags & Flags::ANGLES)        VERBOSE_MSG("\tHydrogen bond angles");
	if ( flags & Flags::LIST)          VERBOSE_MSG("\tHydrogen bond list");
	if ( flags & Flags::FREEVOLUME)    VERBOSE_MSG("\tFree Volume Measurement");
	VERBOSE_MSG("\t--------------------\n");
}
