/** @file
 * @brief Parse command-line options and start the selected calculation.
 */
#include <cerrno>
#include <climits>
#include <cstring>
#include <cmath>
#include <cstdlib>
#include "FilenameArgument.h"
#include "CommandLine.h"
#include "ReadCarMdf.h"
#include "FreeVolumeJson.h"
#include "help.h"
#include "WorkerThreads.h"

static constexpr int ProbeRadiusOption = 256;
static constexpr int MaxSamplesOption = 257;
static constexpr int AtomRadiiOption = 258;
static constexpr int PocketsOption = 259;
static constexpr int CellStoppingOption = 260;
static constexpr int MoleculeIdsOption = 261;
static constexpr int MoleculeBondsOption = 262;
static constexpr int FramesOption = 263;
static constexpr int OverwriteOption = 265;
static constexpr int JsonFileOption = 264;
static constexpr unsigned int DefaultMaxSamples = 10000000;

static bool FreeVolumeOption(int c, const option *entry)
{
	if (c == 0)
		return entry->val == 0 || entry->val == (int)Flags::VERBOSE ||
		       entry->val == (int)Flags::FREEVOLUME;
	return c == OverwriteOption || c == JsonFileOption || c == FramesOption || c == MoleculeIdsOption || c == MoleculeBondsOption ||
	       c == ProbeRadiusOption || c == MaxSamplesOption || c == AtomRadiiOption ||
	       c == PocketsOption || c == CellStoppingOption ||
	       c == 'i' || c == 'm' || c == 't' || c == 'h' || c == '?';
}

static bool ParseCutoff(int option, const char *text, double &cutoff)
{
	char *end;
	errno = 0;
	const double value = std::strtod(text, &end);
	const bool distance = option == 'r';
	if (errno == ERANGE || end == text || *end || !std::isfinite(value) ||
	    (distance ? value <= 0 : value < 0 || value >= 180))
	{
		std::cerr << "Invalid -" << char(option) << " value '" << text << "'. "
		          << (distance ? "Expected a finite positive distance in angstroms.\n"
		                       : "Expected a finite angle in degrees (0 <= angle < 180).\n");
		return false;
	}
	cutoff = value;
	return true;
}

int ParseCommandLine(int argc, char *argv[], CommandLineOptions &options, CommandLineMode mode)
{
	bool framesSpecified = false;
	if (mode == CommandLineMode::FreeVolume)
	{
		options.volume.maxSamples = DefaultMaxSamples;
		options.volume.analyzePockets = false;
	}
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
		mode == CommandLineMode::FreeVolume
		    ? option{"json", required_argument, nullptr, JsonFileOption}
		    : option{"json", no_argument, &flag[7], (int)Flags::JSON},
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
		{mode == CommandLineMode::Combined ? nullptr : "use-molecule-ids",
		 no_argument, nullptr, MoleculeIdsOption},
		{mode == CommandLineMode::Combined ? nullptr : "molecules-from-bonds",
		 no_argument, nullptr, MoleculeBondsOption},
		{"overwrite", no_argument, nullptr, OverwriteOption},
		{"frames", required_argument, nullptr, FramesOption},
		// Preserve existing abbreviations for --freevolume.
		{"fr", no_argument, &flag[12], (int)Flags::FREEVOLUME},
		{"f", no_argument, &flag[12], (int)Flags::FREEVOLUME},
		// Exact aliases keep v3.0.0 prefixes unambiguous alongside
		// --molecules-from-bonds. Its README used --molecule.
		{"molecule", required_argument, nullptr, 'm'},
		{"molecul",  required_argument, nullptr, 'm'},
		{"molecu",   required_argument, nullptr, 'm'},
		{"molec",    required_argument, nullptr, 'm'},
		{"mole",     required_argument, nullptr, 'm'},
		{"mol",      required_argument, nullptr, 'm'},
		{"mo",       required_argument, nullptr, 'm'},
		// Keep the other parsers' option names and abbreviations unchanged.
		// FreeVolume already had an ambiguous --m because of --max-samples.
		{mode == CommandLineMode::HydrogenBonds ? "m" : "probe-radius",
		 required_argument, nullptr, mode == CommandLineMode::HydrogenBonds ? 'm' : ProbeRadiusOption},
		{mode == CommandLineMode::FreeVolume ? "max-samples" : nullptr,
		 required_argument, nullptr, MaxSamplesOption},
		{"atom-radii", required_argument, nullptr, AtomRadiiOption},
		{"analyze-pockets", no_argument, nullptr, PocketsOption},
		{"cell-stopping", required_argument, nullptr, CellStoppingOption},
		{0, 0, 0, 0}
	};

	MoleculeSourceChoice sources;
	const char *shortOptions = "i:t:m:p:s:f:l:b:r:a:H:A:h";
	int c;
	while(1)
	{
		/* getopt_long stores the option index here. */
		int option_index = -1;

		c = getopt_long (argc, argv, shortOptions,
		                 long_options, &option_index);

		/* Detect the end of the options. */
		if (c == -1)
			break;

		if (mode == CommandLineMode::HydrogenBonds && c == 0 &&
		    long_options[option_index].val == (int)Flags::FREEVOLUME)
		{
			std::cerr << "TraceHBonds does not support --freevolume. Use FreeVolume instead.\n";
			return EXIT_FAILURE;
		}

		if (mode == CommandLineMode::FreeVolume &&
		    !FreeVolumeOption(c, option_index < 0 ? nullptr : &long_options[option_index]))
		{
			std::cerr << "FreeVolume does not support ";
			if (option_index >= 0)
				std::cerr << "--" << long_options[option_index].name;
			else
				std::cerr << "-" << (char)c;
			std::cerr << ". For hydrogen-bond options use TraceHBonds.\n";
			return EXIT_FAILURE;
		}

		if (mode != CommandLineMode::Combined &&
		    (c == 'i' || c == 't' || c == 'm' || c == 'p' || c == 's' ||
		     c == JsonFileOption || c == AtomRadiiOption) &&
		    MissingFilename(argv, shortOptions, long_options))
			return EXIT_FAILURE;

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
			case OverwriteOption:
				if (std::strcmp(argv[optind - 1], "--overwrite") != 0)
				{
					std::cerr << "Spell --overwrite in full to authorize replacement.\n";
					return EXIT_FAILURE;
				}
				options.overwrite = true;
				break;
			case JsonFileOption:
				if (options.jsonFile || !*optarg)
				{
					std::cerr << "Specify exactly one nonempty --json FILE.\n";
					return EXIT_FAILURE;
				}
				options.jsonFile = optarg;
				break;
			case FramesOption:
				if (framesSpecified || !options.selection.parse(optarg))
				{
					std::cerr << "Specify --frames once with all or positive frame numbers "
					             "and ascending ranges (e.g. 1,3-8:2).\n";
					return EXIT_FAILURE;
				}
				framesSpecified = true;
				break;
			case CellStoppingOption:
				if (std::strcmp(optarg, "confidence") == 0)
					options.volume.cellConfidence = true;
				else if (std::strcmp(optarg, "legacy") == 0)
					options.volume.cellConfidence = false;
				else
				{
					std::cerr << "--cell-stopping requires legacy or confidence.\n";
					return EXIT_FAILURE;
				}
				break;
			case PocketsOption:
				options.volume.analyzePockets = true;
				break;
			case AtomRadiiOption:
				if (options.atomRadiiFile || !*optarg)
				{
					std::cerr << "Specify exactly one nonempty --atom-radii FILE.\n";
					return EXIT_FAILURE;
				}
				options.atomRadiiFile = optarg;
				break;
			case ProbeRadiusOption:
			{
				char *end;
				errno = 0;
				double radius = std::strtod(optarg, &end);
				if (errno == ERANGE || end == optarg || *end != '\0' ||
				    !std::isfinite(radius) || radius <= 0)
				{
					std::cerr << "--probe-radius requires a finite positive radius in angstroms.\n";
					return EXIT_FAILURE;
				}
				options.volume.probeRadius = radius;
				break;
			}
			case MaxSamplesOption:
			{
				errno = 0;
				unsigned long count = std::strtoul(optarg, nullptr, 10);
				if (errno == ERANGE || !count || count > INT_MAX ||
				    optarg[std::strspn(optarg, "0123456789")] != '\0')
				{
					std::cerr << "--max-samples requires an integer from 1 to " << INT_MAX << ".\n";
					return EXIT_FAILURE;
				}
				options.volume.maxSamples = static_cast<unsigned int>(count);
				break;
			}
			case 'i':
				options.fileData = optarg;
				break;
			case 't':
				options.fileTrj = optarg;
				break;
			case MoleculeBondsOption:
				sources.addBonds();
				break;
			case MoleculeIdsOption:
				sources.addDataIds();
				break;
			case 'm':
				if (mode == CommandLineMode::Combined)
					options.moleculeSource.file = optarg;
				else if (!sources.addRanges(optarg))
				{
					std::cerr << "Specify only one nonempty --molecules FILE.\n";
					return EXIT_FAILURE;
				}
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
			case 'a':
			{
				double &cutoff = c == 'r' ? options.rCutoff : options.angleCutoff;
				if (mode == CommandLineMode::Combined)
					cutoff = atof(optarg);
				else if (!ParseCutoff(c, optarg, cutoff))
					return EXIT_FAILURE;
				break;
			}
			case 'H':
				options.match.Hydrogens.push_back(optarg);
				break;
			case 'A':
				options.match.Acceptors.push_back(optarg);
				break;
			case 'h':
			case '?':
			default:
				if (mode == CommandLineMode::FreeVolume)
					FreeVolumeHelp(DefaultMaxSamples);
				else
					Help(argv[0], mode == CommandLineMode::HydrogenBonds);
				return(1);
		}
	}

	if (mode == CommandLineMode::HydrogenBonds && optind != argc)
	{
		std::cerr << "Unexpected argument '" << argv[optind] << "'. TraceHBonds takes no positional arguments.\n";
		if (framesSpecified)
			std::cerr << "Use a comma-separated selection such as --frames 2,5.\n";
		return EXIT_FAILURE;
	}
	if (mode == CommandLineMode::Combined)
		options.moleculeSource.kind = LammpsMoleculeSource::LegacyRanges;
	else if ((options.fileTrj || !sources.empty()) &&
	         (!options.fileTrj || !sources.resolve(options.moleculeSource)))
	{
		std::cerr << "LAMMPS requires --trajectory FILE and exactly one of "
		             "--molecules FILE, --use-molecule-ids or --molecules-from-bonds.\n";
		if (mode == CommandLineMode::FreeVolume)
			FreeVolumeHelp(DefaultMaxSamples);
		return EXIT_FAILURE;
	}

	if (mode == CommandLineMode::FreeVolume)
	{
		if (!options.fileData || !options.fileTrj || optind != argc)
		{
			std::cerr << "FreeVolume requires LAMMPS input (-i), a molecule source "
			             "and trajectory (-t) with no positional arguments.\n";
			FreeVolumeHelp(DefaultMaxSamples);
			return EXIT_FAILURE;
		}
		if (!options.atomRadiiFile)
		{
			std::cerr << "FreeVolume requires --atom-radii FILE.\n";
			return EXIT_FAILURE;
		}
		if (options.volume.probeRadius < 0.1 || options.volume.probeRadius > 3.0)
			std::cerr << "Warning: --probe-radius " << options.volume.probeRadius
			          << " is outside the suggested range of 0.1 to 3.0 angstroms.\n";
		options.flags = (unsigned int)Flags::FREEVOLUME;
	}

	for ( unsigned int i=0; i < (unsigned int)Flags::COUNT; i++ ) {
		options.flags |= flag[i];
	}
	return EXIT_SUCCESS;
}

int ValidateCommandLine(char *programName, const CommandLineOptions &options, CommandLineMode mode)
{
	const bool hydrogenOnly = mode == CommandLineMode::HydrogenBonds;
	if (hydrogenOnly && (options.flags & Flags::LIFETIME) && !options.selection.contiguous())
	{
		std::cerr << "--lifetime and --all require contiguous --frames without gaps.\n";
		return EXIT_FAILURE;
	}
	if (hydrogenOnly && !(options.flags & Flags::ALL))
	{
		std::cerr << "Select at least one hydrogen-bond mode: --lifetime, --lengths, "
		             "--angles, --list, --sizehist, --neighborhist or --all.\n";
		return EXIT_FAILURE;
	}

	// Free volume skips hydrogen and acceptor matching even with mixed flags.
	if ( (options.flags & Flags::FREEVOLUME) == 0 )
	{
		if ( options.match.Hydrogens.size() == 0 ) {
			Help(programName, hydrogenOnly);
			BRIEF_MSG("\nError: Must specify at least one type of Hydrogen.");
			return EXIT_FAILURE;
		}
		if ( options.match.Acceptors.size() == 0 ) {
			Help(programName, hydrogenOnly);
			BRIEF_MSG("\nError: Must specify at least one type of Acceptor.");
			return EXIT_FAILURE;
		}
	}

	if ( options.flags & Flags::VERBOSE ) THB_VERBOSE=true;

	if ( (options.fileData == NULL) )
	{
		Help(programName, hydrogenOnly);
		BRIEF_MSG("\nError: Must specify an input file.");
		return EXIT_FAILURE;
	}

	if (mode == CommandLineMode::Combined && options.fileTrj && !options.moleculeSource.file)
	{
		Help(programName, hydrogenOnly);
		BRIEF_MSG("\nError: When specifying a trajectory file, must also specify a molecule file.");
		return EXIT_FAILURE;
	}

	if (mode == CommandLineMode::Combined && options.moleculeSource.file && !options.fileTrj)
	{
		Help(programName, hydrogenOnly);
		BRIEF_MSG("\nError: When specifying a molecule file, must also specify an trajectory file.");
		return EXIT_FAILURE;
	}

	// The legacy defaults are outside both dedicated cutoff ranges.
	if (hydrogenOnly && (options.rCutoff == 0 || options.angleCutoff == 180))
	{
		if (options.rCutoff == 0)
			std::cerr << "Missing -r (--rcutoff). Specify a positive H-A distance in angstroms.\n";
		if (options.angleCutoff == 180)
			std::cerr << "Missing -a (--anglecutoff). Specify a D-H-A angle in degrees (0 <= angle < 180).\n";
		return EXIT_FAILURE;
	}

	if (hydrogenOnly && (!options.ofPrefix || !*options.ofPrefix || !options.ofSuffix || !*options.ofSuffix))
	{
		std::cerr << "TraceHBonds requires a nonempty output prefix (-p) and suffix (-s).\n";
		return EXIT_FAILURE;
	}

	if ( (options.flags & Flags::SIZE_HIST) && (options.ofPrefix == NULL) )
	{
		Help(programName, hydrogenOnly);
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

int RunCommandLine(int argc, char *argv[], CommandLineMode mode)
{
	// Keep --version standalone so getopt_long still accepts --v for --verbose.
	if (argc == 2 && std::strcmp(argv[1], "--version") == 0)
	{
		const char *name = mode == CommandLineMode::Combined ? "TraceHBondsLegacy" :
		                   mode == CommandLineMode::FreeVolume ? "FreeVolume" : "TraceHBonds";
		std::cout << name << " Version " << TraceHBonds_VERSION << "\n";
		return EXIT_SUCCESS;
	}

	CommandLineOptions options;
	int status = ParseCommandLine(argc, argv, options, mode);
	if (status != EXIT_SUCCESS)
		return status;
	status = ValidateCommandLine(argv[0], options, mode);
	if (status != EXIT_SUCCESS)
		return status;
	AtomRadii radii;
	if (mode == CommandLineMode::FreeVolume)
	{
		if (!radii.load(options.atomRadiiFile))
			return EXIT_FAILURE;
	}
	else if (mode == CommandLineMode::Combined && options.fileTrj && (options.flags & Flags::FREEVOLUME))
	{
		// Only the combined legacy entry point supplies the original PIB defaults.
		radii.byType = {{1, 2.0595/2.0}, {2, 2.9816/2.0}, {3, 2.9816/2.0},
		                {4, 2.9816/2.0}, {5, 2.9816/2.0}};
	}
	if (mode == CommandLineMode::HydrogenBonds)
		options.flags = options.flags | Flags::PERIODIC_ANGLES;
	OutputPolicy policy;
	policy.overwrite = options.overwrite;
	if (mode != CommandLineMode::Combined)
	{
		policy.protect(options.fileData);
		policy.protect(options.fileTrj);
		policy.protect(options.moleculeSource.file);
		policy.protect(options.atomRadiiFile);
		if (!options.fileTrj)
			policy.protect(MdfPath(options.fileData).c_str());
		options.volume.output = &policy;
	}
	FreeVolumeJson json;
	if (options.jsonFile)
	{
		if (!json.open(options.jsonFile, policy))
			return EXIT_FAILURE;
		options.volume.json = &json;
	}
	PrintCalculationSummary(options);

#ifdef PTHREADS
	WorkerPool workers(options.flags);
#endif

	status = doArcFile(options.fileData, options.fileTrj, options.moleculeSource,
	                   options.ofPrefix, options.ofSuffix, &options.match,
	                   options.rCutoff, options.angleCutoff, options.NumBins,
	                   options.flags, options.volume, radii, options.selection,
	                   options.volume.output);

	if (mode != CommandLineMode::Combined && !std::cout.flush())
	{
		std::cerr << "Cannot write standard output. Results are incomplete.\n";
		return EXIT_FAILURE;
	}

	if (status == EXIT_SUCCESS && options.jsonFile && !json.publish())
		return EXIT_FAILURE;
	return mode == CommandLineMode::Combined ? EXIT_SUCCESS : status;
}
