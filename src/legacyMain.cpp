/** @file
 * @brief TraceHBondsLegacy entry point for CommandLineMode::Combined.
 */
#include "CommandLine.h"

/** Forward the process arguments to RunCommandLine() and return its exit status. */
int main(int argc, char *argv[])
{
	return RunCommandLine(argc, argv, CommandLineMode::Combined);
}
