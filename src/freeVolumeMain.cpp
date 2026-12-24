/** @file
 * @brief FreeVolume entry point for CommandLineMode::FreeVolume.
 */
#include "CommandLine.h"

/** Forward the process arguments to RunCommandLine() and return its exit status. */
int main(int argc, char *argv[])
{
	return RunCommandLine(argc, argv, CommandLineMode::FreeVolume);
}
