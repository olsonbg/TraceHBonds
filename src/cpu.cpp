/** @file
 * @brief Worker count selection for the host.
 */
#include "cpu.h"

#ifdef _WIN32
#include <windows.h>
#else
#include <cstdlib>
#include <sched.h>
#include <unistd.h>
#endif

/// Return the Linux worker count using the priority documented by NumberOfCPUs().
unsigned int get_slurm_cores() {
	// Check SLURM environment variables
	if (const char* env_cpus_per_task = std::getenv("SLURM_CPUS_PER_TASK")) {
		int cores = std::atoi(env_cpus_per_task);

		if (cores > 0)
			return static_cast<unsigned int>(cores);
	}
	if (const char* env_cpus_on_node = std::getenv("SLURM_CPUS_ON_NODE")) {
		int cores = std::atoi(env_cpus_on_node);

		if (cores > 0)
			return static_cast<unsigned int>(cores);
	}

	// Fallback to Linux cgroup affinity mask
	cpu_set_t cs;
	CPU_ZERO(&cs);
	if (sched_getaffinity(0, sizeof(cs), &cs) == 0) {
		return static_cast<unsigned int>(CPU_COUNT(&cs));
	}

	// fallback to physical hardware count
	long sysconf_cores = sysconf( _SC_NPROCESSORS_ONLN );
	if (sysconf_cores > 0) {
		return static_cast<unsigned int>(sysconf_cores);
	}

	// absolute fallback
	return 1;
}

unsigned int NumberOfCPUs()
{
#ifdef WIN32
	SYSTEM_INFO sysinfo;
	GetSystemInfo(&sysinfo);
	return sysinfo.dwNumberOfProcessors;
#elif __linux
	// return sysconf( _SC_NPROCESSORS_ONLN );
	return get_slurm_cores();
#else
#error "OS not supported!"
	return 0;
#endif // WIN32, __linux
}

