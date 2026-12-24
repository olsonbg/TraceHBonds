/**
 * \file
 * \author Brian G. Olson
 * \date   01 May 2015
 * \brief Determine number of CPUs
 **/
#ifndef _cpu_h
#define _cpu_h

/**
 * Select the worker count. Linux uses the first positive value of
 * SLURM_CPUS_PER_TASK and SLURM_CPUS_ON_NODE, then tries the affinity
 * mask and online CPU count, falling back to one. Keep these inputs
 * stable during the lifetime of WorkerPool.
 *
 * \returns Number of CPUs.
 */
unsigned int NumberOfCPUs();
#endif // _cpu_h
