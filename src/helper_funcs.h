#ifndef HELPER_FUNCS_H
#define HELPER_FUNCS_H

#include <stdlib.h>
#include "pso_run.h"
#include "core_funcs.h"

void swarm_alloc(
	const int swarm_size,
	const int dim,
	const size_t swarm_mem,
	const size_t swarm_props_mem,
	Swarm** swarm_out,
	SwarmProperties** swarm_props_out
);

void kabsch_alloc(const int swarm_size, const int dim, Kabsch_Arrays** kabsch_block_out);

void scratch_alloc(int swarm_size, int dim, int atomn, Scratch** scratch_out, IntScratch** int_scratch_out);

void update_particle_pb(
	const int dim,
	const int p,
	const size_t particle_size,
	Swarm* swarm,
	SwarmProperties* swarm_props
);

void restore_particle(
	const int dim,
	const int p,
	const size_t particle_size,
	Swarm* swarm,
	SwarmProperties* swarm_props
);

#endif
