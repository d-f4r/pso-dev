#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "pso_run.h"
#include "core_funcs.h"

// void swarm_alloc(
// 	const int swarm_size,
// 	const int dim,
// 	const size_t swarm_mem,
// 	const size_t swarm_props_mem,
// 	Swarm** swarm_out,
// 	SwarmProperties** swarm_props_out
// ) {
//
// 	// alloc swarm
// 	size_t per_particle_mem = (10 * dim + 6) * sizeof(double);
// 	size_t block_size = sizeof(Swarm) + swarm_size * per_particle_mem;
// 	Swarm* swarm = calloc(1, block_size);
// 	if (!swarm) exit(1);
//
// 	double* mem = (double*) (swarm + 1);
// 	swarm->x						= mem; mem += swarm_size * dim;
// 	swarm->v						= mem; mem += swarm_size * dim;
// 	swarm->g						= mem; mem += swarm_size * dim;
// 	swarm->pb_x						= mem; mem += swarm_size * dim;
// 	swarm->pb_g						= mem; mem += swarm_size * dim;
// 	swarm->pb_e						= mem; mem += swarm_size;
// 	swarm->pb_f						= mem; mem += swarm_size;
// 	swarm->pb_g_norm_sq				= mem; mem += swarm_size;
//
// 	swarm->tminus_x					= mem; mem += swarm_size * dim;
// 	swarm->tminus_v					= mem; mem += swarm_size * dim;
// 	swarm->tminus_g					= mem; mem += swarm_size * dim;
// 	swarm->tminus_pb_x				= mem; mem += swarm_size * dim;
// 	swarm->tminus_pb_g				= mem; mem += swarm_size * dim;
// 	swarm->tminus_pb_e				= mem; mem += swarm_size;
// 	swarm->tminus_pb_f				= mem; mem += swarm_size;
// 	swarm->tminus_pb_g_norm_sq		= mem; mem += swarm_size;
//
// 	*swarm_out = swarm;
//
// 	// alloc swarm properties
// 	per_particle_mem = (6 * dim * dim + 3 * dim + 18) * sizeof(double) + 2 * sizeof(int);
// 	block_size = sizeof(SwarmProperties) + swarm_size * per_particle_mem;
// 	SwarmProperties* swarm_props = calloc(1, block_size);
// 	if (!swarm_props) exit(1);
//
// 	mem = (double*) (swarm_props + 1);
// 	swarm_props->H						= mem; mem += swarm_size * dim * dim;
// 	swarm_props->H_eigval				= mem; mem += swarm_size * dim;
// 	swarm_props->H_eigvec				= mem; mem += swarm_size * dim * dim;
// 	swarm_props->IT_eigval				= mem; mem += swarm_size * 3;
// 	swarm_props->IT_eigvec				= mem; mem += swarm_size * 9;
// 	swarm_props->pb_H					= mem; mem += swarm_size * dim * dim;
// 	swarm_props->pb_H_eigval			= mem; mem += swarm_size * dim;
// 	swarm_props->pb_H_eigvec			= mem; mem += swarm_size * dim * dim;
// 	swarm_props->pb_IT_eigval			= mem; mem += swarm_size * 3;
// 	swarm_props->tminus_pb_H			= mem; mem += swarm_size * dim * dim;
// 	swarm_props->tminus_pb_H_eigval		= mem; mem += swarm_size * dim;
// 	swarm_props->tminus_pb_H_eigvec		= mem; mem += swarm_size * dim * dim;
// 	swarm_props->tminus_pb_IT_eigval	= mem; mem += swarm_size * 3;
//
// 	int* imem = (int*) mem;
// 	swarm_props->internal_dim 			= imem; imem += swarm_size;
// 	swarm_props->pb_internal_dim 		= imem; imem += swarm_size;
//
// 	*swarm_props_out = swarm_props;
//
// 	// alloc the mem kabsch needs for each particle
// 	per_particle_mem = (48 + dim) * sizeof(double);
// 	block_size = swarm_size * (sizeof(Kabsch_Arrays) + per_particle_mem);
// 	Kabsch_Arrays* kabsch_block = calloc(1, block_size);
// 	if (!kabsch_block) exit(1);
//
// 	mem = (double*)(kabsch_block + swarm_size);
// 	for (int p = 0; p < swarm_size; p++) {
// 		Kabsch_Arrays* kabsch_arr = &kabsch_block[p];
// 		kabsch_arr->h		= mem; mem += 9;
// 		kabsch_arr->s		= mem; mem += 3;
// 		kabsch_arr->u		= mem; mem += 9;
// 		kabsch_arr->vt		= mem; mem += 9;
// 		kabsch_arr->r		= mem; mem += 9;
// 		kabsch_arr->rotated	= mem; mem += dim;
// 		kabsch_arr->i		= mem; mem += 9;
// 	}
//
// 	*kabsch_block_out = kabsch_block;
// }

void swarm_alloc(
	const int swarm_size,
	const int dim,
	const size_t swarm_mem,
	const size_t swarm_props_mem,
	Swarm** swarm_out,
	SwarmProperties** swarm_props_out
) {
	// there are 4 blocks in the swarm struct each of the same memory size
	size_t block_size = sizeof(Swarm) + swarm_mem;

	// ---[ alloc swarm ]-------------------------------------------
	Swarm* swarm = calloc(1, block_size);
	if (!swarm) exit(1);

	double* mem = (double*) (swarm + 1);
	swarm->v						= mem; mem += swarm_size * dim;
	swarm->x						= mem; mem += swarm_size * dim;
	swarm->g						= mem; mem += swarm_size * dim;
	swarm->e						= mem; mem += swarm_size;
	swarm->g_norm_sq				= mem; mem += swarm_size;
	swarm->f						= mem; mem += swarm_size;
	// -------------------------------------------------------------

	// ---[ alloc prev iter swarm ]---------------------------------
	swarm->tminus_v						= mem; mem += swarm_size * dim;
	swarm->tminus_x						= mem; mem += swarm_size * dim;
	swarm->tminus_g						= mem; mem += swarm_size * dim;
	swarm->tminus_e						= mem; mem += swarm_size;
	swarm->tminus_g_norm_sq				= mem; mem += swarm_size;
	swarm->tminus_f						= mem; mem += swarm_size;
	// -------------------------------------------------------------

	// ---[ alloc pb swarm ]----------------------------------------
	swarm->pb_v						= mem; mem += swarm_size * dim;
	swarm->pb_x						= mem; mem += swarm_size * dim;
	swarm->pb_g						= mem; mem += swarm_size * dim;
	swarm->pb_e						= mem; mem += swarm_size;
	swarm->pb_g_norm_sq				= mem; mem += swarm_size;
	swarm->pb_f						= mem; mem += swarm_size;
	// -------------------------------------------------------------

	// ---[ alloc prev iter pb swarm ]------------------------------
	swarm->tminus_pb_v						= mem; mem += swarm_size * dim;
	swarm->tminus_pb_x						= mem; mem += swarm_size * dim;
	swarm->tminus_pb_g						= mem; mem += swarm_size * dim;
	swarm->tminus_pb_e						= mem; mem += swarm_size;
	swarm->tminus_pb_g_norm_sq				= mem; mem += swarm_size;
	swarm->tminus_pb_f						= mem; mem += swarm_size;
	// -------------------------------------------------------------

	*swarm_out = swarm;

	// there are 4 blocks in the swarm props struct each of the same memory size
	block_size = sizeof(SwarmProperties) + swarm_props_mem;

	// ---[ alloc swarm properties ]--------------------------------
	SwarmProperties* swarm_props = calloc(1, block_size);
	if (!swarm_props) exit(1);

	mem = (double*) (swarm_props + 1);
	swarm_props->H						= mem; mem += swarm_size * dim * dim;
	swarm_props->H_eigval				= mem; mem += swarm_size * dim;
	swarm_props->H_eigvec				= mem; mem += swarm_size * dim * dim;
	swarm_props->IT_eigval				= mem; mem += swarm_size * 3;
	swarm_props->IT_eigvec				= mem; mem += swarm_size * 9;
	long long int* imem = (long long int*) mem;
	swarm_props->internal_dim 			= imem; imem += swarm_size;

	*swarm_props_out = swarm_props;
	// -------------------------------------------------------------

	// ---[ alloc prev iter swarm properties ]----------------------
	mem = (double*) imem;
	swarm_props->tminus_H					= mem; mem += swarm_size * dim * dim;
	swarm_props->tminus_H_eigval			= mem; mem += swarm_size * dim;
	swarm_props->tminus_H_eigvec			= mem; mem += swarm_size * dim * dim;
	swarm_props->tminus_IT_eigval			= mem; mem += swarm_size * 3;
	swarm_props->tminus_IT_eigvec			= mem; mem += swarm_size * 9;
	imem = (long long int*) mem;
	swarm_props->tminus_internal_dim 		= imem; imem += swarm_size;
	// -------------------------------------------------------------

	// ---[ alloc pb swarm properties ]-----------------------------
	mem = (double*) imem;
	swarm_props->pb_H					= mem; mem += swarm_size * dim * dim;
	swarm_props->pb_H_eigval			= mem; mem += swarm_size * dim;
	swarm_props->pb_H_eigvec			= mem; mem += swarm_size * dim * dim;
	swarm_props->pb_IT_eigval			= mem; mem += swarm_size * 3;
	swarm_props->pb_IT_eigvec			= mem; mem += swarm_size * 9;
	imem = (long long int*) mem;
	swarm_props->pb_internal_dim 		= imem; imem += swarm_size;
	// -------------------------------------------------------------

	// ---[ alloc prev iter pb swarm properties ]-------------------
	mem = (double*) imem;
	swarm_props->tminus_pb_H					= mem; mem += swarm_size * dim * dim;
	swarm_props->tminus_pb_H_eigval				= mem; mem += swarm_size * dim;
	swarm_props->tminus_pb_H_eigvec				= mem; mem += swarm_size * dim * dim;
	swarm_props->tminus_pb_IT_eigval			= mem; mem += swarm_size * 3;
	swarm_props->tminus_pb_IT_eigvec			= mem; mem += swarm_size * 9;
	imem = (long long int*) mem;
	swarm_props->tminus_pb_internal_dim 		= imem; imem += swarm_size;
	// -------------------------------------------------------------

	*swarm_props_out = swarm_props;
}

void kabsch_alloc(
	const int swarm_size,
	const int dim,
	Kabsch_Arrays** kabsch_block_out
) {
	// alloc the mem kabsch needs for each particle
	size_t per_particle_mem = (48 + dim) * sizeof(double);
	size_t block_size = swarm_size * (sizeof(Kabsch_Arrays) + per_particle_mem);
	Kabsch_Arrays* kabsch_block = calloc(1, block_size);
	if (!kabsch_block) exit(1);

	double* mem = (double*)(kabsch_block + swarm_size);
	for (int p = 0; p < swarm_size; p++) {
		Kabsch_Arrays* kabsch_arr = &kabsch_block[p];
		kabsch_arr->h		= mem; mem += 9;
		kabsch_arr->s		= mem; mem += 3;
		kabsch_arr->u		= mem; mem += 9;
		kabsch_arr->vt		= mem; mem += 9;
		kabsch_arr->r		= mem; mem += 9;
		kabsch_arr->rotated	= mem; mem += dim;
		kabsch_arr->i		= mem; mem += 9;
	}

	*kabsch_block_out = kabsch_block;
}

void scratch_alloc(int swarm_size, int dim, int atomn, Scratch** scratch_out, IntScratch** int_scratch_out) {
	int max_threads = omp_get_max_threads();

	size_t general_mem = dim * sizeof(double);
	size_t vibana_mem = (3 * dim * dim + (dim - 5) * (dim - 5) + 3 * dim + (6 + dim) * dim) * sizeof(double);
	size_t prfo_mem = (2 * dim + 9 + (dim - 5 - 2 + 1) * (dim - 5 - 2 + 1) + dim - 5 + dim) * sizeof(double);
	size_t block_size = max_threads * (sizeof(Scratch) + general_mem + vibana_mem + prfo_mem);
	Scratch* scratch = malloc(block_size);
	if (!scratch) exit(1);

	double* mem = (double*) (scratch + max_threads);
	for (int t = 0; t < max_threads; t++) {
		Scratch* thread_scratch = &scratch[t];
		thread_scratch->particle_com = mem; 	mem += dim;

		thread_scratch->H_mwc = mem; 			mem += dim * dim;
		thread_scratch->D = mem; 				mem += dim * dim;
		thread_scratch->H_DT_int = mem; 		mem += dim * dim;
		thread_scratch->H_int = mem; 			mem += (dim - 5) * (dim - 5);
		thread_scratch->rot_vec = mem; 			mem += 3 * dim;
		thread_scratch->v = mem; 				mem += (6 + dim) * dim;

		thread_scratch->g_mwc = mem; 			mem += dim;
		thread_scratch->f = mem;	 			mem += dim;
		thread_scratch->k_mode_m = mem;			mem += 3 * 3;
		thread_scratch->i_mode_m = mem;			mem += (dim - 5 - 2 + 1) * (dim - 5 - 2 + 1);
		thread_scratch->prfo_step_int = mem;	mem += dim - 5;
		thread_scratch->prfo_step = mem;		mem += dim;
	}

	*scratch_out = scratch;



	size_t diss_mem = (atomn * atomn + atomn) * sizeof(int);
	block_size = max_threads * (sizeof(IntScratch) + diss_mem);
	IntScratch* iscratch = malloc(block_size);
	if (!iscratch) exit(1);

	int* imem = (int*) (iscratch + max_threads);
	for (int t = 0; t < max_threads; t++) {
		IntScratch* thread_iscratch = &iscratch[t];
		thread_iscratch->adj_m = imem; 			imem += atomn * atomn;
		thread_iscratch->discovered = imem; 	imem += atomn;
	}

	*int_scratch_out = iscratch;
}

void update_particle_pb(
	const int dim,
	const int p,
	const size_t particle_size,
	Swarm* swarm,
	SwarmProperties* swarm_props
) {
	// copy the particles values into its pbest
	int idx1 = dim * p;
	int idx2 = dim * dim * p;

	size_t big_size = dim * particle_size;

	memcpy(&swarm->pb_v[idx1], &swarm->v[idx1], particle_size);
	memcpy(&swarm->pb_x[idx1], &swarm->x[idx1], particle_size);
	memcpy(&swarm->pb_g[idx1], &swarm->g[idx1], particle_size);
	swarm->pb_e[p] = swarm->e[p];
	swarm->pb_g_norm_sq[p] = swarm->g_norm_sq[p];
	swarm->pb_f[p] = swarm->f[p];

	memcpy(&swarm_props->pb_H[idx2], &swarm_props->H[idx2], big_size);
	memcpy(&swarm_props->pb_H_eigval[idx1], &swarm_props->H_eigval[idx1], particle_size);
	memcpy(&swarm_props->pb_H_eigvec[idx2], &swarm_props->H_eigvec[idx2], big_size);
	memcpy(&swarm_props->pb_IT_eigval[3 * p], &swarm_props->IT_eigval[3 * p], 3 * sizeof(double));
	memcpy(&swarm_props->pb_IT_eigvec[9 * p], &swarm_props->IT_eigvec[9 * p], 9 * sizeof(double));
	swarm_props->pb_internal_dim[p] = swarm_props->internal_dim[p];
}

void restore_particle(
	const int dim,
	const int p,
	const size_t particle_size,
	Swarm* swarm,
	SwarmProperties* swarm_props
) {
	// copy the particles values into its pbest
	int idx1 = dim * p;
	int idx2 = dim * dim * p;

	size_t big_size = dim * particle_size;

	memcpy(&swarm->v[idx1], &swarm->tminus_v[idx1], particle_size);
	memcpy(&swarm->x[idx1], &swarm->tminus_x[idx1], particle_size);
	memcpy(&swarm->g[idx1], &swarm->tminus_g[idx1], particle_size);
	swarm->e[p] = swarm->e[p];
	swarm->g_norm_sq[p] = swarm->tminus_g_norm_sq[p];
	swarm->f[p] = swarm->tminus_f[p];

	memcpy(&swarm_props->H[idx2], &swarm_props->tminus_H[idx2], big_size);
	memcpy(&swarm_props->H_eigval[idx1], &swarm_props->tminus_H_eigval[idx1], particle_size);
	memcpy(&swarm_props->H_eigvec[idx2], &swarm_props->tminus_H_eigvec[idx2], big_size);
	memcpy(&swarm_props->IT_eigval[3 * p], &swarm_props->tminus_IT_eigval[3 * p], 3 * sizeof(double));
	memcpy(&swarm_props->IT_eigvec[9 * p], &swarm_props->tminus_IT_eigvec[9 * p], 9 * sizeof(double));
	swarm_props->pb_internal_dim[p] = swarm_props->tminus_internal_dim[p];
}
