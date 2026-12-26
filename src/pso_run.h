#ifndef PSO_RUN_H
#define PSO_RUN_H

#include "main.h"

typedef struct {
	Mol* guess_geoms;
	int swarm_size;
	int max_iter;
	int eliten;
	unsigned int seed;
	double x_pert_scalar;
	double v_pert_scalar;
	double g_conv_thresh;
} PSO_Parameters;

typedef struct {
	double* v;
	double* x;
	double* g;
	double* e;
	double* g_norm_sq;
	double* f;

	double* tminus_v;
	double* tminus_x;
	double* tminus_g;
	double* tminus_e;
	double* tminus_g_norm_sq;
	double* tminus_f;

	double* pb_v;
	double* pb_x;
	double* pb_g;
	double* pb_e;
	double* pb_g_norm_sq;
	double* pb_f;

	double* tminus_pb_v;
	double* tminus_pb_x;
	double* tminus_pb_g;
	double* tminus_pb_e;
	double* tminus_pb_g_norm_sq;
	double* tminus_pb_f;
} Swarm;

typedef struct {
	double* 		H;
	double* 		H_eigval;
	double* 		H_eigvec;
	double* 		IT_eigval;
	double* 		IT_eigvec;
	long long int* 	internal_dim;

	double* 		tminus_H;
	double* 		tminus_H_eigval;
	double* 		tminus_H_eigvec;
	double* 		tminus_IT_eigval;
	double* 		tminus_IT_eigvec;
	long long int* 	tminus_internal_dim;

	double* 		pb_H;
	double* 		pb_H_eigval;
	double* 		pb_H_eigvec;
	double* 		pb_IT_eigval;
	double* 		pb_IT_eigvec;
	long long int* 	pb_internal_dim;

	double* 		tminus_pb_H;
	double* 		tminus_pb_H_eigval;
	double* 		tminus_pb_H_eigvec;
	double* 		tminus_pb_IT_eigval;
	double* 		tminus_pb_IT_eigvec;
	long long int* 	tminus_pb_internal_dim;
} SwarmProperties;

typedef struct {
	// general
	double* particle_com;	// dim

	// vibana prereq
	double* H_mwc; 			// dim * dim
	double* D;				// dim * dim
	double* H_DT_int;		// dim * intn but overalloc to dim * dim
	double* H_int;			// intn * intn but overalloc to (dim - 5) * (dim - 5)
	double* rot_vec;		// 3 * dim
	double* v;				// (extn + dim) * dim but overalloc to (6 + dim) * dim

	// prfo calc
	double* g_mwc; 			// dim
	double* f;				// dim
	double* k_mode_m;		// ldk * ldk but overalloc to (saddlen = 2 + 1) * (saddlen = 2 + 1) for max saddle index = 2
	double* i_mode_m;		// ldi * ldi but overalloc to d * d where d = dim - 5 - (saddlen = 2) + 1
	double* prfo_step_int;	// intn but overalloc to dim - 5
	double* prfo_step;		// dim
} Scratch;

typedef struct {
	// dissociation check
	int* adj_m;				// atomn * atomn
	int* discovered;		// atomn
} IntScratch;

void pso_run(PSO_Parameters params);

#endif
