#ifndef PSO_RUN_H
#define PSO_RUN_H

#include "main.h"

#define S(member) (&(swarm)->member)
#define P(member) (&(swarm_props)->member)
#define R(member) ((thread_scratch)->member)

typedef enum {
	DRING = 0,
	RING = 1
} Topology;

typedef struct {
	Mol* guess_geoms;
	int swarm_size;
	int max_iter;
	int eliten;
	unsigned long long int seed;
	double x_pert_scalar;
	double v_pert_scalar;
	double g_conv_thresh;
	int keep_guess;
	int dimensionless;
	Topology graph_top;
	int neigh_count;
} PSO_Parameters;

typedef struct {
	double* v;
	double* x;
	double* g;
	double* e;
	double* g_norm_sq;
	double* f;

	double* tm_v;
	double* tm_x;
	double* tm_g;
	double* tm_e;
	double* tm_g_norm_sq;
	double* tm_f;

	double* pb_v;
	double* pb_x;
	double* pb_g;
	double* pb_e;
	double* pb_g_norm_sq;
	double* pb_f;

	double* tm_pb_v;
	double* tm_pb_x;
	double* tm_pb_g;
	double* tm_pb_e;
	double* tm_pb_g_norm_sq;
	double* tm_pb_f;
} Swarm;

typedef struct {
	double* 		H;
	double* 		H_eigval;
	double* 		H_eigvec;
	double* 		IT_eigval;
	double* 		IT_eigvec;
	long long int* 	intn;

	double* 		tm_H;
	double* 		tm_H_eigval;
	double* 		tm_H_eigvec;
	double* 		tm_IT_eigval;
	double* 		tm_IT_eigvec;
	long long int* 	tm_intn;

	double* 		pb_H;
	double* 		pb_H_eigval;
	double* 		pb_H_eigvec;
	double* 		pb_IT_eigval;
	double* 		pb_IT_eigvec;
	long long int* 	pb_intn;

	double* 		tm_pb_H;
	double* 		tm_pb_H_eigval;
	double* 		tm_pb_H_eigvec;
	double* 		tm_pb_IT_eigval;
	double* 		tm_pb_IT_eigvec;
	long long int* 	tm_pb_intn;
} SwarmProperties;

typedef struct {
	// general
	double* com;	// dim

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
