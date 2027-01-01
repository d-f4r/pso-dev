#ifndef MAIN_H
#define MAIN_H

typedef struct {
	int atomn;
	int guessn;
	char* types;
	double* coords;
} Mol;

typedef enum {
	DRING = 0,
	RING = 1
} Topology;

typedef enum {
	MIN = 0,
	TS = 1
} OPT;

typedef enum {
	LJ = 0,
	HF = 1
} WF;

typedef struct {
	// op
	int saddle_idx;
	WF method;

	// pso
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

	// input coordinate sets
	Mol* guess_geoms;
} Parameters;

#endif
