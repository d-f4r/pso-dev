#include <stdio.h>
#include <stdlib.h>
#include <mkl.h>
#include <omp.h>
#include "main.h"
#include "read_write.h"
#include "pso_run.h"
#include "test.h"
#include "core_funcs.h"
#include "universal.h"

int main(int argc, char** argv) {

	mkl_set_threading_layer(MKL_THREADING_SEQUENTIAL);
	omp_set_num_threads(16);

	Parameters params = {
		.saddle_idx    = (int) strtol(argv[1], NULL, 10),
		.method        = (int) strtol(argv[2], NULL, 10),

		.swarm_size    = (int) strtol(argv[3], NULL, 10),
		.eliten        = (int) strtol(argv[4], NULL, 10),
		.max_iter      = strtol(argv[5], NULL, 10),
		.seed          = strtoull(argv[6], NULL, 10),
		.x_pert_scalar = strtod(argv[7], NULL),
		.v_pert_scalar = strtod(argv[8], NULL),
		.g_conv_thresh = strtod(argv[9], NULL),
		.keep_guess    = (int) strtol(argv[10], NULL, 10),
		.dimensionless = (int) strtol(argv[11], NULL, 10),
		.graph_top     = (int) strtol(argv[12], NULL, 10),
		.neigh_count   = (int) strtol(argv[13], NULL, 10),
	};
	// argv[14] is outfile, its handled in the bash script

	int argc_guess_idx = 15;
	int guessn = argc - argc_guess_idx;

	Mol* guess_geoms = NULL;
	read_guess_geom(&argv[argc_guess_idx], &guess_geoms, guessn);
	params.guess_geoms = guess_geoms;

	int investigate = 0;

	if (!investigate)
		pso_run(params);
	else
		test_function(guess_geoms);

	free(guess_geoms);

	return 0;
}
