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

#define ARGV_IDX (1 + __COUNTER__)

int main(int argc, const char** argv) {

	mkl_set_threading_layer(MKL_THREADING_SEQUENTIAL);
	omp_set_num_threads(16);

	// setup input
	Parameters params = {
		.saddle_idx    = (int) strtol(argv[ARGV_IDX], NULL, 10),
		.method        = (int) strtol(argv[ARGV_IDX], NULL, 10),

		.swarm_size    = (int) strtol(argv[ARGV_IDX], NULL, 10),
		.eliten        = (int) strtol(argv[ARGV_IDX], NULL, 10),
		.max_iter      = strtol(argv[ARGV_IDX], NULL, 10),
		.seed          = strtoull(argv[ARGV_IDX], NULL, 10),
		.x_pert_scalar = strtod(argv[ARGV_IDX], NULL),
		.v_pert_scalar = strtod(argv[ARGV_IDX], NULL),
		.g_conv_thresh = strtod(argv[ARGV_IDX], NULL),
		.keep_guess    = (int) strtol(argv[ARGV_IDX], NULL, 10),
		.dimensionless = (int) strtol(argv[ARGV_IDX], NULL, 10),
		.graph_top     = (int) strtol(argv[ARGV_IDX], NULL, 10),
		.neigh_count   = (int) strtol(argv[ARGV_IDX], NULL, 10),
	};
	// skip one count for the outfile thats handled by the script
	(void) ARGV_IDX;

	// calculate the input file count
	int argc_guess_idx = ARGV_IDX;
	int guessn = argc - argc_guess_idx;

	// read the file(s)
	Mol* guess_geoms = NULL;
	int failed_read = read_guess(&argv[argc_guess_idx], guessn, &guess_geoms);
	if (failed_read) {
		fprintf(stderr, "Failed to read guess geometry, exiting\n");
		return 1;
	}
	// the read func, for files with the elements missing sets them as X,
	// so set the dimensionless flag to 1 to force a dimensionless calc
	params.guess_geoms = guess_geoms;
	if (guess_geoms->types[0] == 'X')
		params.dimensionless = 1;

	int investigate = 0;

	if (!investigate)
		pso_run(params);
	else
		test_function(guess_geoms);

	free(guess_geoms);

	return 0;
}
