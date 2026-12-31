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

int main(void) {

	mkl_set_threading_layer(MKL_THREADING_SEQUENTIAL);
	omp_set_num_threads(16);

	// int guessn = 12;
	// char* guess_files[12] = {
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points01.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points02.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points03.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points04.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points05.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points06.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points07.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points08.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points09.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points10.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points11.xyz",
	// 	"/home/mitsos/Downloads/ts.7/LJ7_ts/points12.xyz",
	// };

	int guessn = 1;
	char* guess_files[1] = {
		"../input/Ar7_LJ.xyz"
	};

	Mol* guess_geoms = NULL;
	read_guess_geom(guess_files, &guess_geoms, guessn);

	PSO_Parameters pso_params = {
		.guess_geoms = guess_geoms,
		.swarm_size = 100,
		.eliten = pso_params.swarm_size / 2,
		.max_iter = 1500,
		.seed = 9876ULL,
		.x_pert_scalar = 0.50,
		.v_pert_scalar = 0.20,
		.g_conv_thresh = 1E-3,
		.keep_guess = 0,
		.dimensionless = 0,
		.graph_top = RING,
		.neigh_count = 1
	};
	OP_Parameters op_params;
	Coords coord_sets;

	int failed_read = read_in("../input/test_input.in", &op_params, &pso_params, &coord_sets);

	printf("failed_read = %d\n", failed_read);
	printf("swarm_size = %d\n", pso_params.swarm_size);

	free(guess_geoms);
	return 0;

	int investigate = 0;

	if (!investigate)
		pso_run(pso_params);
	else
		test_function(guess_geoms);

	free(guess_geoms);

	return 0;
}
