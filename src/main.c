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

void free_atoms(Atoms* atoms) {
	free(atoms->coords);
	for (int i = 0; i < atoms->atomn; i++)
		free(atoms->types[i]);
	free(atoms->types);
	free(atoms);
}

int main(void) {

	mkl_set_threading_layer(MKL_THREADING_SEQUENTIAL);
	omp_set_num_threads(16);

	// int guessn = 4;
	// char* guess_files[4] = {
	// 	"./M1_LJ7.xyz",
	// 	"./M2_LJ7.xyz",
	// 	"./M3_LJ7.xyz",
	// 	"./M4_LJ7.xyz"
	// };

	int guessn = 1;
	char* guess_files[1] = {
		"../input/Ar7_LJ.xyz"
	};

	Mol* guess_geoms = NULL;
	read_guess_geom(guess_files, &guess_geoms, guessn);

	PSO_Parameters params = {
		.guess_geoms = guess_geoms,
		.swarm_size = 40,
		.eliten = params.swarm_size / 2,
		.max_iter = 1500,
		.seed = 1,
		.x_pert_scalar = 0.50,
		.v_pert_scalar = 0.20,
		.g_conv_thresh = 1E-3
	};

	int investigate = 0;

	if (!investigate)
		pso_run(params);
	else
		test_function(guess_geoms);

	free(guess_geoms);

	return 0;
}
