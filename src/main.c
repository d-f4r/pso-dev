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

typedef struct {
	Mol* guess_geoms;
	int swarm_size;
	int max_iter;
	int eliten;

} PSO_Parameters;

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

	int investigate = 0;

	if (!investigate) {
		int swarm_size = 40;
		int eliten = 4;
		int max_iter = 1500;

		pso_run(guess_geoms, swarm_size, max_iter, eliten);

	} else {
		test_function(guess_geoms);
	}

	free(guess_geoms);

	return 0;
}
