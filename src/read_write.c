#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "main.h"
#include "read_write.h"

char** strsplit(char* string_to_split) {

	char **token_arr = malloc(4 * sizeof(char *));
	if (!token_arr) {
		fprintf(stderr, "cant malloc token array\n");
		exit(EXIT_FAILURE);
	}

	const char *delimiter = " \t\n";
	int token_count = 0;

	char *token = strtok(string_to_split, delimiter);

	while (token != NULL && token_count < 4) {
		token_arr[token_count] = strdup(token); // prepei na ka8aristei auto meta
		token = strtok(NULL, delimiter);
		token_count++;
	}

	if (token_count < 4) {
		fprintf(stderr, "found %d tokens\n", token_count);
		for (int i = 0; i < token_count; i++)
			free(token_arr[i]);
		free(token_arr);
		exit(EXIT_FAILURE);
	}

	return token_arr;
}

void read_in(char* filename, Atoms* atoms) {
	FILE* rstream = fopen(filename, "r"); 
	if (rstream == NULL) {
		fprintf(stderr, "cant open file\n");
		exit(1);
	}

	char line_buffer[BUFFER_SIZE];
	int atomn = atoi(fgets(line_buffer, sizeof(line_buffer), rstream));

	atoms->atomn = atomn;
	atoms->coords = malloc(3 * atomn * sizeof(double));
	atoms->types = malloc(atomn * sizeof(char*));

	fgets(line_buffer, sizeof(line_buffer), rstream);


	int current_atom = 0;
	while (fgets(line_buffer, sizeof(line_buffer), rstream)) {
		char** token_arr = strsplit(line_buffer);

		atoms->types[current_atom] = token_arr[0];
		atoms->coords[3 * current_atom] = atof(token_arr[1]);
		atoms->coords[3 * current_atom + 1] = atof(token_arr[2]);
		atoms->coords[3 * current_atom + 2] = atof(token_arr[3]);

		for (int i = 1; i < 4; i++)
			free(token_arr[i]);
		free(token_arr);
		current_atom++;
	}
	fclose(rstream);
}

void read_guess_geom(char** files, Mol** guess_mols_out, int guessn) {
	FILE* rstream = fopen(files[0], "r");
	if (rstream == NULL) {
		fprintf(stderr, "cant open file\n");
		exit(1);
	}

	const char* delimiter = " \t\n";

	char line_buffer[BUFFER_SIZE];
	// all guesses need to have the same atom count
	int atomn = atoi(fgets(line_buffer, sizeof(line_buffer), rstream));
	fclose(rstream);

	size_t per_guess_mem = atomn * (ATOM_TYPE_BUFFER * sizeof(char) + 3 * sizeof(double));
	Mol* guess_mols = malloc(sizeof(Mol) + guessn * per_guess_mem);
	if (!guess_mols) exit(1);

	guess_mols->atomn = atomn;
	guess_mols->guessn = guessn;

	double* mem = (double*)(guess_mols + 1);
	guess_mols->coords = mem;		mem += 3 * atomn * guessn;

	char* cmem = (char*) mem;
	guess_mols->types = cmem;		cmem += atomn * guessn * ATOM_TYPE_BUFFER;


	for (int i = 0; i < guessn; i++) {
		rstream = fopen(files[i], "r");
		if (rstream == NULL) {
			fprintf(stderr, "cant open file\n");
			exit(1);
		}

		// skip first 2 lines
		fgets(line_buffer, sizeof(line_buffer), rstream);
		fgets(line_buffer, sizeof(line_buffer), rstream);

		// begin read
		int current_atom = 0;
		while(fgets(line_buffer, sizeof(line_buffer), rstream)) {

			// get the first token
			char* splice = strtok(line_buffer, delimiter);

			// atom types are handled manually so zero out the array first just to be sure
			for (int c = 0; c < ATOM_TYPE_BUFFER; c++)
				guess_mols->types[atomn * ATOM_TYPE_BUFFER * i + ATOM_TYPE_BUFFER * current_atom + c] = '\0';

			// then copy the first 2 characters of each atoms element into the array
			for (int c = 0; c < ELEMENT_WORKING_SIZE; c++)
				guess_mols->types[atomn * ATOM_TYPE_BUFFER * i + ATOM_TYPE_BUFFER * current_atom + c] = splice[c];
			// this way a ton of mallocs are saved from strdup but indexing needs to be done using the definition

			for (int j = 0; j < 3; j++) {
				splice = strtok(NULL, delimiter);
				guess_mols->coords[3 * atomn * i + 3 * current_atom + j] = atof(splice);
			}
			current_atom++;
		}
		fclose(rstream);
	}
	*guess_mols_out = guess_mols;
}

// void print_final_geom(char* filename, Swarm* swarm, Atoms* atoms) {
//
// 	int filename_buffer = 512;
// 	char new_filename[filename_buffer];
// 	int i = 0;
// 	while (filename[i] != '\0' && filename[i] != '.') {
// 		new_filename[i] = filename[i];
// 		i++;
// 	}
// 	strcat(new_filename, "_out.gjf");
//
// 	FILE* wstream = fopen(new_filename, "w"); 
// 	if (wstream == NULL) {
// 		fprintf(stderr, "cant open write file\n");
// 		exit(1);
// 	}
//
// 	int atomn = atoms->atomn;
// 	fprintf(wstream, "# hf/3-21g\n\n--\n\n0 1\n");
// 	for (int i = 0; i < atomn; i++) {
// 		fprintf(wstream, "%s\t%12.8f\t%12.8f\t%12.8f\n", atoms->types[i], swarm->gbest_x[3 * i], swarm->gbest_x[3 * i + 1], swarm->gbest_x[3 * i + 2]);
// 	}
// 	fprintf(wstream, "\n\n");
// 	fclose(wstream);
// }

