#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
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
			fprintf(stderr, "Cant open file %s, exiting.\n", files[i]);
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

