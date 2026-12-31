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

// ===[ input parser ]==========================================

static char* trim_whitespace(char* s);

typedef enum {
	BLK_NONE = 0,
	BLK_OP = 1,
	BLK_PSO = 2,
	BLK_COORDS = 3
} BlockType;

int read_in(char* infile, OP_Parameters* op_params, PSO_Parameters* pso_params, Coords* coord_sets) {
	
	FILE* rstream = fopen(infile, "r");
	if (rstream == NULL) {
		fprintf(stderr, "Cant open input file, exiting.\n");
		return -1;
	}

	BlockType block = BLK_NONE;

	char line[BUFFER_SIZE];
	while (fgets(line, sizeof(line), rstream)) {
		char* s = trim_whitespace(line);
		if (!*s || *s == '#') continue;
		if (*s == '}') {
			block = BLK_NONE;
			continue;
		}

		char* brace = strchr(s, '{');
		if (brace) {
			*brace = '\0';
			char* block_str = trim_whitespace(s);
			if (strcmp(block_str, "OP") == 0)
				block = BLK_OP;
			else if (strcmp(block_str, "PSO") == 0)
				block = BLK_PSO;
			else if (strcmp(block_str, "COORDS") == 0)
				block = BLK_COORDS;
			else return -1;
			continue;
		}

		char* eqsign = strchr(s, '=');
		if (!eqsign) return -2;
		*eqsign = '\0';
		char* key = trim_whitespace(s);
		char* val = trim_whitespace(eqsign + 1);
		printf("block = %d, key = %s, val = %s\n", block, key, val);

		if (block == BLK_OP) {
			if (strcmp(key, "OPT") == 0) {
				if (strcmp(val, "MIN") == 0) op_params->opt = MIN;
				else if (strcmp(val, "TS") == 0) op_params->opt = TS;
				else return -3;
			} else if (strcmp(key, "WF") == 0) {
				if (strcmp(val, "LJ") == 0) op_params->wf = LJ;
				else if (strcmp(val, "HF") == 0) op_params->wf = HF;
				else return -4;
			}
		} else if (block == BLK_PSO) {
			if (strcmp(key, "SWARM_SIZE") == 0) pso_params->swarm_size = (int) strtol(val, NULL, 10);
			else if (strcmp(key, "MAX_ITER") == 0) pso_params->max_iter = (int) strtol(val, NULL, 10);
			else if (strcmp(key, "SEED") == 0) pso_params->seed = strtoull(val, NULL, 10);
			else if (strcmp(key, "INIT_X_PERTURB_SCAL") == 0) pso_params->x_pert_scalar = strtod(val, NULL);
			else if (strcmp(key, "INIT_V_PERTURB_SCAL") == 0) pso_params->v_pert_scalar = strtod(val, NULL);
			else if (strcmp(key, "KEEP_GUESS") == 0) pso_params->keep_guess = (int) strtol(val, NULL, 10);
			else if (strcmp(key, "DIMENSIONLESS") == 0) pso_params->dimensionless = (int) strtol(val, NULL, 10);
			else if (strcmp(key, "GRAPH_TOPOLOGY") == 0) {
				if (strcmp(val, "RING") == 0) pso_params->graph_top = RING;
				else if (strcmp(val, "DRING") == 0) pso_params->graph_top = DRING;
				else return -5;;
			} else if (strcmp(key, "NEIGH_COUNT") == 0) pso_params->neigh_count = (int) strtol(val, NULL, 10);
			else return -6;
		} else continue;
	}


	return 0;
}

static char* trim_whitespace(char* s) {
	// merikoi chars einai arnhtikoi kai auto odhgei se arnhtiko indexing
	// opote 8elei cast se unsigned char. edgecase alla kalo einai na to bazw sto isspace()
	while(*s && isspace((unsigned char)*s)) s++;
	size_t n = strlen(s);
	while(n > 0 && isspace((unsigned char)s[n - 1])) s[--n] = '\0';
	return s;
}
// =============================================================
