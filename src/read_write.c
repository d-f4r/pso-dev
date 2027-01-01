#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include "main.h"
#include "read_write.h"


int read_guess(const char** files, const int guessn, Mol** guess_mols_out) {

	if (!files || !guess_mols_out) return -1;

	FILE* rstream = fopen(files[0], "r");
	if (!rstream) {
		fprintf(stderr, "Cant open file %s, exiting.\n", files[0]);
		return -1;
	}

	// read the 1st line of the 1st xyz file to get the atom count.
	// this assumes all other files have the same atom count
	char line_buffer[BUFFER_SIZE];
	if (!fgets(line_buffer, sizeof(line_buffer), rstream)) {
		fclose(rstream);
		return -1;
	} fclose(rstream);

	char* str_end = NULL;
	long int atomn_l = strtol(line_buffer, &str_end, 10);
	if (str_end == line_buffer || atomn_l <= 0) return -1;
	int atomn = (int) atomn_l;

	// allocate the memory block & set up the pointers
	size_t coords_byten = (size_t) guessn * (size_t) atomn * 3U;
	size_t types_byten = (size_t) guessn * (size_t) atomn * (size_t) ATOM_TYPE_BUFFER;
	size_t block_size = sizeof(Mol) + coords_byten * sizeof(double) + types_byten * sizeof(char);
	Mol* guess_mols = malloc(block_size);
	if (!guess_mols) return -1;;

	guess_mols->atomn = atomn;
	guess_mols->guessn = guessn;
	double* coords = (double*)(guess_mols + 1);
	char* types = (char*)(coords + coords_byten);
	guess_mols->coords = coords;
	guess_mols->types = types;

	// zero out the type array
	memset(types, 0, types_byten * sizeof(char));

	// format the sscanf strings
	char format[32];
	snprintf(format, sizeof(format), " %%%ds %%lf %%lf %%lf", ELEMENT_WORKING_SIZE);

	// file loop
	for (int i = 0; i < guessn; i++) {
		rstream = fopen(files[i], "r");
		if (!rstream) {
			fprintf(stderr, "Cant open file %s, exiting.\n", files[i]);
			free(guess_mols);
			return -1;
		}

		// skip atom count line and blank line
		if (!fgets(line_buffer, sizeof(line_buffer), rstream) || !fgets(line_buffer, sizeof(line_buffer), rstream)) {
			fclose(rstream);
			free(guess_mols);
			return -1;
		}

		// begin read
		int current_atom = 0;
		while (fgets(line_buffer, sizeof(line_buffer), rstream)) {
			char elem[ATOM_TYPE_BUFFER] = {0};
			double x, y, z;

			// check whether the line has an element string or not
			unsigned char* elem_str = NULL;
			int digit_found = 0;
			for (unsigned char* s = (unsigned char*) line_buffer; *s && *s != '\n'; s++) {
				if (isalpha(*s)) {
					if (digit_found) break;
					else { elem_str = s; break; }
				} else if (isdigit(*s)) digit_found = 1;
			}

			// match the format and get the values
			if (elem_str) {
				if (sscanf(line_buffer, format, elem, &x, &y, &z) != 4)
					continue;
			} else {
				if(sscanf(line_buffer, " %lf %lf %lf", &x, &y, &z) != 3)
					continue;
				elem[0] = 'X';
			}

			// assign the chars
			for (int c = 0; c < ELEMENT_WORKING_SIZE; c++)
				guess_mols->types[atomn * ATOM_TYPE_BUFFER * i + ATOM_TYPE_BUFFER * current_atom + c] = elem[c];
			// assign the coords
			guess_mols->coords[3 * atomn * i + 3 * current_atom + 0] = x;
			guess_mols->coords[3 * atomn * i + 3 * current_atom + 1] = y;
			guess_mols->coords[3 * atomn * i + 3 * current_atom + 2] = z;

			current_atom++;
		}
		fclose(rstream);
		if (current_atom != atomn) {
			free(guess_mols);
			return -1;
		}
	}

	*guess_mols_out = guess_mols;

	return 0;
}
