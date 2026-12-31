#ifndef READ_WRITE_H
#define READ_WRITE_H

#include "main.h"
#include "pso_run.h"

#define BUFFER_SIZE 512
#define ATOM_TYPE_BUFFER 3
#define ELEMENT_WORKING_SIZE 2

void read_guess_geom(char** files, Mol** guess_mols, int guessn);
int read_in(char* infile, OP_Parameters* op_params, PSO_Parameters* pso_params, Coords* coord_sets);

#endif
