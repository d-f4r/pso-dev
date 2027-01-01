#ifndef READ_WRITE_H
#define READ_WRITE_H

#include "main.h"
#include "pso_run.h"

#define BUFFER_SIZE 512
#define ATOM_TYPE_BUFFER 3
#define ELEMENT_WORKING_SIZE 2

int read_guess(const char** files, const int guessn, Mol** guess_mols_out);

#endif
