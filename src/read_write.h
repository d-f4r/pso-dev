#ifndef READ_WRITE_H
#define READ_WRITE_H

#include "main.h"
#include "pso_run.h"

#define BUFFER_SIZE 512
#define ATOM_TYPE_BUFFER 3
#define ELEMENT_WORKING_SIZE 2

void read_in(char* filename, Atoms* atoms);
void read_guess_geom(char** files, Mol** guess_mols, int guessn);
// void print_final_geom(char* filename, Swarm* swarm, Atoms* atoms);

#endif
