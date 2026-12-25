#ifndef MAIN_H
#define MAIN_H

typedef struct {
	int atomn;
	double* coords;
	char** types;
} Atoms;

typedef struct {
	int atomn;
	int guessn;
	char* types;
	double* coords;
} Mol;

#endif
