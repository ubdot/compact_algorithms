
#include <malloc.h>
#include <stdint.h>
#include <stdio.h>
#include "compact.h"
//#include "xoshiro256plus.h"

#define NPOP 5

double ucde_nc(double *solution, double f, uint64_t cr_bin, int num_exe, int max_FE, double np, int dim, double (*feval)(double *, int));

double parUcde_nc(double f, uint64_t cr_bin, int num_exe, int max_FE, double np, int dim, double (*feval)(double *, int, int), uint64_t *seed, int prob);