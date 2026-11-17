#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <stdint.h>

#include "../../interval_exchanges/lyapunov_random.h"

typedef struct
{
	size_t degree;      /* degree (nb of squares) */
	int *pa, *pb;       /* permutations */

	size_t nb_vectors;  /* nb_vectors (at least 2 and typically genus-1) */
	double **va, **vb;  /* vectors */
	double *theta;      /* nb_vectors + 1 partial sums of lyapunov_exponents */
	lyapunov_rng rng;   /* random stream of the experiment */
}origami_data;

origami_data * new_origami_data(size_t degree, size_t nb_vectors, int *pa, int *pb);

/* start the random stream of the given experiment of a seed */
void seed_origami_data(origami_data *o, uint64_t seed, uint64_t experiment);

void free_origami_data(origami_data *o);

/* One experiment from random lengths and random vectors.                   */
/*                                                                          */
/* The run does at most nb_iterations iterations (each a sequence of Gauss  */
/* steps down to a length below MIN_LENGTH) and, when teichmueller_time > 0, */
/* stops at the first iteration at which its Teichmueller time T reaches    */
/* teichmueller_time (0 for no time). Its half run is the run with the      */
/* parameters (nb_iterations / 2, 0) without a time, and (nb_iterations,    */
/* teichmueller_time / 2) with one: the same orbit, stopped earlier.        */
/*                                                                          */
/* ttheta (end of the run) and ttheta_half (end of the half run) receive    */
/* the nb_vectors + 1 raw sums: T, the sum of the -log of the               */
/* renormalizations of the lengths, then the sums of the logarithms of the  */
/* squared norms of the QR orthonormalization. steps[0] and steps[1]        */
/* receive the numbers of iterations of the half run and of the run.        */
/* ttheta_half and steps[0] equal ttheta and steps[1] of the call with the  */
/* parameters of the half run.                                              */
void lyapunov_exponents(origami_data *o, size_t nb_iterations, double teichmueller_time, double *ttheta, double *ttheta_half, size_t *steps);

/***** Origami with involution *****/

typedef struct
{
	size_t degree;      /* degree (nb os squares) */
	int *pa, *pb;        /* permutations */

	int *s;                /* involution such that x = sxs^-1 */
	size_t nb_vectors_p;   /* nb vectors in the + part of the involution */
	size_t nb_vectors_m;   /* nb vectors in the - part of the involution */

	double **va, **vb; /* vectors */
	                   /* the first nb_vectors_p are assumed to be in the + part while */
	                   /* the next nb_vectors_m are assumed to be in the - part        */
	double *theta;     /* nb_vectors_p + nb_vectors_m + 1 partial sums of             */
	                   /* lyapunov_exponents_with_involution                           */
	lyapunov_rng rng;  /* random stream of the experiment */
}origami_with_involution_data;

origami_with_involution_data * new_origami_with_involution_data(size_t degree, size_t nb_vectors_p, size_t nb_vectors_m, int *pa, int *pb, int *s);

void free_origami_with_involution_data(origami_with_involution_data *o);

/* start the random stream of the given experiment of a seed */
void seed_origami_with_involution_data(origami_with_involution_data *o, uint64_t seed, uint64_t experiment);

void set_random_lengths_and_vectors_with_involution(origami_with_involution_data *o);

/* The contract of lyapunov_exponents, with nb_vectors_p + nb_vectors_m + 1 */
/* raw sums: T, then the sums of the + vectors, then those of the - vectors */
void lyapunov_exponents_with_involution(origami_with_involution_data *o, size_t nb_iterations, double teichmueller_time, double *ttheta, double *ttheta_half, size_t *steps);

