#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#include "lyapunov_random.h"

#define EPSILON_LENGTH_PROJECTION .0000000000000001L
#define LENGTH_ERROR_TOLERANCE    .000000000001L
# define LOG2l     0.6931471805599453094172321214581766L

//#define USE_KAHAN_SUMMATION

/***************************************************************/
/* return codes of the functions below that return an int code */
/* (new_generalized_permutation and new_quad_cover return NULL */
/* on an allocation failure instead)                           */
/***************************************************************/

/* the function succeeded */
#define LYAPUNOV_SUCCESS              0
/* an allocation failed */
#define LYAPUNOV_ERROR_ALLOCATION     1
/* invalid argument: no vector or more vectors than the dimension degree x */
/* nb_labels in an orthogonalization, or dimensions of the isotypic        */
/* components not summing to nb_vectors                                    */
#define LYAPUNOV_ERROR_ARGUMENT       2
/* renormalize_length_quad_cover needs a negative factor to equalize */
/* the total lengths of the top and of the bottom                    */
#define LYAPUNOV_ERROR_RENORMALIZATION 4
/* check_orthogonality_iso found a vector that is not normalized or */
/* two vectors that are not orthogonal                              */
#define LYAPUNOV_ERROR_ORTHOGONALITY  5
/* a LAPACK routine of the orthogonalization returned info != 0 */
#define LYAPUNOV_ERROR_LAPACK         6

/* The LAPACK routines of the LQ factorization, with the Fortran calling   */
/* convention (every argument by pointer). The caller fills them, from     */
/* SciPy's cython_lapack or, when LYAPUNOV_SYSTEM_LAPACK is defined, from  */
/* the LAPACK library linked: this code does not depend on where they come */
/* from.                                                                   */
typedef void (*lyapunov_dgelqf_t)(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
typedef void (*lyapunov_dorglq_t)(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
typedef struct { lyapunov_dgelqf_t dgelqf; lyapunov_dorglq_t dorglq; } lyapunov_lapack;

/* Fill lapack from the LAPACK library linked and return 1, or return 0    */
/* and leave it untouched when the library was not asked for at build time */
/* (the caller then takes the routines of SciPy).                          */
#ifdef LYAPUNOV_SYSTEM_LAPACK
extern void dgelqf_(int *m, int *n, double *a, int *lda, double *tau, double *work, int *lwork, int *info);
extern void dorglq_(int *m, int *n, int *k, double *a, int *lda, double *tau, double *work, int *lwork, int *info);

static inline int lyapunov_lapack_system(lyapunov_lapack *lapack)
{
  lapack->dgelqf = dgelqf_;
  lapack->dorglq = dorglq_;
  return 1;
}
#else
static inline int lyapunov_lapack_system(lyapunov_lapack *lapack)
{
  (void) lapack;
  return 0;
}
#endif

/* The largest block of vectors orthogonalized by the Householder LQ       */
/* factorization written in lin_alg.c rather than by LAPACK: on a few      */
/* vectors of a few dozen entries, the arithmetic is small next to the     */
/* fixed cost of each call of LAPACK, mostly in its Level-2 BLAS calls     */
/* on tiny sizes, one per reflector, and their dispatch. On more vectors   */
/* the arithmetic dominates and the optimized BLAS of LAPACK wins; the     */
/* crossover depends little on the number of entries per vector.           */
#define LYAPUNOV_LQ_HOUSEHOLDER_MAX 22

/* The method orthonormalizing a block of vectors (see lin_alg.c). AUTO    */
/* takes the Householder LQ of lin_alg.c for a block of at most            */
/* LYAPUNOV_LQ_HOUSEHOLDER_MAX vectors and LAPACK above; the other values  */
/* take one method for every block. Another value makes the                */
/* orthogonalization return LYAPUNOV_ERROR_ARGUMENT.                       */
typedef enum {
  LYAPUNOV_ORTHOGONALIZATION_AUTO = 0,
  LYAPUNOV_ORTHOGONALIZATION_GRAM_SCHMIDT = 1,
  LYAPUNOV_ORTHOGONALIZATION_HOUSEHOLDER = 2,
  LYAPUNOV_ORTHOGONALIZATION_LAPACK = 3
} lyapunov_orthogonalization;

/* vectors convention                                            */
/* 0 <= i < nb_vectors                                           */
/* 0 <= j < nb_intervals                                         */
/* 0 <= k < degree                                               */
/* elt at pos (i,j,k) = v[k + degree * (j + nb_intervals * i)]   */

/* actually, it would be good to store the teichmueller time */
/* inside qcc and transparently renormalize the lengths      */
/* depending on lbot and ltop                                */

/***************************************************/
/* data and functions for generalized permutations */
/***************************************************/

typedef struct Xgeneralized_permutation{
int * perm;
int * twin;
int k, n;
} generalized_permutation;

generalized_permutation * new_generalized_permutation(int *perm, int *twin, int k, int n);
int check_generalized_permutation(generalized_permutation *p);
void free_generalized_permutation(generalized_permutation ** gp);
void print_generalized_permutation(generalized_permutation * p);

/**************************************************************/
/* data and functions cover of quadratic differentials */
/**************************************************************/


typedef struct{
  long double length;      /* length of the subinterval                                                 */
  int same_interval;       /* a boolean that tells us if the two intervals belong to the same interval  */
  size_t *sigma;           /* value of the group element on that label (seen as a pi_1 representation)  */
  double * v;              /* a vector of size degree x nb_vectors */
} label;

/* Note: the interval datatype does not depend on the extension we take!! */
typedef struct Xinterval{
  int orientation;                /* orientation of the interval (-1 or 1) */
  int is_top;                     /* a boolean that tells us if the interval is on the top or the bottom */
  int give_name;                  /* a boolean that tells us if the interval give his name to the corresponding generating family element */
  label * lab;                    /* all the data for that interval       */
  struct Xinterval *twin;         /* the twin interval                    */
  struct Xinterval *prev, *next;  /* the guy on the left and on the right */
} interval;

typedef struct{
  size_t nb_labels;        /* number of labels                              */
  size_t degree;           /* degree of the cover                           */
  size_t nb_vectors;       /* number of vectors in use                      */
  interval *top,*bot;      /* the leftmost intervals                        */
  label * labels;          /* array of labels                               */
  interval * intervals;    /* array of intervals                            */
  long double length;      /* length of the top and bot intervals           */
  /* the vectors of the labels and buffer are the nb_labels + 1 slices of size  */
  /* degree x nb_vectors of the single block v_storage; the induction swaps the */
  /* pointers of buffer and of a label, and a swap interrupted halfway leaves   */
  /* two equal pointers: only v_storage is freed                                */
  double * v_storage;
  double * buffer;         /* a buffer of size degree x nb_vectors          */
  double * v_buffer;         /* a buffer of size degree x nb_labels         */
  size_t *perm_buffer, *perm_one, *perm_two;
  /* the LQ factorization of the orthogonalization: the LAPACK routines, the */
  /* nb_vectors scalar factors of the Householder reflectors, and the work    */
  /* buffer of lwork >= nb_vectors doubles, sized by workspace queries of     */
  /* LAPACK for all the vectors (the routines of lin_alg.c need m doubles for */
  /* a block of m vectors)                                                    */
  lyapunov_lapack lapack;
  double *tau;
  double *work;
  int lwork;
  /* the method of the orthogonalization, and the two buffers of nb_vectors   */
  /* doubles of the Gram-Schmidt process: the scalar products of the next     */
  /* vector with the previous ones, at the previous and at the current step   */
  lyapunov_orthogonalization orthogonalization;
  double *scal, *scal_new;
  /* the random stream of the experiment, drawn by the random lengths and vectors */
  lyapunov_rng rng;
} quad_cover;

/*The convention for orientation of path around is given by polygonal representation
of the suspension surface is always pointing in the clockwise direction.
We fix the orientation of the top intervals to be 1 for the first we meet
and then -1.
For the bottom intervals, if their twin is on top they necessarily have orientation
-1.  for two intervals in the bottom part, we will choose the second one to have
orientation -1. 
The permutations will be given by generator of the fundamental group
which cross every interval positively.*/

int check_permutation(size_t *sigma, size_t degree);
void print_permutation(size_t *sigma, size_t degree);

void perm_name(interval *inter, size_t *perm_buffer, size_t degree);
void perm_ident_rev(interval *inter, size_t *perm_buffer, size_t degree);
void perm_product(size_t *sigma, size_t *tau, size_t *perm_buffer, size_t degree);
void permutation(int n, size_t *perm_buffer, size_t degree);
void inverse_permutation(size_t *sigma, size_t *perm_buffer, size_t degree);

/* the LAPACK routines are copied from lapack; NULL on an allocation failure */
/* or a failed workspace query                                               */
quad_cover * new_quad_cover(generalized_permutation * gp, size_t **sigma, size_t degree, size_t nb_vectors, const lyapunov_lapack *lapack, lyapunov_orthogonalization orthogonalization);
void free_quad_cover(quad_cover ** qcc);
/* start the random stream of the given experiment of a seed */
void seed_quad_cover(quad_cover * qcc, uint64_t seed, uint64_t experiment);
int check_quad_cover(quad_cover * qcc);
void print_quad_cover(quad_cover * qcc);
void set_lengths(quad_cover * qcc, long double * lengths);
int set_random_lengths_quad_cover(quad_cover * qcc);
int renormalize_length_quad_cover(quad_cover * qcc);
int randomize_length_quad_cover(quad_cover * qcc);

/* One experiment from random lengths and random vectors.                    */
/*                                                                           */
/* The run does at most nb_iterations steps of Rauzy induction and, when     */
/* teichmueller_time > 0, stops at the first step at which its Teichmueller  */
/* time T reaches teichmueller_time (0 for no time). Its half run is the     */
/* run with the parameters (nb_iterations / 2, 0) without a time, and        */
/* (nb_iterations, teichmueller_time / 2) with one: the same orbit, stopped  */
/* earlier.                                                                  */
/*                                                                           */
/* theta (end of the run) and theta_half (end of the half run) receive the   */
/* nb_vectors + 1 raw sums: T, the sum of the -log of the renormalizations   */
/* of the lengths, then the sums of the logarithms of the growth of the      */
/* vectors (squared norms in the orthogonalization, the L1                   */
/* norm for the single vector of top_lyapunov_exponents_H_plus). steps[0]    */
/* and steps[1] receive the numbers of steps of the half run and of the run. */
/* theta_half and steps[0] equal theta and steps[1] of the call with the     */
/* parameters of the half run.                                               */
/*                                                                           */
/* With several vectors, the lengths are renormalized at every step, but     */
/* the vectors are orthogonalized (and, on the isotypic path, projected)     */
/* only at a step where T has grown by at least orthogonalization_time       */
/* since their last orthogonalization (0: at every step), and once more at   */
/* the end of the half run and of the run if the last step did not, so that  */
/* the raw sums hold the whole growth of the vectors. The orbit, T and the   */
/* numbers of steps do not depend on orthogonalization_time.                */
int lyapunov_exponents_H_plus(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double orthogonalization_time, double *theta, double *theta_half, size_t *steps);
int lyapunov_exponents_isotypic(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double orthogonalization_time, double *theta, double *theta_half, size_t *steps, size_t nb_char, size_t *dimensions, double* projections);
/* Projections are applied with a left product to vectors.
   The set of matrice is expected to be a list with the following form :
       M_(i_char)[(lab_i, deg_i), (lab_j, deg_j)] = projections [i_char*(size_of_matrix**2) + (deg_i*nb_labels + lab_i)*size_of_matrix + (deg_j*nb_labels + lab_j)]
   and the vectors
       v_k[lab_i, deg_i] = labels[lab_i].v[ k + nb_vector * deg_i]*/

int top_lyapunov_exponents_H_plus(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double *theta, double *theta_half, size_t *steps);

/* one step of Rauzy induction (no Zorich acceleration) */
/* depending on the method chosen, the vectors are updated differently */
void rauzy_induction_quad_cover(quad_cover *qcc);
void rauzy_induction_H_plus_quad_cover(quad_cover *qcc);

/***************************/
/* a bit of linear algebra */
/***************************/

int set_random_vectors(quad_cover * qcc);
void print_vectors(quad_cover * qcc);

/* the Householder LQ factorization of an m x n block, 1 <= m <= n, entry */
/* (i, c) at a[i + lda * c], lda >= m, work of at least m doubles: the     */
/* factorization of dgelq2 (|L_jj| = |a[j + lda * j]| on return), then the */
/* m orthonormal rows of Q in place, as dorgl2                             */
void householder_lq_factor(int m, int n, double *a, int lda, double *tau, double *work);
void householder_lq_form_q(int m, int n, double *a, int lda, const double *tau, double *work);
/* the classical Gram-Schmidt process on the m rows of an m x n block, 1 <= */
/* m <= n, laid out as above: the rows become orthonormal and sqnorms[j]    */
/* receives the squared norm by which row j was divided (L_jj^2); sqnorms,  */
/* scal and scal_new hold m doubles each                                    */
void gram_schmidt_rows(int m, int n, double *a, int lda, double *sqnorms, double *scal, double *scal_new);

int orthogonalize_vectors(quad_cover * qcc, double * theta);
int orthogonalize_iso(quad_cover * qcc, double * theta, size_t nb_char, size_t* dimension);
void check_orthogonality(quad_cover * qcc);
int check_orthogonality_iso(quad_cover *qcc, size_t nb_char, size_t* dimensions);

/*TODO: inline troubles*/
void project_isotypic(quad_cover *qcc, size_t nb_char, size_t* dimension, double* projections);
void check_projection(quad_cover *qcc, size_t nb_char, size_t* dimension, double* projections);

/*TODO: inline troubles*/
double max_norm(quad_cover *qcc);
