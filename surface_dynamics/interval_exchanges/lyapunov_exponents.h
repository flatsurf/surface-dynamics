#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#include "lyapunov_random.h"

#define EPSILON_LENGTH_PROJECTION .0000000000000001L
#define LENGTH_ERROR_TOLERANCE    .000000000001L

/* The total length below which the runs of the cover code divide the      */
/* lengths by their total (renormalize_length_quad_cover), tested at the   */
/* end of a Zorich block, as is the length left to its winner: the units   */
/* of the lengths are those of the last renormalization, and a length far  */
/* below the scale 1 holds too few of them (see renormalization_due in     */
/* quad_cover.c). Between two renormalizations the total                   */
/* qcc->length is tracked by subtraction and the two lines are not         */
/* projected: their roundings, absolute errors of the order of             */
/* LDBL_EPSILON at the scale 1 of the last renormalization, are relative   */
/* errors of the order of LDBL_EPSILON / LYAPUNOV_RENORMALIZATION_LENGTH   */
/* at the next one, on the time (the logarithm of the total) and on the    */
/* difference of the two lines, which case B of zorich_plan needs below a  */
/* third of the total. A smaller bound saves little, the renormalizations  */
/* being already rare and their number falling only as the inverse of the  */
/* logarithm of the bound, while these errors grow as its inverse and lose */
/* the time and the lengths, the more so as a block that shrinks the total */
/* by a large factor ends far below the bound. The total stays at most 1   */
/* and above the bound times the shrink of one block, and a length falls   */
/* far below the total only on an excursion of the orbit towards the       */
/* boundary, of probability in proportion to the ratio: the lengths stay   */
/* far within [2^-8000, 2^8000], where zorich_fma emulates fmal exactly,   */
/* and a length outside it goes to fmal itself.                            */
#define LYAPUNOV_RENORMALIZATION_LENGTH 0.00001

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
/* a LAPACK routine of the orthogonalization returned info != 0 */
#define LYAPUNOV_ERROR_LAPACK         6
/* a Zorich step of a run compared two equal lengths: the experiment is    */
/* left out. The rest of a block is exact, and the lengths left by a block */
/* hold at least about LYAPUNOV_RENORMALIZATION_LENGTH / LDBL_EPSILON      */
/* units (see renormalization_due in quad_cover.c), so that a zero rest    */
/* has a probability of at most the order of LDBL_EPSILON /                */
/* LYAPUNOV_RENORMALIZATION_LENGTH, about 2^-47, per block.                */
#define LYAPUNOV_TIE                  7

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

/* vectors convention                                                        */
/* 0 <= i < nb_vectors                                                       */
/* 0 <= j < nb_labels                                                        */
/* 0 <= k < degree                                                           */
/* entry of vector i at sheet k of label j = labels[j].v[i + nb_vectors * k] */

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
  /* the buffers of the Zorich step (see zorich_plan), sized once so that a  */
  /* block allocates nothing:                                                */
  /* - zorich_perm: 5 x degree entries, the permutation s of the winner, the */
  /*   cycles of s one after the other, and for each sheet the start and     */
  /*   the length of its cycle in that list and its position in it;          */
  /* - zorich_window: (degree + 1) x nb_vectors doubles, the prefix sums of  */
  /*   the rows of the sum U along one cycle of s;                           */
  /* - zorich_count: 2 x nb_labels entries, the losses of the interval of    */
  /*   orientation +1 (even index) and -1 (odd index) of each label;         */
  /* - zorich_prefix: 2 x nb_labels long doubles, the prefix sums of the     */
  /*   lengths of the losers read by the plan of the block.                  */
  /* The sum U itself is held in buffer.                                     */
  size_t *zorich_perm;
  double *zorich_window;
  size_t *zorich_count;
  long double *zorich_prefix;
} quad_cover;

/* The plan of a Zorich step: the maximal run of Rauzy steps with the same  */
/* winner, read from the lengths by zorich_plan.                             */
/*                                                                           */
/* The winner is the rightmost interval of the top when its length is        */
/* strictly larger than the length of the rightmost interval of the bottom, */
/* and the rightmost interval of the bottom otherwise, as in                 */
/* rauzy_induction_H_plus_quad_cover. In case A (case_b = 0) the twin of the */
/* winner is on the line of the losers and the r intervals right of it lose */
/* in turn, from the rightmost, cyclically: n = q r + e with 0 <= e < r. In  */
/* case B (case_b = 1, generalized permutations only) the twin of the winner */
/* is on its own line, each loser moves next to it and q = 0, e = n.         */
/*                                                                           */
/* r is 0 when the plan did not read a whole lap of the losers (then n < r). */
/* tie tells that the run ends on a tie: after the n steps the next step     */
/* would face two equal lengths (n = 0 when the block starts with them).     */
/* done is the number of steps already applied by zorich_apply.              */
typedef struct {
  interval *win;
  int win_top;
  int case_b;
  int tie;
  size_t n, q, e, r;
  long double lap_length;   /* L, the sum of the lengths of the r losers (r > 0) */
  long double *prefix;      /* the prefix sums of the lengths of the losers read */
  size_t done;
} zorich_block;

/* Plan a Zorich step from the lengths into block, the prefix sums of the    */
/* lengths of the losers into qcc->zorich_prefix (valid until the next plan) */
/* after O(min(n + 1, r)) lengths read. Nothing of qcc moves. Return         */
/* LYAPUNOV_ERROR_ARGUMENT in case A without a loser (the two rightmost      */
/* intervals twins), with a run beyond SIZE_MAX steps or 1 / LDBL_EPSILON    */
/* laps, or with a length that is not a number, and                          */
/* LYAPUNOV_ERROR_RENORMALIZATION in case B when the line of the losers is   */
/* too short for the length of the winner (unequal totals of the lines).     */
int zorich_plan(quad_cover *qcc, zorich_block *block);
/* Apply the next j steps of the planned block to the order of the          */
/* intervals, the flags same_interval, the sheet permutations and the        */
/* vectors, as j calls of rauzy_induction_H_plus_quad_cover would, but not   */
/* to the lengths: consecutive calls chain. Return LYAPUNOV_ERROR_ARGUMENT,  */
/* with nothing moved, when done + j exceeds n.                              */
int zorich_apply(quad_cover *qcc, zorich_block *block, size_t j);
/* The sum s_j of the lengths of the first j losers of the block, j <= n:   */
/* the length taken from the winner by its first j steps.                    */
long double zorich_taken(const zorich_block *block, size_t j);
/* Move the lengths once for the whole block: qcc->length loses s_n, and the */
/* winner keeps the rest of zorich_plan less the losers beyond the laps (W - */
/* s_n up to rounding, positive); no renormalization. Return                 */
/* LYAPUNOV_ERROR_ARGUMENT, with the lengths untouched, when the n steps of  */
/* the block were not all applied.                                           */
int zorich_finish(quad_cover *qcc, const zorich_block *block);

/*The convention for orientation of path around is given by polygonal representation
of the suspension surface is always pointing in the clockwise direction.
We fix the orientation of the top intervals to be 1 for the first we meet
and then -1.
For the bottom intervals, if their twin is on top they necessarily have orientation
-1.  for two intervals in the bottom part, we will choose the second one to have
orientation -1. 
The permutations will be given by generator of the fundamental group
which cross every interval positively.*/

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
/* The run goes by Zorich steps, each the maximal run of Rauzy steps with    */
/* the same winner (see zorich_plan). It does at most nb_iterations Zorich   */
/* steps and, when teichmueller_time > 0, stops at the first Rauzy step at   */
/* which its Teichmueller time T reaches teichmueller_time (0 for no time),  */
/* inside a Zorich step, which then counts as one. Its half run is the run   */
/* with the parameters (nb_iterations / 2, 0) without a time, and            */
/* (nb_iterations, teichmueller_time / 2) with one: the same orbit, stopped  */
/* earlier. A Zorich step that ends on two equal lengths returns             */
/* LYAPUNOV_TIE.                                                             */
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
/* On every path, with one vector (top_lyapunov_exponents_H_plus) or         */
/* several, the lengths move once at the end of each Zorich step and are     */
/* divided by their total only there, when the total length or the length    */
/* left to the winner has fallen below LYAPUNOV_RENORMALIZATION_LENGTH (see  */
/* renormalization_due in quad_cover.c). With several vectors, the vectors   */
/* are orthogonalized (and, on the isotypic path, projected) only at the     */
/* first Rauzy step where T has grown by at least orthogonalization_time     */
/* since their last orthogonalization (0: at every Rauzy step), and once     */
/* more at the end of the half run and of the run if the last step did not,  */
/* so that the raw sums hold the whole growth of the vectors. The orbit, T   */
/* and the numbers of steps do not depend on orthogonalization_time.         */
int lyapunov_exponents_H_plus(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double orthogonalization_time, double *theta, double *theta_half, size_t *steps);
int lyapunov_exponents_isotypic(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double orthogonalization_time, double *theta, double *theta_half, size_t *steps, size_t nb_char, size_t *dimensions, double* projections);
/* Projections are applied with a left product to vectors.
   The set of matrice is expected to be a list with the following form :
       M_(i_char)[(lab_i, deg_i), (lab_j, deg_j)] = projections [i_char*(size_of_matrix**2) + (deg_i*nb_labels + lab_i)*size_of_matrix + (deg_j*nb_labels + lab_j)]
   and the vectors
       v_k[lab_i, deg_i] = labels[lab_i].v[ k + nb_vector * deg_i]*/

int top_lyapunov_exponents_H_plus(quad_cover *qcc, size_t nb_iterations, double teichmueller_time, double *theta, double *theta_half, size_t *steps);

/* one step of Rauzy induction (see zorich_plan for the run of a winner at once) */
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

/*TODO: inline troubles*/
void project_isotypic(quad_cover *qcc, size_t nb_char, size_t* dimension, double* projections);
