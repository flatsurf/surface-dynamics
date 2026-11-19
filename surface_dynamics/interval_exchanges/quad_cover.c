/* computing Lyapunov exponents in H^+ */

#include <limits.h>

#include "lyapunov_exponents.h"


int
check_quad_cover(quad_cover * qcc)
{
    /*
       Check if everything is all right in our quad_cover qcc
     */
    size_t n_top = 0, n_bot = 0;
    long double l_top = 0, l_bot = 0;
    interval *i, *j;

    i = qcc->top;
    if (i == NULL)
    {
        fprintf(stderr, "no interval on the top!\n");
        return 1;
    }
    while (i != NULL)
    {
        n_top++;
        l_top += i->lab->length;
        if ((i->next != NULL) && (i->next->prev != i))
        {
            fprintf(stderr, "Structure of the top line is broken\n");
            return 1;
        }
        if ((i->twin == i) || (i->lab != i->twin->lab))
        {
            fprintf(stderr, "the twin is broken somewhere on the top line\n");
            return 1;
        }
        j = i->twin;
        while (j->prev != NULL)
            j = j->prev;
        if ((j != qcc->bot) && (j != qcc->top))
        {
            fprintf(stderr, "oups!\n");
            return 1;
        }
        if (i->lab->same_interval && (j != qcc->top))
        {
            fprintf(stderr, "the field same_interval is not coherent\n");
            return 1;
        }
        if (i->lab->length <= 0.000000000001l)
        {
            fprintf(stderr,
                    "critical length on the top for label=%zu length=%.16f\n",
                    i->lab - qcc->labels, (double) i->lab->length);
            return 1;
        }
        i = i->next;
    }
    i = qcc->bot;
    if (i == NULL)
    {
        fprintf(stderr, "No interval on the bottom!\n");
        return 1;
    }
    while (i != NULL)
    {
        n_bot++;
        l_bot += i->lab->length;
        if ((i->next != NULL) && (i->next->prev != i))
        {
            fprintf(stderr, "Structure of the bottom line is broken\n");
            return 1;
        }
        if ((i->twin == i) || (i->lab != i->twin->lab))
        {
            fprintf(stderr, "the twin is broken on the bottom line\n");
            return 1;
        }
        j = i->twin;
        while (j->prev != NULL)
            j = j->prev;
        if ((j != qcc->bot) && (j != qcc->top))
        {
            fprintf(stderr, "oups!\n");
            return 1;
        }
        if (i->lab->same_interval && (j != qcc->bot))
        {
            fprintf(stderr, "the field same_interval is not coherent\n");
            return 1;
        }
        if (i->lab->length <= 0.0000000000001l)
        {
            fprintf(stderr, "critical length on the bottom\n");
            return 1;
        }
        i = i->next;
    }
    if (n_bot + n_top != 2 * qcc->nb_labels)
    {
        fprintf(stderr,
                "Number of labels do not coincide with the structure of intervals\n");
        return 1;
    }
    if ((qcc->length - l_top > LENGTH_ERROR_TOLERANCE)
        || (l_top - qcc->length > LENGTH_ERROR_TOLERANCE))
    {
        fprintf(stderr,
                "The length of the top interval (=%lf) does not coincide with the length (=%lf)\n",
                (double) l_top, (double) qcc->length);
        return 1;
    }
    if ((qcc->length - l_bot > LENGTH_ERROR_TOLERANCE)
        || (l_bot - qcc->length > LENGTH_ERROR_TOLERANCE))
    {
        fprintf(stderr,
                "The length of the bottom interval does not coincide with the length\n");
        return 1;
    }
    if ((l_bot - l_top > LENGTH_ERROR_TOLERANCE)
        || (l_top - l_bot > LENGTH_ERROR_TOLERANCE))
    {
        fprintf(stderr,
                "The length of the top and bottom intervals do not match (get %lf and %lf)\n",
                (double) l_top, (double) l_bot);
        return 1;
    }

    return 0;
}


quad_cover *
new_quad_cover(generalized_permutation * gp, size_t ** sigma, size_t degree,
               size_t nb_vectors, const lyapunov_lapack * lapack,
               lyapunov_orthogonalization orthogonalization)
/*   Create a quad_cover of given degree over a translation surface, with the given generalized_permutation for the interval exchange, */
/*   moreover sigma is an array of permutations that gives the action of the fundamental group of the surface on the cover (we give the action */
/*   for the canonical generating family of the group on the translation surface. */
/*   Finally, we set nb_vectors vectors, with degree*nb_intervals coordinates, to follow the monodromy afterward. */
{

    int i;
    quad_cover *qcc;
    int m, n, info, query;
    double optimum[2];

    qcc = (quad_cover *) malloc(sizeof(quad_cover));
    if (qcc == NULL)
        return NULL;

    /* free_quad_cover reads these pointers */
    qcc->v_storage = NULL;
    qcc->buffer = NULL;
    qcc->v_buffer = NULL;
    qcc->perm_one = NULL;
    qcc->perm_two = NULL;
    qcc->perm_buffer = NULL;
    qcc->tau = NULL;
    qcc->work = NULL;
    qcc->lwork = 0;
    qcc->lapack = *lapack;
    qcc->orthogonalization = orthogonalization;
    qcc->scal = NULL;
    qcc->scal_new = NULL;

    qcc->intervals = (interval *) malloc(2 * gp->n * sizeof(interval));
    if (qcc->intervals == NULL)
    {
        free(qcc);
        return NULL;
    }

    qcc->labels = (label *) malloc(gp->n * sizeof(label));
    if (qcc->labels == NULL)
    {
        free(qcc->intervals);
        free(qcc);
        return NULL;
    }

    qcc->nb_labels = gp->n;
    qcc->degree = degree;
    qcc->nb_vectors = nb_vectors;

    /* the vectors of the labels and qcc->buffer are consecutive slices of */
    /* qcc->v_storage (see the definition of quad_cover)                  */
    qcc->v_storage = (double *) malloc((gp->n + 1) * degree * nb_vectors * sizeof(double));
    if (qcc->v_storage == NULL)
    {
        free_quad_cover(&qcc);
        return NULL;
    }
    for (i = 0; i < gp->n; ++i)
    {
        (qcc->labels)[i].sigma = sigma[i];
        (qcc->labels)[i].v = qcc->v_storage + i * degree * nb_vectors;
    }
    qcc->buffer = qcc->v_storage + gp->n * degree * nb_vectors;

    qcc->v_buffer = (double *) malloc(degree * gp->n * sizeof(double));
    if (qcc->v_buffer == NULL)
    {
        free_quad_cover(&qcc);
        return NULL;
    }
    /* a block of m <= nb_vectors vectors uses the first m entries of tau */
    qcc->tau = (double *) malloc(nb_vectors * sizeof(double));
    if (qcc->tau == NULL)
    {
        free_quad_cover(&qcc);
        return NULL;
    }
    qcc->scal = (double *) malloc(nb_vectors * sizeof(double));
    qcc->scal_new = (double *) malloc(nb_vectors * sizeof(double));
    if (qcc->scal == NULL || qcc->scal_new == NULL)
    {
        free_quad_cover(&qcc);
        return NULL;
    }

    /* workspace queries (lwork = -1) on all the vectors, the largest block,  */
    /* for the LAPACK path: a smaller block of the isotypic path needs at     */
    /* most the same workspace, and LAPACK, as the Householder routines of    */
    /* lin_alg.c, needs at least m doubles for a block of m vectors; the      */
    /* sizes fit in an int, checked by the caller                             */
    m = (int) nb_vectors;
    n = (int) (gp->n * degree);
    query = -1;
    info = 0;
    qcc->lapack.dgelqf(&m, &n, qcc->v_storage, &m, qcc->tau, optimum, &query, &info);
    if (info != 0)
    {
        free_quad_cover(&qcc);
        return NULL;
    }
    qcc->lapack.dorglq(&m, &n, &m, qcc->v_storage, &m, qcc->tau, optimum + 1, &query, &info);
    if (info != 0)
    {
        free_quad_cover(&qcc);
        return NULL;
    }
    if (optimum[1] > optimum[0])
        optimum[0] = optimum[1];
    /* an optimum beyond INT_MAX falls back to the unblocked minimum */
    if (optimum[0] < (double) m || optimum[0] > (double) INT_MAX)
        optimum[0] = (double) m;
    qcc->lwork = (int) optimum[0];
    qcc->work = (double *) malloc(qcc->lwork * sizeof(double));
    if (qcc->work == NULL)
    {
        free_quad_cover(&qcc);
        return NULL;
    }

    for (i = 0; i < 2 * gp->n; ++i)
    {
        (qcc->labels)[(gp->perm)[i]].same_interval =
            ((i < gp->k) == ((gp->twin)[i] < gp->k));
        (qcc->intervals)[i].lab = qcc->labels + (gp->perm)[i];
        if ((i == 0) || (i == gp->k))
            (qcc->intervals)[i].prev = NULL;
        else
            (qcc->intervals)[i].prev = qcc->intervals + i - 1;

        if ((i == gp->k - 1) || (i == 2 * gp->n - 1))
            (qcc->intervals)[i].next = NULL;
        else
            (qcc->intervals)[i].next = qcc->intervals + i + 1;

        (qcc->intervals)[i].orientation = 1;
        if (i < gp->k)
        {
            if ((gp->twin)[i] < i)
                (qcc->intervals)[i].orientation = -1;
        }
        else
        {
            if (((gp->twin)[i] < (int) (gp->k)) || ((gp->twin)[i] > i))
                (qcc->intervals)[i].orientation = -1;
        }

        (qcc->intervals)[i].twin = (qcc->intervals) + (gp->twin)[i];
        (qcc->intervals)[i].is_top = i < gp->k;
        (qcc->intervals)[i].give_name = ((qcc->intervals)[i].orientation == 1
                                         && i < gp->k)
            || ((qcc->intervals)[i].orientation == -1 && i >= gp->k);
    }
    qcc->top = qcc->intervals + gp->k - 1;
    qcc->bot = qcc->intervals + 2 * gp->n - 1;

    qcc->perm_one = (size_t *) malloc(degree * sizeof(size_t));
    qcc->perm_two = (size_t *) malloc(degree * sizeof(size_t));
    qcc->perm_buffer = (size_t *) malloc(degree * sizeof(size_t));
    if (qcc->perm_one == NULL || qcc->perm_two == NULL
        || qcc->perm_buffer == NULL)
    {
        free_quad_cover(&qcc);
        return NULL;
    }

    return qcc;
}

/* TODO: inline troubles*/
int
give_name(interval * inter)
{
    return ((inter->orientation == 1 && inter->is_top)
            || ((inter->orientation == -1 && !inter->is_top)));
}


int
renormalize_length_quad_cover(quad_cover * qcc)
/* reset the length in the good subspace if needed */
/* warning: qcc->length should be 1                */
{
    long double ltop = 0., lbot = 0., lltop = 0., llbot = 0., length;
    interval *i;
    size_t j;

    i = qcc->top;
    while (i != NULL)
    {
        if (i->lab->same_interval)
            lltop += i->lab->length;
        ltop += i->lab->length;
        i = i->prev;
    }
    i = qcc->bot;
    while (i != NULL)
    {
        if (i->lab->same_interval)
            llbot += i->lab->length;
        lbot += i->lab->length;
        i = i->prev;
    }
    length = (lbot + ltop) / 2;

    /* rescale in order to have length 1 */
    for (j = 0; j < qcc->nb_labels; ++j)
        (qcc->labels)[j].length /= length;
    qcc->length = 1;

    /* now if ltop and lbot are two far apart we project */
    if (((lbot - ltop) / (lbot + ltop) > EPSILON_LENGTH_PROJECTION)
        || ((ltop - lbot) / (ltop + lbot) > EPSILON_LENGTH_PROJECTION))
    {
        ltop /= length;
        lbot /= length;
        lltop /= length;
        llbot /= length;
        /* we modify the length */
        length = 1 + (1 - ltop) / lltop;
        if (length < 0)
            return LYAPUNOV_ERROR_RENORMALIZATION;
        i = qcc->top;
        while (i != NULL)
        {
            if ((i->orientation == -1) && (i->lab->same_interval))
                i->lab->length *= length;
            i = i->prev;
        }
        length = 1 + (1 - lbot) / llbot;
        if (length < 0)
            return LYAPUNOV_ERROR_RENORMALIZATION;
        i = qcc->bot;
        while (i != NULL)
        {
            if ((i->orientation == -1) && (i->lab->same_interval))
                i->lab->length *= length;
            i = i->prev;
        }
    }

    return LYAPUNOV_SUCCESS;
}

void
set_lengths(quad_cover * qcc, long double *lengths)
{
    size_t i;

    for (i = 0; i < qcc->nb_labels; ++i)
        (qcc->labels)[i].length = (long double) lengths[i];
    qcc->length = 0;
    for (i = 0; i < 2 * qcc->nb_labels; ++i)
        qcc->length += (qcc->intervals)[i].lab->length;
    qcc->length /= 2;
}

int
set_random_lengths_quad_cover(quad_cover * qcc)
{
    interval *i;
    size_t j, nb_odd_top = 0, nb_odd_bot = 0;

    qcc->length = 0.;
    for (j = 0; j < qcc->nb_labels; j++)
        (qcc->labels)[j].length = 0;

    i = qcc->top;
    while (i != NULL)
    {
        nb_odd_top += i->lab->same_interval;
        i = i->prev;
    }
    i = qcc->bot;
    while (i != NULL)
    {
        nb_odd_bot += i->lab->same_interval;
        i = i->prev;
    }

    i = qcc->top;
    while (i != NULL)
    {
        if (i->lab->same_interval)
            i->lab->length +=
                ((nb_odd_top + nb_odd_bot) * lyapunov_rng_long_double(&qcc->rng)) / (2 * nb_odd_top);
        else
            i->lab->length = lyapunov_rng_long_double(&qcc->rng);
        qcc->length += i->lab->length;
        i = i->prev;
    }

    i = qcc->bot;
    while (i != NULL)
    {
        if (i->lab->same_interval)
            i->lab->length +=
                ((nb_odd_top + nb_odd_bot) * lyapunov_rng_long_double(&qcc->rng)) / (2 * nb_odd_bot);
        else
            i->lab->length = lyapunov_rng_long_double(&qcc->rng);
        qcc->length += i->lab->length;
        i = i->prev;
    }

    return renormalize_length_quad_cover(qcc);
}

int
randomize_length_quad_cover(quad_cover * qcc)
{
    qcc->top->lab->length += ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x4000000000000;  // we divide by 2^50 ~ 10^16
    qcc->bot->lab->length += ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x4000000000000;
    return renormalize_length_quad_cover(qcc);
}

void
seed_quad_cover(quad_cover * qcc, uint64_t seed, uint64_t experiment)
{
    lyapunov_rng_seed(&qcc->rng, seed, experiment);
}

void
free_quad_cover(quad_cover ** qcc)
/* the value of *qcc is modified in order to prevent double free */
{
    size_t i;

    if (*qcc != NULL)
    {
        if ((*qcc)->intervals != NULL)
        {
            free((*qcc)->intervals);
            (*qcc)->intervals = NULL;
        }

        if ((*qcc)->v_buffer != NULL)
        {
            free((*qcc)->v_buffer);
            (*qcc)->v_buffer = NULL;
        }

        /* the vectors of the labels and buffer are slices of v_storage */
        if ((*qcc)->v_storage != NULL)
        {
            free((*qcc)->v_storage);
            (*qcc)->v_storage = NULL;
            (*qcc)->buffer = NULL;
            for (i = 0; i < (*qcc)->nb_labels; ++i)
                ((*qcc)->labels)[i].v = NULL;
        }

        if ((*qcc)->tau != NULL)
        {
            free((*qcc)->tau);
            (*qcc)->tau = NULL;
        }

        if ((*qcc)->scal != NULL)
        {
            free((*qcc)->scal);
            (*qcc)->scal = NULL;
        }

        if ((*qcc)->scal_new != NULL)
        {
            free((*qcc)->scal_new);
            (*qcc)->scal_new = NULL;
        }

        if ((*qcc)->work != NULL)
        {
            free((*qcc)->work);
            (*qcc)->work = NULL;
        }

        if ((*qcc)->labels != NULL)
        {
            free((*qcc)->labels);
            (*qcc)->labels = NULL;
        }

        if ((*qcc)->perm_one != NULL)
        {
            free((*qcc)->perm_one);
            (*qcc)->perm_one = NULL;
        }

        if ((*qcc)->perm_two != NULL)
        {
            free((*qcc)->perm_two);
            (*qcc)->perm_two = NULL;
        }


        if ((*qcc)->perm_buffer != NULL)
        {
            free((*qcc)->perm_buffer);
            (*qcc)->perm_buffer = NULL;
        }

        free(*qcc);
        *qcc = NULL;
    }
}

void
print_quad_cover(quad_cover * qcc)
{
    interval *i;
    size_t j, n;

    i = qcc->top;
    while (i->prev != NULL)
        i = i->prev;
    while (i != NULL)
    {
        if (i->orientation == 1)
            printf(" ");
        else
            printf("-");
        printf("%zu ", i->lab - qcc->labels);
        i = i->next;
    }
    printf("\n");

    i = qcc->bot;
    while (i->prev != NULL)
        i = i->prev;
    while (i != NULL)
    {
        if (i->orientation == 1)
            printf(" ");
        else
            printf("-");
        printf("%zu ", i->lab - qcc->labels);
        i = i->next;
    }

    printf("\nlengths:");
    for (j = 0; j < qcc->nb_labels; ++j)
    {
        for (n = 0; n < qcc->degree; ++n)
            printf(" %Lf", (qcc->labels)[j].length);
        printf("\n");
    }

    /* printf("\npermutation:"); */
    /* for(j=0; j < qcc->nb_labels; ++j){ */
    /*   for(n=0; n < qcc->degree; ++n) */
    /*     printf(" %d", (qcc->labels)[j].sigma[n]); */
    /*   printf("\n"); */
    /* } */

    printf("\n");
}


void
rauzy_induction_H_plus_quad_cover(quad_cover * qcc)
/* perform one step of Rauzy induction                                  */
/* v should have dimension (nb_vectors) x (qcc->degree * qcc->nb_labels) */
{
    interval *win, *los, *win_twin;
    interval **los_ptr;
    size_t jlos, jwin;          /* index of los and win in the matrix */
    size_t i, k;
    double *tmp;
    int debug = 0, debug_ = 0;

    if (qcc->top->lab->length > qcc->bot->lab->length)
    {
        win = qcc->top;
        los = qcc->bot;
        los_ptr = &(qcc->bot);
    }
    else
    {
        win = qcc->bot;
        los = qcc->top;
        los_ptr = &(qcc->top);
    }

    /* Warning: los_ptr is intended to modify either qcc->top or qcc->bot */
    win_twin = win->twin;
    jlos = los->lab - qcc->labels;
    jwin = win->lab - qcc->labels;

    if (los->orientation == 1 && win->orientation == 1)
    {
        permutation(0, qcc->perm_one, qcc->degree);
        inverse_permutation(win->lab->sigma, qcc->perm_two, qcc->degree);
    }
    if (los->orientation == 1 && win->orientation == -1)
    {
        memcpy(qcc->perm_one, win->lab->sigma, qcc->degree * sizeof(size_t));
        memcpy(qcc->perm_two, win->lab->sigma, qcc->degree * sizeof(size_t));
    }
    if (los->orientation == -1 && win->orientation == 1)
    {
        inverse_permutation(los->lab->sigma, qcc->perm_one, qcc->degree);
        permutation(0, qcc->perm_two, qcc->degree);
    }
    if (los->orientation == -1 && win->orientation == -1)
    {
        inverse_permutation(los->lab->sigma, qcc->perm_buffer, qcc->degree);
        perm_product(win->lab->sigma, qcc->perm_buffer, qcc->perm_one,
                     qcc->degree);
        permutation(0, qcc->perm_two, qcc->degree);
    }

    if (debug_)
    {
        printf("win :%zu, %Lf      los :%zu, %Lf\ndiff : %Lf\n",
               win->lab - qcc->labels, win->lab->length,
               los->lab - qcc->labels, los->lab->length,
               win->lab->length - los->lab->length);
    }
    if (debug)
    {
        printf("perm:\n");
        print_permutation(qcc->perm_one, qcc->degree);
        print_permutation(qcc->perm_two, qcc->degree);
    }

    /* modify the length */
    win->lab->length -= los->lab->length;
    qcc->length -= los->lab->length;

    if (win->lab->same_interval)    /* win and its twin are on the same interval */
    {
        /* move los after win_twin */
        *los_ptr = los->prev;
        los->prev->next = NULL;
        los->prev = win_twin->prev;
        los->next = win_twin;
        if (win_twin->prev != NULL)
            win_twin->prev->next = los;
        win_twin->prev = los;

        /* modify the position */
        los->lab->same_interval = 1 - los->lab->same_interval;
    }
    else
    {
        /* move los before win_twin */
        if (win->twin != los->next)
        {
            *los_ptr = los->prev;
            los->prev->next = NULL;
            los->next = win_twin->next;
            los->prev = win_twin;
            if (win_twin->next != NULL)
                win_twin->next->prev = los;
            else
                *los_ptr = los;
            win_twin->next = los;
        }
    }

    /* apply KZ to the vectors */
    /* we put the result of KZ in qcc->buffer and then we switch the pointers */
    for (i = 0; i < qcc->nb_vectors; ++i)
    {
        for (k = 0; k < qcc->degree; ++k)
            /* recall: 0 <= i < nb_vectors, 0 <= j < nb_labels, 0 <= k < degree */
            /* elt at pos (i,j,k) is (qcc->labels)[j].v[i + nb_vectors * k]     */
        {
            (qcc->buffer)[i + qcc->nb_vectors * k] =
                (qcc->labels)[jwin].v[i + qcc->nb_vectors * k]
                +
                los->orientation * win->orientation * (qcc->labels)[jlos].v[i +
                                                                            qcc->
                                                                            nb_vectors
                                                                            *
                                                                            (qcc->
                                                                             perm_one
                                                                             [k])];
        }
        // switch qcc->labels[jlos] and qcc->buffer
    }
    tmp = qcc->buffer;
    qcc->buffer = (qcc->labels)[jwin].v;
    (qcc->labels)[jwin].v = tmp;

    for (i = 0; i < qcc->nb_vectors; ++i)
    {
        for (k = 0; k < qcc->degree; ++k)
            /* recall: 0 <= i < nb_vectors, 0 <= j < nb_labels, 0 <= k < degree */
            /* elt at pos (i,j,k) is (qcc->labels)[j].v[i + nb_vectors * k]     */
        {
            (qcc->buffer)[i + qcc->nb_vectors * k] =
                (qcc->labels)[jlos].v[i +
                                      qcc->nb_vectors * (qcc->perm_two[k])];
        }
    }
    // switch qcc->labels[jlos] and qcc->buffer
    tmp = qcc->buffer;
    qcc->buffer = (qcc->labels)[jlos].v;
    (qcc->labels)[jlos].v = tmp;


    /* modify the cover data                     */
    if (los->orientation == 1 && win->orientation == 1)
    {
        inverse_permutation(win->lab->sigma, qcc->perm_one, qcc->degree);
        memcpy(qcc->perm_two, los->lab->sigma, qcc->degree * sizeof(size_t));
        perm_product(qcc->perm_one, qcc->perm_two, los->lab->sigma,
                     qcc->degree);
    }
    if (los->orientation == 1 && win->orientation == -1)
    {
        memcpy(qcc->perm_two, los->lab->sigma, qcc->degree * sizeof(size_t));
        perm_product(win->lab->sigma, qcc->perm_two, los->lab->sigma,
                     qcc->degree);
    }
    if (los->orientation == -1 && win->orientation == 1)
    {
        perm_product(los->lab->sigma, win->lab->sigma, los->lab->sigma,
                     qcc->degree);
    }
    if (los->orientation == -1 && win->orientation == -1)
    {
        inverse_permutation(win->lab->sigma, qcc->perm_two, qcc->degree);
        perm_product(los->lab->sigma, qcc->perm_two, los->lab->sigma,
                     qcc->degree);
    }

    /*change beginning of loser interval */
    los = *los_ptr;
}


/* The parameters (half_iterations, half_time) of the half run of a run of */
/* at most nb_iterations steps stopped at the Teichmueller time            */
/* teichmueller_time (0 for no time): half the steps without a time, half  */
/* the time under the same cap with one. A half run that goes on runs the  */
/* run, since its loop condition implies the condition of the run.         */
static void
half_run_parameters(size_t nb_iterations, double teichmueller_time,
                    size_t * half_iterations, double *half_time)
{
    if (teichmueller_time > 0)
    {
        *half_iterations = nb_iterations;
        *half_time = teichmueller_time / 2;
    }
    else
    {
        *half_iterations = nb_iterations / 2;
        *half_time = 0;
    }
}

/* The loop condition of a run of at most nb_iterations steps stopped at */
/* the Teichmueller time teichmueller_time when it is positive, after i  */
/* steps and a Teichmueller time t                                       */
static inline int
run_goes_on(size_t i, double t, size_t nb_iterations,
            double teichmueller_time)
{
    return i < nb_iterations && (teichmueller_time <= 0
                                 || t < teichmueller_time);
}

/* The raw sums of top_lyapunov_exponents_H_plus at the current step, in   */
/* out (which may be theta): the terms of the orbit piece after the last   */
/* renormalization are added to the sums theta, which are not modified.    */
/* Each segment starts from a length 1 and a vector of L1 norm 1, so that  */
/* out[0] is minus the logarithm of the contraction of the length over the */
/* whole orbit piece and out[1] the logarithm of the growth of the L1 norm */
/* of the vector over the same piece.                                      */
static void
top_lyapunov_sums(quad_cover * qcc, double *theta, double *out)
{
    size_t j, k;
    double norm = 0;

    out[0] = theta[0] - logl(qcc->length);
    for (j = 0; j < qcc->nb_labels; ++j)
        for (k = 0; k < qcc->degree; ++k)
        {
            if ((qcc->labels)[j].v[k] > 0)
                norm += (qcc->labels)[j].v[k];
            else
                norm -= (qcc->labels)[j].v[k];
        }
    out[1] = theta[1] + log(norm);
}

/* The length below which the end sum theta0 - log(length) of a run whose  */
/* sum is theta0 at its last renormalization may reach the time t (0 for   */
/* no time), widened by a relative 2^-30 so that the rounding of the       */
/* exponential never hides a stop: the exact test is made below it.        */
static inline long double
top_stop_length(double theta0, double t)
{
    if (t <= 0)
        return 0;
    return expl((long double) theta0 - t) * (1 + 0x1p-30L);
}

/* The loop condition of top_lyapunov_exponents_H_plus after i steps: fewer */
/* than nb_iterations steps and, with a time t, an end sum out[0] of        */
/* top_lyapunov_sums (rounded to a double as there) below it               */
static inline int
top_goes_on(quad_cover * qcc, double theta0, size_t i, size_t nb_iterations,
            double t, long double stop_length)
{
    if (i >= nb_iterations)
        return 0;
    if (t <= 0 || qcc->length > stop_length)
        return 1;
    return (double) (theta0 - logl(qcc->length)) < t;
}

/* One step of top_lyapunov_exponents_H_plus: theta holds the two sums, */
/* nb_ren the number of renormalizations and kahan the two compensations */
/* of the Kahan summation when USE_KAHAN_SUMMATION is defined            */
static inline int
top_lyapunov_step(quad_cover * qcc, double *theta, size_t * nb_ren,
                  double *kahan)
{
    size_t j, k;
    double norm;
    int code;
#ifdef USE_KAHAN_SUMMATION
    double y, t;
#else
    (void) kahan;
#endif

    rauzy_induction_H_plus_quad_cover(qcc);

    if (qcc->length < 0.00001)
    {
#ifdef USE_KAHAN_SUMMATION
        y = -logl(qcc->length) - kahan[0];
        t = theta[0] + y;
        kahan[0] = (t - theta[0]) - y;
        theta[0] = t;
#else
        theta[0] -= logl(qcc->length);
#endif
        code = renormalize_length_quad_cover(qcc);
        if (code != LYAPUNOV_SUCCESS)
            return code;

        norm = 0;
        for (j = 0; j < qcc->nb_labels; ++j)
            for (k = 0; k < qcc->degree; ++k)
            {
                if ((qcc->labels)[j].v[k] > 0)
                    norm += (qcc->labels)[j].v[k];
                else
                    norm -= (qcc->labels)[j].v[k];
            }
        for (j = 0; j < qcc->nb_labels; ++j)
            for (k = 0; k < qcc->degree; ++k)
                (qcc->labels)[j].v[k] /= norm;
#ifdef USE_KAHAN_SUMMATION
        y = log(norm) - kahan[1];
        t = theta[1] + y;
        kahan[1] = (t - theta[1]) - y;
        theta[1] = t;
#else
        theta[1] += log(norm);
#endif
        if ((*nb_ren + 1) % 500 == 0)    // a bit of salt
        {
            qcc->top->lab->length +=
                ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x40000000000;
            qcc->bot->lab->length +=
                ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x40000000000;
        }

        *nb_ren += 1;
    }

    return LYAPUNOV_SUCCESS;
}

int
top_lyapunov_exponents_H_plus(quad_cover * qcc, size_t nb_iterations,
                              double teichmueller_time, double *theta,
                              double *theta_half, size_t * steps)
{
    size_t i = 0, nb_ren = 0, ren, limit;
    double limit_time;
    long double stop_length;
    double kahan[2] = {0, 0};
    int code, pass;

    code = set_random_lengths_quad_cover(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    code = set_random_vectors(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;

    theta[0] = theta[1] = 0;

    /* the half run, then the rest of the run, through a single call of the */
    /* step so that it is compiled once                                     */
    /* With a time, the run stops at the first step at which the end sum   */
    /* out[0] of top_lyapunov_sums reaches it. The length only shrinks     */
    /* between two renormalizations, so out[0] stays below the time while  */
    /* the length is above stop_length: the logarithm is taken only below  */
    /* it, and stop_length changes only with theta[0] or the time.         */
    half_run_parameters(nb_iterations, teichmueller_time, &limit, &limit_time);
    stop_length = top_stop_length(theta[0], limit_time);
    for (pass = 0; pass < 2; ++pass)
    {
        for (; top_goes_on(qcc, theta[0], i, limit, limit_time, stop_length);
             ++i)
        {
            ren = nb_ren;
            code = top_lyapunov_step(qcc, theta, &nb_ren, kahan);
            if (code != LYAPUNOV_SUCCESS)
                return code;
            if (nb_ren != ren)
                stop_length = top_stop_length(theta[0], limit_time);
        }
        if (pass == 0)
        {
            top_lyapunov_sums(qcc, theta, theta_half);
            steps[0] = i;
            limit = nb_iterations;
            limit_time = teichmueller_time;
            stop_length = top_stop_length(theta[0], limit_time);
        }
    }
    top_lyapunov_sums(qcc, theta, theta);
    steps[1] = i;

    return LYAPUNOV_SUCCESS;
}


/* Orthogonalize the vectors of lyapunov_exponents_H_plus when theta[0]  */
/* has grown by at least orthogonalization_time since last_time, the     */
/* value of theta[0] at their last orthogonalization; pending tells      */
/* whether the vectors moved since then                                  */
static int
orthogonalize_vectors_due(quad_cover * qcc, double *theta,
                          double orthogonalization_time, double *last_time,
                          int *pending)
{
    int code;

    if (theta[0] - *last_time < orthogonalization_time)
        return LYAPUNOV_SUCCESS;
    code = orthogonalize_vectors(qcc, theta);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    *last_time = theta[0];
    *pending = 0;
    return LYAPUNOV_SUCCESS;
}

/* One step of lyapunov_exponents_H_plus: theta holds the nb_vectors + 1 */
/* sums, nb_ren the number of renormalizations, and last_time and        */
/* pending the state of orthogonalize_vectors_due                        */
static int
lyapunov_step_plain(quad_cover * qcc, double *theta, size_t * nb_ren,
                    double orthogonalization_time, double *last_time,
                    int *pending)
{
    int code;

    rauzy_induction_H_plus_quad_cover(qcc);
    *pending = 1;

    if (qcc->length < 0.001)
    {
        theta[0] -= logl(qcc->length);
        code = renormalize_length_quad_cover(qcc);
        if (code != LYAPUNOV_SUCCESS)
            return code;
        code = orthogonalize_vectors_due(qcc, theta, orthogonalization_time,
                                         last_time, pending);
        if (code != LYAPUNOV_SUCCESS)
            return code;

        if ((*nb_ren + 1) % 500 == 0)    // a bit of salt
        {
            qcc->top->lab->length +=
                ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x40000000000;
            qcc->bot->lab->length +=
                ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x40000000000;
        }

        *nb_ren += 1;
    }
    theta[0] -= logl(qcc->length);
    code = renormalize_length_quad_cover(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    return orthogonalize_vectors_due(qcc, theta, orthogonalization_time,
                                     last_time, pending);
}

int
lyapunov_exponents_H_plus(quad_cover * qcc, size_t nb_iterations,
                          double teichmueller_time,
                          double orthogonalization_time, double *theta,
                          double *theta_half, size_t * steps)
{
    size_t i, nb_ren = 0, limit;
    double limit_time, last_time = 0.;
    int code, pass, pending = 0;

    code = set_random_lengths_quad_cover(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    code = set_random_vectors(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;

    for (i = 0; i < qcc->nb_vectors + 1; ++i)
        theta[i] = 0.;

    /* the half run, then the rest of the run, through a single call of the */
    /* step so that it is compiled once                                     */
    half_run_parameters(nb_iterations, teichmueller_time, &limit, &limit_time);
    i = 0;
    for (pass = 0; pass < 2; ++pass)
    {
        for (; run_goes_on(i, theta[0], limit, limit_time); ++i)
        {
            code = lyapunov_step_plain(qcc, theta, &nb_ren,
                                       orthogonalization_time, &last_time,
                                       &pending);
            if (code != LYAPUNOV_SUCCESS)
                return code;
        }
        /* the raw sums hold the growth of the vectors up to this step */
        if (pending)
        {
            code = orthogonalize_vectors_due(qcc, theta, 0., &last_time, &pending);
            if (code != LYAPUNOV_SUCCESS)
                return code;
        }
        if (pass == 0)
        {
            memcpy(theta_half, theta, (qcc->nb_vectors + 1) * sizeof(double));
            steps[0] = i;
            limit = nb_iterations;
            limit_time = teichmueller_time;
        }
    }
    steps[1] = i;

    return LYAPUNOV_SUCCESS;
}


/* Orthogonalize, then project, the vectors of lyapunov_exponents_isotypic */
/* when theta[0] has grown by at least orthogonalization_time since        */
/* last_time, the value of theta[0] at their last orthogonalization;       */
/* pending tells whether the vectors moved since then                      */
static int
orthogonalize_iso_due(quad_cover * qcc, double *theta, size_t nb_char,
                      size_t * dimensions, double *proj,
                      double orthogonalization_time, double *last_time,
                      int *pending)
{
    int code;

    if (theta[0] - *last_time < orthogonalization_time)
        return LYAPUNOV_SUCCESS;
    code = orthogonalize_iso(qcc, theta, nb_char, dimensions);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    project_isotypic(qcc, nb_char, dimensions, proj);
    *last_time = theta[0];
    *pending = 0;
    return LYAPUNOV_SUCCESS;
}

/* One step of lyapunov_exponents_isotypic: theta holds the nb_vectors + 1 */
/* sums, nb_ren the number of renormalizations, and last_time and pending  */
/* the state of orthogonalize_iso_due                                      */
static int
lyapunov_step_iso(quad_cover * qcc, double *theta, size_t * nb_ren,
                  size_t nb_char, size_t * dimensions, double *proj,
                  double orthogonalization_time, double *last_time,
                  int *pending)
{
    int code;

    rauzy_induction_H_plus_quad_cover(qcc);
    *pending = 1;

    if (qcc->length < 0.001)
    {
        theta[0] -= logl(qcc->length);
        code = renormalize_length_quad_cover(qcc);
        if (code != LYAPUNOV_SUCCESS)
            return code;

        code = orthogonalize_iso_due(qcc, theta, nb_char, dimensions, proj,
                                     orthogonalization_time, last_time,
                                     pending);
        if (code != LYAPUNOV_SUCCESS)
            return code;

        if ((*nb_ren + 1) % 500 == 0)    // a bit of salt
        {
            qcc->top->lab->length +=
                ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x40000000000;
            qcc->bot->lab->length +=
                ((long double) (.5 - lyapunov_rng_double(&qcc->rng))) / 0x40000000000;
        }

        *nb_ren += 1;
    }
    theta[0] -= logl(qcc->length);
    code = renormalize_length_quad_cover(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    return orthogonalize_iso_due(qcc, theta, nb_char, dimensions, proj,
                                 orthogonalization_time, last_time, pending);
}

int
lyapunov_exponents_isotypic(quad_cover * qcc, size_t nb_iterations,
                            double teichmueller_time,
                            double orthogonalization_time, double *theta,
                            double *theta_half, size_t * steps,
                            size_t nb_char, size_t * dimensions,
                            double *proj)
{
    size_t i, nb_ren = 0, limit;
    double limit_time, last_time = 0.;
    int code, pass, pending = 0;

    code = set_random_lengths_quad_cover(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    code = set_random_vectors(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;


    project_isotypic(qcc, nb_char, dimensions, proj);
    code = orthogonalize_iso(qcc, theta, nb_char, dimensions);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    code = check_orthogonality_iso(qcc, nb_char, dimensions);
    if (code != LYAPUNOV_SUCCESS)
        return code;

    for (i = 0; i < qcc->nb_vectors + 1; ++i)
        theta[i] = 0.;

    /* the half run, then the rest of the run, through a single call of the */
    /* step so that it is compiled once                                     */
    half_run_parameters(nb_iterations, teichmueller_time, &limit, &limit_time);
    i = 0;
    for (pass = 0; pass < 2; ++pass)
    {
        for (; run_goes_on(i, theta[0], limit, limit_time); ++i)
        {
            code = lyapunov_step_iso(qcc, theta, &nb_ren, nb_char,
                                     dimensions, proj, orthogonalization_time,
                                     &last_time, &pending);
            if (code != LYAPUNOV_SUCCESS)
                return code;
        }
        /* the raw sums hold the growth of the vectors up to this step */
        if (pending)
        {
            code = orthogonalize_iso_due(qcc, theta, nb_char, dimensions,
                                         proj, 0., &last_time, &pending);
            if (code != LYAPUNOV_SUCCESS)
                return code;
        }
        if (pass == 0)
        {
            memcpy(theta_half, theta, (qcc->nb_vectors + 1) * sizeof(double));
            steps[0] = i;
            limit = nb_iterations;
            limit_time = teichmueller_time;
        }
    }
    steps[1] = i;

    return LYAPUNOV_SUCCESS;
}
