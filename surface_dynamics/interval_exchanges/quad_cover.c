/* computing Lyapunov exponents in H^+ */

#include <float.h>
#include <limits.h>

#include "lyapunov_exponents.h"


/* TODO: the bounds on the lengths (the tests below and
   LENGTH_ERROR_TOLERANCE) are absolute, so they hold only right after a
   renormalization of the lengths, the runs letting the total length fall
   between two renormalizations; and no run calls this function. */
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
    qcc->zorich_perm = NULL;
    qcc->zorich_window = NULL;
    qcc->zorich_count = NULL;
    qcc->zorich_prefix = NULL;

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

    qcc->zorich_perm = (size_t *) malloc(5 * degree * sizeof(size_t));
    qcc->zorich_window = (double *) malloc((degree + 1) * nb_vectors * sizeof(double));
    qcc->zorich_count = (size_t *) malloc(2 * gp->n * sizeof(size_t));
    qcc->zorich_prefix = (long double *) malloc(2 * gp->n * sizeof(long double));
    if (qcc->zorich_perm == NULL || qcc->zorich_window == NULL
        || qcc->zorich_count == NULL || qcc->zorich_prefix == NULL)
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
/* divide the lengths by the mean of the totals of the two lines, whatever  */
/* their scale, set qcc->length to 1, and project the lengths when the two  */
/* lines differ by more than EPSILON_LENGTH_PROJECTION (relative)           */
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

        free((*qcc)->zorich_perm);
        (*qcc)->zorich_perm = NULL;
        free((*qcc)->zorich_window);
        (*qcc)->zorich_window = NULL;
        free((*qcc)->zorich_count);
        (*qcc)->zorich_count = NULL;
        free((*qcc)->zorich_prefix);
        (*qcc)->zorich_prefix = NULL;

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


/* The Zorich step: the run of Rauzy steps of one winner w at once.         */
/*                                                                           */
/* The four cases of the orientations in rauzy_induction_H_plus_quad_cover   */
/* are one rule. With s = sigma_w^-1 when w has orientation +1, s = sigma_w  */
/* when it has -1, and d = 0, resp. 1, a loser y of label x and orientation  */
/* o_y adds eps U_y[s^d] to the vectors of w, eps = o_y o_w, where           */
/* U_y = V_x (o_y = +1) or V_x[sigma_x^-1] (o_y = -1) and V[p] is the gather */
/* whose row k is the row p[k] of V; then V_x <- V_x[s] and                  */
/* sigma_x <- sigma_x o s (o_y = +1), or sigma_x <- s^-1 o sigma_x           */
/* (o_y = -1), with (p o q)[k] = p[q[k]]. Along the run w, sigma_w and s do  */
/* not move, so that the loss number t = 0, 1, ... of a loser adds           */
/* eps U_y[s^(t + d)], U_y taken at the start of the run, and after a losses */
/* of its interval +1 and b of its interval -1 a label has                   */
/* V_x <- V_x[s^a] and sigma_x <- s^-b o sigma_x o s^a: the losses of the    */
/* two intervals of a label commute in this form.                            */


/* Fill the buffers of the cycles of s = qcc->zorich_perm[0..degree): the    */
/* cycles listed one after the other, and for each sheet the start and the   */
/* length of its cycle in that list and its position in it.                  */
static void
zorich_cycles(quad_cover * qcc)
{
    size_t degree = qcc->degree;
    size_t *s = qcc->zorich_perm;
    size_t *cycle = s + degree, *start = s + 2 * degree;
    size_t *length = s + 3 * degree, *position = s + 4 * degree;
    size_t x, y, top = 0, first, len;

    for (x = 0; x < degree; ++x)
        length[x] = 0;
    for (x = 0; x < degree; ++x)
    {
        if (length[x] != 0)
            continue;
        first = top;
        y = x;
        do
        {
            position[y] = top - first;
            start[y] = first;
            length[y] = 1;
            cycle[top++] = y;
            y = s[y];
        }
        while (y != x);
        len = top - first;
        for (y = first; y < top; ++y)
            length[cycle[y]] = len;
    }
}

/* out <- s^t, or s^-t when inverse is set, from the cycles of s */
static void
zorich_power(quad_cover * qcc, size_t t, int inverse, size_t * out)
{
    size_t degree = qcc->degree;
    size_t *s = qcc->zorich_perm;
    size_t *cycle = s + degree, *start = s + 2 * degree;
    size_t *length = s + 3 * degree, *position = s + 4 * degree;
    size_t x, len, shift;

    for (x = 0; x < degree; ++x)
    {
        len = length[x];
        shift = t % len;
        if (inverse)
            shift = len - shift;
        out[x] = cycle[start[x] + (position[x] + shift) % len];
    }
}

/* fmal(x, y, z), correctly rounded. On the x87 extended format the fmal of */
/* the libm spends most of its time switching the rounding mode and the     */
/* exception flags; this is its algorithm without the switches: Dekker's     */
/* exact product x y = m1 + m2, Knuth's exact sum z + m1 = a1 + a2, then     */
/* a1 + v with v = a2 + m2 rounded to odd (Boldo and Melquiond, Emulation of */
/* FMA and correctly rounded sums: proved algorithms using rounding to odd,  */
/* IEEE Trans. Comput. 57(4), 2008). The rounding to odd is taken from the   */
/* sum rounded to nearest and its exact error instead of the rounding mode:  */
/* an inexact even sum is replaced by its neighbour on the side of the exact */
/* value, which is odd. The bounds 2^-8000 and 2^8000 on the operands keep   */
/* every intermediate value, the errors included, a normal number, where the */
/* algorithm is exact; outside them, and on other formats, fmal itself.     */
#if (defined(__x86_64__) || defined(__i386__)) && LDBL_MANT_DIG == 64 \
    && LDBL_MAX_EXP == 16384
typedef struct {
    uint64_t mantissa;          /* the explicit integer bit is bit 63 */
    uint16_t sign_exponent;
} x87_bits;

static inline int
fma_in_range(long double x)
{
    long double a = fabsl(x);

    return x == 0 || (a >= 0x1p-8000L && a <= 0x1p8000L);
}

static inline long double
zorich_fma(long double x, long double y, long double z)
{
    const long double split = 0x1p32L + 1;
    long double x1, y1, x2, y2, m1, m2, a1, a2, t1, t2, u, err;
    x87_bits bits;

    if (!(fma_in_range(x) && fma_in_range(y) && fma_in_range(z)))
        return fmal(x, y, z);
    /* a zero operand leaves one rounding, with the signs of zeros of fmal */
    if (x == 0 || y == 0 || z == 0)
        return x * y + z;

    x1 = x * split;
    y1 = y * split;
    m1 = x * y;
    x1 = (x - x1) + x1;
    y1 = (y - y1) + y1;
    x2 = x - x1;
    y2 = y - y1;
    m2 = (((x1 * y1 - m1) + x1 * y2) + x2 * y1) + x2 * y2;

    a1 = z + m1;
    t1 = a1 - z;
    t2 = a1 - t1;
    t1 = m1 - t1;
    t2 = z - t2;
    a2 = t1 + t2;
    if (a1 == 0 && m2 == 0)
        return z + m1;

    u = a2 + m2;
    t1 = u - a2;
    t2 = u - t1;
    err = (a2 - t2) + (m2 - t1);
    if (err != 0)
    {
        memcpy(&bits, &u, sizeof(bits));
        if ((bits.mantissa & 1) == 0)
        {
            if ((err > 0) == (u > 0))
                bits.mantissa |= 1;
            else if (bits.mantissa == UINT64_C(0x8000000000000000))
            {
                /* a power of two: the neighbour towards zero is the */
                /* largest number of the binade below                */
                bits.mantissa = UINT64_MAX;
                bits.sign_exponent -= 1;
            }
            else
                bits.mantissa -= 1;
            memcpy(&u, &bits, sizeof(bits));
        }
    }
    return a1 + u;
}
#else
static inline long double
zorich_fma(long double x, long double y, long double z)
{
    return fmal(x, y, z);
}
#endif

int
zorich_plan(quad_cover * qcc, zorich_block * block)
{
    interval *y, *stop;
    long double W, L, q, rest, acc = 0;
    long double *P = qcc->zorich_prefix;
    size_t i = 0, r, qq, e;

    block->win_top = qcc->top->lab->length > qcc->bot->lab->length;
    block->win = block->win_top ? qcc->top : qcc->bot;
    block->case_b = block->win->lab->same_interval;
    block->tie = 0;
    block->q = 0;
    block->r = 0;
    block->lap_length = 0;
    block->done = 0;
    block->prefix = P;
    W = block->win->lab->length;

    /* the losers from the rightmost, their prefix sums while they stay      */
    /* below W: the run ends at the first loser that would reach W, so that  */
    /* a short run reads only its n + 1 first losers; in case A the losers   */
    /* end at the twin of the winner, in case B at the end of the line       */
    y = block->win_top ? qcc->bot : qcc->top;
    stop = block->case_b ? NULL : block->win->twin;
    P[0] = 0;
    while (y != stop)
    {
        P[i + 1] = acc + y->lab->length;
        if (P[i + 1] >= W)
        {
            block->n = block->e = i;
            block->tie = P[i + 1] == W;
            return LYAPUNOV_SUCCESS;
        }
        acc = P[i + 1];
        ++i;
        y = y->prev;
    }

    /* case B: the line of the winner holds the winner and its twin, so that */
    /* with totals X >= 2 W and Y that differ by less than a third of X + Y  */
    /* the line of the losers is longer than W, Y > X / 2                    */
    if (block->case_b)
        return LYAPUNOV_ERROR_RENORMALIZATION;
    if (i == 0)
        return LYAPUNOV_ERROR_ARGUMENT;

    /* case A, a whole lap below W: q = floor(W / L) laps, corrected so that  */
    /* 0 <= rest < L for the rest W - q L computed with one rounding (fmal), */
    /* then e more losers whose prefix sums stay below the rest              */
    r = i;
    L = acc;
    q = floorl(W / L);
    /* below 1 / LDBL_EPSILON the integers are exact long doubles, so that  */
    /* q - 1 and q + 1 move q and the corrections end; the negated test     */
    /* also refuses a NaN length, before the conversion of q to size_t      */
    if (!(q < (long double) (SIZE_MAX / r) && q < 1 / LDBL_EPSILON))
        return LYAPUNOV_ERROR_ARGUMENT;
    if (q < 1)
        q = 1;
    rest = zorich_fma(-q, L, W);
    while (rest < 0 && q > 1)
    {
        q -= 1;
        rest = zorich_fma(-q, L, W);
    }
    while (rest >= L)
    {
        q += 1;
        rest = zorich_fma(-q, L, W);
    }
    if (q >= (long double) (SIZE_MAX / r))
        return LYAPUNOV_ERROR_ARGUMENT;
    qq = (size_t) q;
    block->r = r;
    block->lap_length = L;

    if (rest == 0)
    {
        /* q laps leave a zero length: the last step of the last lap is a tie */
        block->tie = 1;
        block->n = qq * r - 1;
        block->q = qq - 1;
        block->e = r - 1;
        return LYAPUNOV_SUCCESS;
    }
    e = 0;
    while (P[e + 1] < rest)
        ++e;
    block->tie = P[e + 1] == rest;
    block->n = qq * r + e;
    block->q = qq;
    block->e = e;
    return LYAPUNOV_SUCCESS;
}

long double
zorich_taken(const zorich_block * block, size_t j)
{
    if (block->r == 0)
        return block->prefix[j];
    return zorich_fma((long double) (j / block->r), block->lap_length,
                      block->prefix[j % block->r]);
}

int
zorich_finish(quad_cover * qcc, const zorich_block * block)
{
    long double taken, W;

    /* the lengths move by the whole block: the order of the intervals must */
    /* be that of the n steps                                               */
    if (block->done != block->n)
        return LYAPUNOV_ERROR_ARGUMENT;
    taken = zorich_taken(block, block->n);
    W = block->win->lab->length;
    /* The length left to the winner is the rest of zorich_plan, W - q L     */
    /* with one rounding, minus the prefix sum of the e losers beyond the    */
    /* laps: zorich_plan found that sum strictly below the rest, so that the */
    /* difference is positive. W minus the rounded s_n may instead be zero  */
    /* or negative when the rest is below the rounding of q L, a zero length */
    /* that the next zorich_plan cannot handle.                              */
    if (block->r == 0)
        block->win->lab->length = W - block->prefix[block->n];
    else
        block->win->lab->length = zorich_fma(-(long double) block->q,
                                             block->lap_length, W)
            - block->prefix[block->e];
    qcc->length -= taken;
    return LYAPUNOV_SUCCESS;
}

/* Add eps U_y[p] to the rows of w: row k of y's label read at p[k], or at */
/* sigma_x^-1[p[k]] (in inv, filled by the caller) for orientation -1      */
static inline void
zorich_add_gather(quad_cover * qcc, double *vw, interval * y, double eps,
                  const size_t * p, const size_t * inv)
{
    size_t m = qcc->nb_vectors, k, i, row;
    double *vx = y->lab->v;

    for (k = 0; k < qcc->degree; ++k)
    {
        row = y->orientation == 1 ? p[k] : inv[p[k]];
        for (i = 0; i < m; ++i)
            vw[i + m * k] += eps * vx[i + m * row];
    }
}

int
zorich_apply(quad_cover * qcc, zorich_block * block, size_t j)
{
    interval *w = block->win, *twin = w->twin, *first, *y, *next;
    interval **los_ptr = block->win_top ? &(qcc->bot) : &(qcc->top);
    size_t degree = qcc->degree, m = qcc->nb_vectors;
    size_t *s = qcc->zorich_perm, *count = qcc->zorich_count;
    double *vw = w->lab->v, *U = qcc->buffer, *P = qcc->zorich_window;
    double *tmp, eps, laps_d;
    size_t q, e, r = 0, nb, i, k, c, x, a, b, len, laps, rem, pos, hi;
    size_t d = w->orientation == 1 ? 0 : 1;

    if (j > block->n - block->done)
        return LYAPUNOV_ERROR_ARGUMENT;
    if (j == 0)
        return LYAPUNOV_SUCCESS;

    /* the laps q and the losers e beyond them: in case A walk at most j     */
    /* intervals towards the twin of w to learn whether a lap fits in j       */
    first = *los_ptr;
    if (block->case_b)
    {
        q = 0;
        e = j;
        nb = j;
    }
    else
    {
        y = first;
        while (y != twin && r < j)
        {
            ++r;
            y = y->prev;
        }
        if (y == twin)
        {
            if (r == 0)
                return LYAPUNOV_ERROR_ARGUMENT;
            q = j / r;
            e = j % r;
            nb = r;
        }
        else
        {
            q = 0;
            e = j;
            nb = j;
        }
    }

    if (degree == 1)
    {
        /* the identity, its cycle and the positions in it, and the inverse */
        /* of the sheet permutation of every loser                          */
        s[0] = s[1] = s[2] = s[4] = 0;
        s[3] = 1;
        qcc->perm_buffer[0] = 0;
    }
    else
    {
        if (w->orientation == 1)
            inverse_permutation(w->lab->sigma, s, degree);
        else
            memcpy(s, w->lab->sigma, degree * sizeof(size_t));
        zorich_cycles(qcc);
    }

    /* the losses of each interval of the nb losers touched */
    for (i = 0, y = first; i < nb; ++i, y = y->prev)
    {
        x = y->lab - qcc->labels;
        count[2 * x] = count[2 * x + 1] = 0;
    }
    for (i = 0, y = first; i < nb; ++i, y = y->prev)
    {
        x = y->lab - qcc->labels;
        count[2 * x + (y->orientation == -1)] += q + (i < e);
    }

    /* q laps: the vectors of w get sum_{t = d}^{d + q - 1} U[s^t] with U   */
    /* the sum of eps U_y over the r losers, along each cycle of s of length */
    /* len q / len times the sum of the cycle plus a window of q % len       */
    /* terms, a difference of two prefix sums: O(r + 1) gathers whatever q   */
    if (q > 0)
    {
        for (k = 0; k < degree * m; ++k)
            U[k] = 0;
        for (k = 0; k < degree; ++k)
            qcc->perm_one[k] = k;
        for (i = 0, y = first; i < r; ++i, y = y->prev)
        {
            eps = y->orientation * w->orientation;
            if (y->orientation == -1 && degree > 1)
                inverse_permutation(y->lab->sigma, qcc->perm_buffer, degree);
            zorich_add_gather(qcc, U, y, eps, qcc->perm_one, qcc->perm_buffer);
        }
        for (c = 0; c < degree; c += len)
        {
            len = s[3 * degree + s[degree + c]];
            for (i = 0; i < m; ++i)
                P[i] = 0;
            for (k = 0; k < len; ++k)
            {
                x = s[degree + c + k];
                for (i = 0; i < m; ++i)
                    P[i + m * (k + 1)] = P[i + m * k] + U[i + m * x];
            }
            laps = q / len;
            laps_d = (double) laps;
            rem = q % len;
            for (k = 0; k < len; ++k)
            {
                x = s[degree + c + k];
                pos = (k + d) % len;
                hi = pos + rem;
                for (i = 0; i < m; ++i)
                {
                    if (hi <= len)
                        vw[i + m * x] += laps_d * P[i + m * len]
                            + (P[i + m * hi] - P[i + m * pos]);
                    else
                        vw[i + m * x] += laps_d * P[i + m * len]
                            + (P[i + m * len] - P[i + m * pos])
                            + P[i + m * (hi - len)];
                }
            }
        }
    }

    /* the loss number q of the first e losers: eps U_y[s^(q + d)] */
    if (e > 0)
    {
        if (degree == 1)
            qcc->perm_one[0] = 0;
        else
            zorich_power(qcc, q + d, 0, qcc->perm_one);
        for (i = 0, y = first; i < e; ++i, y = y->prev)
        {
            eps = y->orientation * w->orientation;
            if (y->orientation == -1 && degree > 1)
                inverse_permutation(y->lab->sigma, qcc->perm_buffer, degree);
            zorich_add_gather(qcc, vw, y, eps, qcc->perm_one, qcc->perm_buffer);
        }
    }

    /* each label of the losers, once: V_x <- V_x[s^a] through buffer, and  */
    /* sigma_x <- s^-b o sigma_x o s^a                                       */
    for (i = 0, y = first; i < nb; ++i, y = y->prev)
    {
        x = y->lab - qcc->labels;
        a = count[2 * x];
        b = count[2 * x + 1];
        if (a == 0 && b == 0)
            continue;
        count[2 * x] = count[2 * x + 1] = 0;
        if (a > 0)
        {
            /* at degree 1 the gather is a copy; it still goes through the */
            /* buffer, since the order of the slices in v_storage is the   */
            /* order of the columns of the orthogonalization               */
            if (degree == 1)
                memcpy(qcc->buffer, y->lab->v, m * sizeof(double));
            else
            {
                zorich_power(qcc, a, 0, qcc->perm_one);
                for (k = 0; k < degree; ++k)
                    memcpy(qcc->buffer + m * k, y->lab->v + m * qcc->perm_one[k],
                           m * sizeof(double));
            }
            tmp = qcc->buffer;
            qcc->buffer = y->lab->v;
            y->lab->v = tmp;
        }
        /* at degree 1 the sheet permutations are the identity */
        if (degree == 1)
            continue;
        if (a == 0)
            for (k = 0; k < degree; ++k)
                qcc->perm_one[k] = k;
        if (b > 0)
            zorich_power(qcc, b, 1, qcc->perm_two);
        else
            for (k = 0; k < degree; ++k)
                qcc->perm_two[k] = k;
        for (k = 0; k < degree; ++k)
            qcc->perm_buffer[k] = qcc->perm_two[y->lab->sigma[qcc->perm_one[k]]];
        memcpy(y->lab->sigma, qcc->perm_buffer, degree * sizeof(size_t));
    }

    if (block->case_b)
    {
        /* the j losers leave their line, from the rightmost, each just left */
        /* of the twin of w, and change of line                              */
        y = first;
        for (i = 0; i < j; ++i)
        {
            next = y->prev;
            next->next = NULL;
            y->prev = twin->prev;
            y->next = twin;
            if (twin->prev != NULL)
                twin->prev->next = y;
            twin->prev = y;
            y->lab->same_interval = 1 - y->lab->same_interval;
            y = next;
        }
        *los_ptr = y;
    }
    else if (e > 0)
    {
        /* the segment right of the twin rotates by e: its e rightmost        */
        /* intervals come just right of the twin, in the same order           */
        y = first;
        for (i = 1; i < e; ++i)
            y = y->prev;
        /* y is the leftmost of the e intervals, y->prev the new rightmost   */
        next = y->prev;
        if (next != twin)
        {
            next->next = NULL;
            first->next = twin->next;
            twin->next->prev = first;
            y->prev = twin;
            twin->next = y;
            *los_ptr = next;
        }
    }

    block->done += j;
    return LYAPUNOV_SUCCESS;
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

/* The time of a run is T = T0 - log(length), T0 the sum at the last       */
/* renormalization of the lengths (in theta[0]) and length the total       */
/* length qcc->length, which only shrinks between two renormalizations.    */
/* The tests on T compare it rounded to a double. Each test is first made  */
/* on the length against a threshold, which changes only with T0 or with   */
/* the time compared, so that no logarithm is taken while the length stays */
/* above it.                                                               */

/* The length below which T0 - log(length), rounded to a double, may reach */
/* the time t: above it, T stays below t by more than log(1 + 2 delta),    */
/* delta = 2^-30 + |t| 2^-45 as in block_first_reached, which covers the   */
/* roundings of the exponential and of the logarithm and the rounding of T */
/* to a double, a relative 2^-53 of t; a time compared after the           */
/* subtraction of a base, t = base + dt with base and dt nonnegative, also */
/* covers the rounding of the subtraction.                                 */
static inline long double
reach_length(long double T0, long double t)
{
    long double delta = 0x1p-30L + fabsl(t) * 0x1p-45L;

    return expl(T0 - t) * (1 + 2 * delta);
}

/* The threshold of the stop of a run at the time t, 0 for no time (t <= 0) */
static inline long double
run_stop_length(double theta0, double t)
{
    if (t <= 0)
        return 0;
    return reach_length(theta0, t);
}

/* The loop condition of a run after i steps with the total length length,  */
/* theta0 the sum at the last renormalization: fewer than nb_iterations     */
/* steps and, with a time t, the time theta0 - log(length), rounded to a    */
/* double, below t; stop_length is run_stop_length(theta0, t)               */
static inline int
run_goes_on(long double length, double theta0, size_t i,
            size_t nb_iterations, double t, long double stop_length)
{
    if (i >= nb_iterations)
        return 0;
    if (t <= 0 || length > stop_length)
        return 1;
    return (double) (theta0 - logl(length)) < t;
}

/* The time T_j after the first j steps of a block, from the length s_j     */
/* that they take from the winner, for the stops of a run inside a block:   */
/* T_j = T0 - log(Lambda - s_j), T0 the sum at the last renormalization and */
/* Lambda the total length at the start of the block. Lambda - s_n is the   */
/* length that zorich_finish leaves, so that T_n is the time at the start   */
/* of the next block.                                                       */
typedef struct {
    const zorich_block *block;
    long double T0, Lambda;
} block_clock;

static inline long double
block_time(const block_clock * c, size_t j)
{
    return c->T0 - logl(c->Lambda - zorich_taken(c->block, j));
}

/* Whether T_j rounded to a double, minus base, reaches dt: with base 0 the */
/* negation of the time test of run_goes_on, with base the time of the last */
/* orthogonalization the test of an orthogonalization due                  */
static inline int
block_reached(const block_clock * c, size_t j, double base, double dt)
{
    return (double) block_time(c, j) - base >= dt;
}

/* block_reached, settled without a logarithm when the length left after j */
/* steps is above length, reach_length(T0, base + dt)                      */
static inline int
block_reached_below(const block_clock * c, size_t j, long double length,
                    double base, double dt)
{
    return c->Lambda - zorich_taken(c->block, j) <= length
        && block_reached(c, j, base, dt);
}

/* The first j in [from, to] with s_j >= target, to if there is none. s_j   */
/* is monotone in j, so that a binary search finds it; in a block of whole  */
/* laps, floor(target / L) laps bracket it within three laps first, so that */
/* the search reads O(log r) lengths whatever n.                            */
static size_t
block_first_taken(const zorich_block * b, size_t from, size_t to,
                  long double target)
{
    size_t lo = from, hi = to, mid;
    long double laps, max_laps;

    if (zorich_taken(b, lo) >= target)
        return lo;
    if (zorich_taken(b, hi) < target)
        return hi;
    /* s_lo < target <= s_hi from here on */
    if (b->r > 0)
    {
        /* the rounding of target / L moves its floor by one lap at most;   */
        /* each bound is moved only where the invariant holds               */
        laps = floorl(target / b->lap_length);
        max_laps = (long double) (to / b->r);
        if (laps >= 1 && laps - 1 < max_laps)
        {
            mid = ((size_t) laps - 1) * b->r;
            if (mid > lo && zorich_taken(b, mid) < target)
                lo = mid;
        }
        if (laps >= 0 && laps + 2 <= max_laps)
        {
            mid = ((size_t) laps + 2) * b->r;
            if (mid < hi && zorich_taken(b, mid) >= target)
                hi = mid;
        }
    }
    while (hi - lo > 1)
    {
        mid = lo + (hi - lo) / 2;
        if (zorich_taken(b, mid) >= target)
            hi = mid;
        else
            lo = mid;
    }
    return hi;
}

/* The first j in [from, to] at which block_reached(c, j, base, dt) holds,   */
/* knowing that it holds at to. The candidate is the first j whose length    */
/* left, Lambda - s_j, is below the one at which T_j reaches base + dt,      */
/* widened by a relative 2 delta as in reach_length. A length left below     */
/* the same one narrowed by 2 delta settles the usual case there without a   */
/* logarithm; otherwise the exact test is made there and at the step before, */
/* and then by a search doubling its steps from the candidate then a binary  */
/* search, in O(log n) tests: the test is monotone in j.                     */
static size_t
block_first_reached(const block_clock * c, size_t from, size_t to,
                    double base, double dt)
{
    long double t = (long double) base + dt;
    long double E = expl(c->T0 - t);
    long double delta = 0x1p-30L + fabsl(t) * 0x1p-45L;
    long double target = c->Lambda - E * (1 + 2 * delta);
    size_t lo, hi, mid, step = 1;

    mid = block_first_taken(c->block, from, to, target);
    /* The test fails before mid (s_j below the target, widened by more    */
    /* than the roundings of T_j). It holds at mid when s_mid reaches the   */
    /* length at which T_j exceeds t by delta, which covers the roundings   */
    /* of T_j, of its conversion to a double, of the exponential and of the */
    /* difference of lengths, when E is not too small and delta stays small */
    /* against 1, settled without a logarithm.                              */
    if (E >= 0x1p-20L && delta <= 0x1p-10L
        && zorich_taken(c->block, mid) >= c->Lambda - E * (1 - 2 * delta))
        return mid;
    if (block_reached(c, mid, base, dt))
    {
        hi = mid;
        for (;;)
        {
            if (hi - from <= step)
            {
                if (block_reached(c, from, base, dt))
                    return from;
                lo = from;
                break;
            }
            lo = hi - step;
            if (!block_reached(c, lo, base, dt))
                break;
            hi = lo;
            /* a block length may exceed 2^63: the step stays there */
            if (step <= SIZE_MAX / 2)
                step *= 2;
        }
    }
    else
    {
        lo = mid;
        for (;;)
        {
            if (to - lo <= step)
            {
                hi = to;
                break;
            }
            hi = lo + step;
            if (block_reached(c, hi, base, dt))
                break;
            lo = hi;
            if (step <= SIZE_MAX / 2)
                step *= 2;
        }
    }
    /* the test fails at lo and holds at hi */
    while (hi - lo > 1)
    {
        mid = lo + (hi - lo) / 2;
        if (block_reached(c, mid, base, dt))
            hi = mid;
        else
            lo = mid;
    }
    return hi;
}

/* Whether the lengths are renormalized at the end of a block, after        */
/* zorich_finish: when the total length or the length left to the winner    */
/* falls below LYAPUNOV_RENORMALIZATION_LENGTH. Between two                 */
/* renormalizations the rest W - q L of zorich_plan is exact, a multiple of */
/* the unit of the lengths at the last renormalization, of the order of     */
/* LDBL_EPSILON at the scale 1. A length left far below that scale, as      */
/* after two close lengths, holds few units: the next blocks then run the   */
/* Euclidean algorithm exactly on these few units, which ends within a few  */
/* blocks on a zero rest, a tie, whatever the true orbit. The               */
/* renormalization divides each length by the total, rounded at the scale  */
/* of that length, so that a length below the bound gets a unit of its own  */
/* scale again, and every length left by a block holds at least about       */
/* LYAPUNOV_RENORMALIZATION_LENGTH / LDBL_EPSILON units.                    */
static inline int
renormalization_due(const quad_cover * qcc, const zorich_block * block)
{
    return qcc->length < LYAPUNOV_RENORMALIZATION_LENGTH
        || block->win->lab->length < LYAPUNOV_RENORMALIZATION_LENGTH;
}

/* The raw sums of top_lyapunov_exponents_H_plus when the total length is   */
/* length, in out (which may be theta): the terms of the orbit piece after  */
/* the last renormalization are added to the sums theta, which are not      */
/* modified. Each segment starts from a length 1 and a vector of L1 norm 1, */
/* so that out[0] is minus the logarithm of the contraction of the length   */
/* over the whole orbit piece and out[1] the logarithm of the growth of the */
/* L1 norm of the vector over the same piece.                               */
static void
top_lyapunov_sums(quad_cover * qcc, long double length, double *theta,
                  double *out)
{
    size_t j, k;
    double norm = 0;

    out[0] = theta[0] - logl(length);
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

/* The end of a block of top_lyapunov_exponents_H_plus: the lengths move,  */
/* then the renormalization when they are small. theta holds the two sums, */
/* and nb_ren the number of renormalizations. A block shrinks the total    */
/* length by at most the factor L / Lambda in case A (the r losers keep    */
/* their lengths) and 2 in case B (the line of the winner holds it and its */
/* twin), and grows the L1 norm of the vector by at most 1 + n: the test   */
/* at the end of each block keeps the lengths and the vector far within    */
/* the ranges of long double and double.                                   */
static inline int
top_lyapunov_finish(quad_cover * qcc, zorich_block * block, double *theta,
                    size_t * nb_ren)
{
    size_t j, k;
    double norm;
    int code;

    code = zorich_finish(qcc, block);
    if (code != LYAPUNOV_SUCCESS)
        return code;

    if (renormalization_due(qcc, block))
    {
        theta[0] -= logl(qcc->length);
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
        theta[1] += log(norm);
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
    size_t i = 0, nb_ren = 0, ren, limit, done, j;
    double limit_time;
    long double stop_length, length;
    int code, half_done = 0;
    zorich_block block;
    block_clock clock;

    code = set_random_lengths_quad_cover(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    code = set_random_vectors(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;

    theta[0] = theta[1] = 0;

    /* the half run, then the rest of the run, one Zorich step per block   */
    /* With a time, the run stops at the first step at which the end sum   */
    /* out[0] of top_lyapunov_sums reaches it, inside a block when it does */
    /* there: the time after j steps of a block is theta[0] - log(Lambda - */
    /* s_j). The length only shrinks between two renormalizations, so      */
    /* out[0] stays below the time while the length is above stop_length:  */
    /* the logarithm is taken only below it, and stop_length changes only  */
    /* with theta[0] or the time.                                          */
    half_run_parameters(nb_iterations, teichmueller_time, &limit, &limit_time);
    stop_length = run_stop_length(theta[0], limit_time);
    clock.block = &block;
    for (;;)
    {
        if (!run_goes_on(qcc->length, theta[0], i, limit, limit_time,
                         stop_length))
        {
            /* the half run or the run ends between two blocks */
            if (half_done)
            {
                top_lyapunov_sums(qcc, qcc->length, theta, theta);
                steps[1] = i;
                return LYAPUNOV_SUCCESS;
            }
            top_lyapunov_sums(qcc, qcc->length, theta, theta_half);
            steps[0] = i;
            half_done = 1;
            limit = nb_iterations;
            limit_time = teichmueller_time;
            stop_length = run_stop_length(theta[0], limit_time);
            continue;
        }

        code = zorich_plan(qcc, &block);
        if (code != LYAPUNOV_SUCCESS)
            return code;
        if (block.tie)
            return LYAPUNOV_TIE;

        /* the stops inside the block: the half run (its record taken, the */
        /* block goes on) and the run (the block counts as one step)       */
        done = 0;
        clock.T0 = theta[0];
        clock.Lambda = qcc->length;
        while (limit_time > 0
               && block_reached_below(&clock, block.n, stop_length, 0.,
                                      limit_time))
        {
            j = block_first_reached(&clock, done, block.n, 0., limit_time);
            code = zorich_apply(qcc, &block, j - done);
            if (code != LYAPUNOV_SUCCESS)
                return code;
            done = j;
            length = qcc->length - zorich_taken(&block, j);
            if (half_done)
            {
                top_lyapunov_sums(qcc, length, theta, theta);
                steps[1] = i + 1;
                return LYAPUNOV_SUCCESS;
            }
            top_lyapunov_sums(qcc, length, theta, theta_half);
            steps[0] = i + 1;
            half_done = 1;
            limit = nb_iterations;
            limit_time = teichmueller_time;
            stop_length = run_stop_length(theta[0], limit_time);
        }

        code = zorich_apply(qcc, &block, block.n - done);
        if (code != LYAPUNOV_SUCCESS)
            return code;
        ren = nb_ren;
        code = top_lyapunov_finish(qcc, &block, theta, &nb_ren);
        if (code != LYAPUNOV_SUCCESS)
            return code;
        if (nb_ren != ren)
            stop_length = run_stop_length(theta[0], limit_time);
        ++i;
    }
}


/* Orthogonalize the vectors of lyapunov_exponents_H_plus (proj NULL), or  */
/* orthogonalize then project those of lyapunov_exponents_isotypic, the    */
/* logarithms of their growth added to theta[1..nb_vectors]                */
static int
orthogonalize_run(quad_cover * qcc, double *theta, size_t nb_char,
                  size_t * dimensions, double *proj)
{
    int code;

    if (proj == NULL)
        return orthogonalize_vectors(qcc, theta);
    code = orthogonalize_iso(qcc, theta, nb_char, dimensions);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    project_isotypic(qcc, nb_char, dimensions, proj);
    return LYAPUNOV_SUCCESS;
}

/* The run of lyapunov_exponents_H_plus (proj NULL) and of                 */
/* lyapunov_exponents_isotypic from the random lengths and vectors, theta  */
/* set to 0, one Zorich step per block.                                    */
/*                                                                         */
/* The lengths are divided by their total only once it, or the length left */
/* to the winner, falls below LYAPUNOV_RENORMALIZATION_LENGTH, at the end  */
/* of a block (renormalization_due), the logarithm of the total then added */
/* to theta[0]: between two renormalizations theta[0] is T0,               */
/* the time is T0 - log(qcc->length), and the time after j steps of a      */
/* block is T_j = T0 - log(Lambda - s_j), Lambda the total length at the   */
/* start of the block. The vectors move by sub-blocks, which chain: a      */
/* sub-block ends at the first of the end of the block, the first j at     */
/* which T_j reaches the time of the half run or of the run, and the first */
/* j at which T_j has grown by orthogonalization_time since the last       */
/* orthogonalization (the vectors are then orthogonalized, and projected,  */
/* with the time T_j). The lengths move once, at the end of the block, so  */
/* that the orbit of the lengths, T and the steps do not depend on these   */
/* splits. At the stop of the run inside a block the sums are taken with   */
/* T_j and the run ends without moving the lengths; at the stop of the     */
/* half run its record is taken with T_j and the block goes on. theta[0]   */
/* and theta_half[0] hold the time at the two stops.                       */
/*                                                                         */
/* The tests of the time are made first on the length left, against        */
/* stop_length for the stop and orth_length for the orthogonalization      */
/* (reach_length), which change only with T0, the time of the stop and     */
/* last_time.                                                              */
static int
lyapunov_run(quad_cover * qcc, size_t nb_iterations,
             double teichmueller_time, double orthogonalization_time,
             double *theta, double *theta_half, size_t * steps,
             size_t nb_char, size_t * dimensions, double *proj)
{
    size_t i = 0, limit, done, cut, j;
    double limit_time, last_time = 0., t;
    long double stop_length, orth_length;
    int code, half_done = 0, pending = 0, stop, orth;
    zorich_block block;
    block_clock clock;

    half_run_parameters(nb_iterations, teichmueller_time, &limit, &limit_time);
    stop_length = run_stop_length(theta[0], limit_time);
    orth_length = reach_length(theta[0], (long double) last_time
                               + orthogonalization_time);
    clock.block = &block;
    for (;;)
    {
        if (!run_goes_on(qcc->length, theta[0], i, limit, limit_time,
                         stop_length))
        {
            /* the half run or the run ends between two blocks; the raw */
            /* sums hold the growth of the vectors up to there          */
            t = (double) (theta[0] - logl(qcc->length));
            if (pending)
            {
                code = orthogonalize_run(qcc, theta, nb_char, dimensions, proj);
                if (code != LYAPUNOV_SUCCESS)
                    return code;
                last_time = t;
                orth_length = reach_length(theta[0], (long double) last_time
                                           + orthogonalization_time);
                pending = 0;
            }
            if (half_done)
            {
                theta[0] = t;
                steps[1] = i;
                return LYAPUNOV_SUCCESS;
            }
            memcpy(theta_half, theta, (qcc->nb_vectors + 1) * sizeof(double));
            theta_half[0] = t;
            steps[0] = i;
            half_done = 1;
            limit = nb_iterations;
            limit_time = teichmueller_time;
            stop_length = run_stop_length(theta[0], limit_time);
            continue;
        }

        code = zorich_plan(qcc, &block);
        if (code != LYAPUNOV_SUCCESS)
            return code;
        if (block.tie)
            return LYAPUNOV_TIE;

        clock.T0 = theta[0];
        clock.Lambda = qcc->length;
        done = 0;
        for (;;)
        {
            /* the next split: the stop of the half run or of the run, at  */
            /* done itself when the half run stopped where the run stops   */
            cut = block.n;
            stop = limit_time > 0
                && block_reached_below(&clock, block.n, stop_length, 0.,
                                       limit_time);
            if (stop)
                cut = block_first_reached(&clock, done, block.n, 0., limit_time);
            /* then an orthogonalization due up to it, before the stop or  */
            /* at it (the stop orthogonalizes anyway)                       */
            orth = 0;
            if (cut > done
                && block_reached_below(&clock, cut, orth_length, last_time,
                                       orthogonalization_time))
            {
                orth = 1;
                /* The search starts after done: an orthogonalization just */
                /* run at done leaves T_done - last_time = 0, below any    */
                /* positive orthogonalization_time, and with               */
                /* orthogonalization_time = 0 the one due at done was run  */
                /* with the vectors as they are (pending is 0). At done =  */
                /* 0, the T_0 of a block, rounded to a double, is the T_n  */
                /* of the block before: without a renormalization between  */
                /* them both are T0 - logl(Lambda - s_n) on the same       */
                /* operands, and after one theta[0] holds T_n rounded to a */
                /* double and the length is 1. No orthogonalization is     */
                /* then due at done that was not due at the end of the     */
                /* block before.                                           */
                j = block_first_reached(&clock, done + 1, cut, last_time,
                                        orthogonalization_time);
                if (j < cut)
                {
                    cut = j;
                    stop = 0;
                }
            }

            code = zorich_apply(qcc, &block, cut - done);
            if (code != LYAPUNOV_SUCCESS)
                return code;
            if (cut > done)
                pending = 1;
            done = cut;

            if (stop)
            {
                t = (double) block_time(&clock, done);
                if (pending)
                {
                    code = orthogonalize_run(qcc, theta, nb_char, dimensions, proj);
                    if (code != LYAPUNOV_SUCCESS)
                        return code;
                    last_time = t;
                    orth_length = reach_length(theta[0], (long double) last_time
                                               + orthogonalization_time);
                    pending = 0;
                }
                if (half_done)
                {
                    theta[0] = t;
                    steps[1] = i + 1;
                    return LYAPUNOV_SUCCESS;
                }
                memcpy(theta_half, theta, (qcc->nb_vectors + 1) * sizeof(double));
                theta_half[0] = t;
                steps[0] = i + 1;
                half_done = 1;
                limit = nb_iterations;
                limit_time = teichmueller_time;
                stop_length = run_stop_length(theta[0], limit_time);
                continue;
            }
            if (orth)
            {
                code = orthogonalize_run(qcc, theta, nb_char, dimensions, proj);
                if (code != LYAPUNOV_SUCCESS)
                    return code;
                last_time = (double) block_time(&clock, done);
                orth_length = reach_length(theta[0], (long double) last_time
                                           + orthogonalization_time);
                pending = 0;
            }
            if (done == block.n)
                break;
        }

        code = zorich_finish(qcc, &block);
        if (code != LYAPUNOV_SUCCESS)
            return code;
        if (renormalization_due(qcc, &block))
        {
            theta[0] -= logl(qcc->length);
            code = renormalize_length_quad_cover(qcc);
            if (code != LYAPUNOV_SUCCESS)
                return code;
            stop_length = run_stop_length(theta[0], limit_time);
            orth_length = reach_length(theta[0], (long double) last_time
                                       + orthogonalization_time);
        }
        ++i;
    }
}

int
lyapunov_exponents_H_plus(quad_cover * qcc, size_t nb_iterations,
                          double teichmueller_time,
                          double orthogonalization_time, double *theta,
                          double *theta_half, size_t * steps)
{
    size_t i;
    int code;

    code = set_random_lengths_quad_cover(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;
    code = set_random_vectors(qcc);
    if (code != LYAPUNOV_SUCCESS)
        return code;

    for (i = 0; i < qcc->nb_vectors + 1; ++i)
        theta[i] = 0.;

    return lyapunov_run(qcc, nb_iterations, teichmueller_time,
                        orthogonalization_time, theta, theta_half, steps,
                        0, NULL, NULL);
}


int
lyapunov_exponents_isotypic(quad_cover * qcc, size_t nb_iterations,
                            double teichmueller_time,
                            double orthogonalization_time, double *theta,
                            double *theta_half, size_t * steps,
                            size_t nb_char, size_t * dimensions,
                            double *proj)
{
    size_t i, sum_dimensions = 0;
    int code;

    for (i = 0; i < nb_char; ++i)
        sum_dimensions += dimensions[i];
    if (sum_dimensions != qcc->nb_vectors)
        return LYAPUNOV_ERROR_ARGUMENT;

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

    for (i = 0; i < qcc->nb_vectors + 1; ++i)
        theta[i] = 0.;

    return lyapunov_run(qcc, nb_iterations, teichmueller_time,
                        orthogonalization_time, theta, theta_half, steps,
                        nb_char, dimensions, proj);
}
