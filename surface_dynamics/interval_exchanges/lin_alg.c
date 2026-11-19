/* Linear algebra on the vectors of a quad_cover                            */
/* 1) random orthonormal vectors                                            */
/* 2) orthogonalization of a block of vectors by one of four methods, the   */
/*    field orthogonalization of the quad_cover:                            */
/*    - GRAM_SCHMIDT: the classical Gram-Schmidt process written here;      */
/*    - HOUSEHOLDER: the Householder LQ factorization written here;         */
/*    - LAPACK: the Householder LQ factorization dgelqf and dorglq of       */
/*      LAPACK;                                                             */
/*    - AUTO: HOUSEHOLDER for a block of at most                            */
/*      LYAPUNOV_LQ_HOUSEHOLDER_MAX vectors, LAPACK above.                  */
/*                                                                          */
/* Vector i on sheet k of a slice of degree x nb_vectors doubles sits at    */
/* i + nb_vectors * k, and the labels and the buffer are the nb_labels + 1  */
/* slices of v_storage. Once the buffer is the last slice, the first        */
/* nb_labels slices hold the matrix A^T (one row per vector, one column per */
/* sheet of a label, nb_labels * degree columns) in column-major order with */
/* leading dimension nb_vectors. The factorization A^T = L Q gives |L_ii|,  */
/* the |R_ii| of the QR factorization of A, and the formation of Q          */
/* overwrites A^T in place with its orthonormal rows, the new vectors (the  */
/* two steps of dgelqf and dorglq, or of householder_lq_factor and          */
/* householder_lq_form_q). The order of the labels inside v_storage         */
/* permutes the columns, which changes neither L nor the span of the rows.  */
/* In exact arithmetic the Gram-Schmidt process gives the same |L_jj| and,  */
/* up to signs, the same rows, with fewer operations and no formation of Q. */
/* A Householder factorization is backward stable: the                      */
/* loss of orthogonality grows as eps exp(gap dT) over an interval dT, and  */
/* not as eps exp(2 gap dT) as in the classical Gram-Schmidt process.       */

#include "lyapunov_exponents.h"

void
print_vectors(quad_cover * qcc)
{
    size_t i, j, k;

    for (i = 0; i < qcc->nb_vectors; ++i)
    {
        printf("v[%zu]=", i);
        for (j = 0; j < qcc->nb_labels; ++j)
        {
            for (k = 0; k < qcc->degree; ++k)
                printf(" %f", (qcc->labels)[j].v[i + qcc->nb_vectors * k]);
            printf(" |");
        }
        printf("\n");
    }
}

int
set_random_vectors(quad_cover * qcc)
/* set random orthonormal frame                                          */
/* a single vector is normalized to L1 norm 1, as in the renormalization */
/* of top_lyapunov_exponents_H_plus                                      */
{
    size_t i, j;
    double *vv, norm = 0.;

    for (j = 0; j < qcc->nb_labels; ++j)
    {
        vv = (qcc->labels)[j].v;
        for (i = 0; i < qcc->nb_vectors * qcc->degree; i++)
            vv[i] = lyapunov_rng_double(&qcc->rng) - .5;
    }
    if (qcc->nb_vectors == 1)
    {
        for (i = 0; i < qcc->nb_labels; i++)
            for (j = 0; j < qcc->degree; j++)
            {
                if ((qcc->labels)[i].v[j] > 0)
                    norm += (qcc->labels)[i].v[j];
                else
                    norm -= (qcc->labels)[i].v[j];
            }
        for (i = 0; i < qcc->nb_labels; i++)
            for (j = 0; j < qcc->degree; j++)
                (qcc->labels)[i].v[j] /= norm;
        return LYAPUNOV_SUCCESS;
    }
    return orthogonalize_vectors(qcc, NULL);
}

static void
buffer_to_last_slice(quad_cover * qcc)
/* make the buffer the last slice of v_storage, so that the slices of the  */
/* labels are the first nb_labels ones: the label occupying the last slice */
/* gets its data copied into the buffer, then the two pointers are swapped */
/* (an interruption between the two assignments leaves two equal pointers, */
/* which free_quad_cover tolerates since it frees v_storage only)          */
{
    size_t j, slice = qcc->degree * qcc->nb_vectors;
    double *last = qcc->v_storage + qcc->nb_labels * slice;

    if (qcc->buffer == last)
        return;
    for (j = 0; j < qcc->nb_labels; ++j)
        if ((qcc->labels)[j].v == last)
            break;
    /* unreachable while the slices of the labels and the buffer are distinct */
    if (j == qcc->nb_labels)
        return;
    memcpy(qcc->buffer, last, slice * sizeof(double));
    (qcc->labels)[j].v = qcc->buffer;
    qcc->buffer = last;
}

/* The Householder LQ factorization of an m x n block (1 <= m <= n), entry  */
/* (i, c) at a[i + lda * c], with the arithmetic of dgelq2 and dorgl2 of    */
/* LAPACK in plain loops. The loops on the rows i run innermost, on         */
/* contiguous memory. The squared norm of a row is a plain sum of squares,  */
/* without the scaling of dnrm2 and dlapy2: the rows enter with norm 1      */
/* after the previous orthogonalization, and a square underflows or         */
/* overflows only for a norm beyond 2^(+-511), a growth or a loss of        */
/* separation far beyond the breakdown of the orthogonality, reached once   */
/* eps exp(gap dT) nears 1, that is gap dT near 36.                         */

static void
householder_apply_right(int m, int n, double *a, int lda, int j, double tau,
                        double *w)
/* apply H = I - tau v v^T from the right to the rows j + 1, ..., m - 1,    */
/* with v_j = 1 and v_c = a(j, c) for c > j (a(j, j) is not read):          */
/* w_i = a(i, j) + sum_{c > j} a(i, c) v_c, then a(i, c) -= tau w_i v_c;    */
/* w holds at least m doubles                                               */
{
    int i, c;
    double *col, t;

    if (tau == 0. || j + 1 >= m)
        return;
    col = a + (size_t) lda * j;
    for (i = j + 1; i < m; ++i)
        w[i] = col[i];
    for (c = j + 1; c < n; ++c)
    {
        col = a + (size_t) lda * c;
        t = col[j];
        for (i = j + 1; i < m; ++i)
            w[i] += col[i] * t;
    }
    col = a + (size_t) lda * j;
    for (i = j + 1; i < m; ++i)
        col[i] -= tau * w[i];
    for (c = j + 1; c < n; ++c)
    {
        col = a + (size_t) lda * c;
        t = -tau * col[j];
        for (i = j + 1; i < m; ++i)
            col[i] += w[i] * t;
    }
}

void
householder_lq_factor(int m, int n, double *a, int lda, double *tau,
                      double *work)
/* the LQ factorization of dgelq2: L on and below the diagonal, row j of a  */
/* right of the diagonal the reflector of row j (v_j = 1 implicit), tau[j]  */
/* its scalar factor; |L_jj| = |a(j, j)| on return; work of m doubles       */
{
    int j, c;
    double alpha, beta, xnorm2, t, *row;

    for (j = 0; j < m; ++j)
    {
        row = a + j;
        alpha = row[(size_t) lda * j];
        xnorm2 = 0.;
        for (c = j + 1; c < n; ++c)
        {
            t = row[(size_t) lda * c];
            xnorm2 += t * t;
        }
        if (xnorm2 == 0.)
        {
            tau[j] = 0.;
            continue;
        }
        beta = -copysign(sqrt(alpha * alpha + xnorm2), alpha);
        tau[j] = (beta - alpha) / beta;
        t = 1. / (alpha - beta);
        for (c = j + 1; c < n; ++c)
            row[(size_t) lda * c] *= t;
        row[(size_t) lda * j] = beta;
        householder_apply_right(m, n, a, lda, j, tau[j], work);
    }
}

void
householder_lq_form_q(int m, int n, double *a, int lda, const double *tau,
                      double *work)
/* overwrite the output of householder_lq_factor with the m orthonormal     */
/* rows of Q = H_{m-1} ... H_0 restricted to its first m rows, as dorgl2    */
/* with k = m; work of m doubles                                            */
{
    int j, c;
    double *row;

    for (j = m - 1; j >= 0; --j)
    {
        row = a + j;
        if (j < m - 1)
        {
            row[(size_t) lda * j] = 1.;
            householder_apply_right(m, n, a, lda, j, tau[j], work);
        }
        for (c = j + 1; c < n; ++c)
            row[(size_t) lda * c] *= -tau[j];
        row[(size_t) lda * j] = 1. - tau[j];
        for (c = 0; c < j; ++c)
            row[(size_t) lda * c] = 0.;
    }
}

void
gram_schmidt_rows(int m, int n, double *a, int lda, double *sqnorms,
                  double *scal, double *scal_new)
/* the classical Gram-Schmidt process on the rows, entry (i, c) at          */
/* a[i + lda * c]: row i is made orthogonal to the rows 0, ..., i - 1 by    */
/* the scalar products of the row as it enters, the scalar products for    */
/* row i + 1 being accumulated in the same pass over the columns as the    */
/* update of row i and the normalization of row i - 1; sqnorms[j] receives */
/* the squared norm of row j before its normalization (a zero one gives    */
/* non-finite rows); scal and scal_new, swapped at each row through local  */
/* pointers, hold the scalar products of the next row with the previous    */
/* ones                                                                     */
{
    int i, ii, c;
    double norm, sqnorm, t, *col, *tmp;

    if (m == 1)
    {
        sqnorm = 0.;
        for (c = 0; c < n; ++c)
        {
            col = a + (size_t) lda * c;
            sqnorm += col[0] * col[0];
        }
        sqnorms[0] = sqnorm;
        norm = sqrt(sqnorm);
        for (c = 0; c < n; ++c)
            a[(size_t) lda * c] /= norm;
        return;
    }

    /* <v_0, v_1> in scal_new[0], <v_0, v_0> in sqnorm */
    scal_new[0] = 0.;
    sqnorm = 0.;
    for (c = 0; c < n; ++c)
    {
        col = a + (size_t) lda * c;
        scal_new[0] += col[0] * col[1];
        sqnorm += col[0] * col[0];
    }

    for (i = 1; i < m - 1; ++i)
    {
        /* sqnorm holds <v_(i-1), v_(i-1)>, v_0, ..., v_(i-2) are normalized, */
        /* v_0, ..., v_(i-1) are orthogonal, and scal_new holds the           */
        /* <v_ii, v_i> for ii < i                                             */
        tmp = scal;
        scal = scal_new;
        scal_new = tmp;
        for (ii = 0; ii <= i; ++ii)
            scal_new[ii] = 0.;

        t = scal[i - 1] / sqnorm;
        sqnorms[i - 1] = sqnorm;
        norm = sqrt(sqnorm);
        sqnorm = 0.;

        for (c = 0; c < n; ++c)
        {
            col = a + (size_t) lda * c;
            for (ii = 0; ii < i - 1; ++ii)
                col[i] -= scal[ii] * col[ii];
            col[i] -= t * col[i - 1];
            col[i - 1] /= norm;
            sqnorm += col[i] * col[i];
            for (ii = 0; ii <= i; ++ii)
                scal_new[ii] += col[ii] * col[i + 1];
        }
    }

    /* here i = m - 1: the last row against the previous ones, the */
    /* normalization of row i - 1, then that of row i              */
    t = scal_new[i - 1] / sqnorm;
    sqnorms[i - 1] = sqnorm;
    norm = sqrt(sqnorm);
    sqnorm = 0.;
    for (c = 0; c < n; ++c)
    {
        col = a + (size_t) lda * c;
        for (ii = 0; ii < i - 1; ++ii)
            col[i] -= scal_new[ii] * col[ii];
        col[i] -= t * col[i - 1];
        col[i - 1] /= norm;
        sqnorm += col[i] * col[i];
    }

    sqnorms[i] = sqnorm;
    norm = sqrt(sqnorm);
    for (c = 0; c < n; ++c)
        a[i + (size_t) lda * c] /= norm;
}

static int
orthonormalize_block(quad_cover * qcc, size_t first, size_t m, double *theta)
/* replace the m consecutive vectors first, ..., first + m - 1 by          */
/* orthonormal vectors spanning, for each j, the same space as the first   */
/* j + 1 of them; if theta is not NULL, theta[first + j + 1] += 2 log      */
/* |L_jj| for 0 <= j < m, the log of the squared norm of vector j once     */
/* projected on the orthogonal of the previous ones; the buffer must be    */
/* the last slice of v_storage                                             */
/* the method is the field orthogonalization of qcc: the Gram-Schmidt      */
/* process, whose squared norms go through qcc->work (at least m doubles), */
/* or the LQ factorization by the routines above or by dgelqf and dorglq   */
/* of LAPACK; AUTO takes the routines above for a block of at most         */
/* LYAPUNOV_LQ_HOUSEHOLDER_MAX vectors and LAPACK for a larger one         */
{
    int mm, nn, lda, info = 0, householder;
    size_t j;
    double *a = qcc->v_storage + first;

    if (m < 1 || m > qcc->nb_labels * qcc->degree)
        return LYAPUNOV_ERROR_ARGUMENT;

    mm = (int) m;
    nn = (int) (qcc->nb_labels * qcc->degree);
    lda = (int) qcc->nb_vectors;

    switch (qcc->orthogonalization)
    {
        case LYAPUNOV_ORTHOGONALIZATION_AUTO:
            householder = (m <= LYAPUNOV_LQ_HOUSEHOLDER_MAX);
            break;
        case LYAPUNOV_ORTHOGONALIZATION_HOUSEHOLDER:
            householder = 1;
            break;
        case LYAPUNOV_ORTHOGONALIZATION_LAPACK:
            householder = 0;
            break;
        case LYAPUNOV_ORTHOGONALIZATION_GRAM_SCHMIDT:
            gram_schmidt_rows(mm, nn, a, lda, qcc->work, qcc->scal, qcc->scal_new);
            if (theta != NULL)
                for (j = 0; j < m; ++j)
                    theta[first + j + 1] += log(qcc->work[j]);
            return LYAPUNOV_SUCCESS;
        default:
            return LYAPUNOV_ERROR_ARGUMENT;
    }

    if (householder)
    {
        householder_lq_factor(mm, nn, a, lda, qcc->tau, qcc->work);
        if (theta != NULL)
            for (j = 0; j < m; ++j)
                theta[first + j + 1] += 2 * log(fabs(a[j + qcc->nb_vectors * j]));
        householder_lq_form_q(mm, nn, a, lda, qcc->tau, qcc->work);
        return LYAPUNOV_SUCCESS;
    }

    qcc->lapack.dgelqf(&mm, &nn, a, &lda, qcc->tau, qcc->work, &qcc->lwork, &info);
    if (info != 0)
        return LYAPUNOV_ERROR_LAPACK;
    if (theta != NULL)
        for (j = 0; j < m; ++j)
            theta[first + j + 1] += 2 * log(fabs(a[j + qcc->nb_vectors * j]));
    qcc->lapack.dorglq(&mm, &nn, &mm, a, &lda, qcc->tau, qcc->work, &qcc->lwork, &info);
    if (info != 0)
        return LYAPUNOV_ERROR_LAPACK;

    return LYAPUNOV_SUCCESS;
}

int
orthogonalize_vectors(quad_cover * qcc, double *theta)
/* orthonormalize the nb_vectors vectors by the method of qcc              */
/* if theta is not NULL, theta[j + 1] is updated by 2 log |L_jj| for       */
/* 0 <= j < nb_vectors, the log of the squared norm of vector j once       */
/* projected on the orthogonal of the previous ones                        */
/* element at position (i,j,k): (qcc->labels)[j].v[i + nb_vectors*k]       */
{
    buffer_to_last_slice(qcc);
    return orthonormalize_block(qcc, 0, qcc->nb_vectors, theta);
}


int
orthogonalize_iso(quad_cover * qcc, double *theta, size_t nb_char,
                  size_t * dimensions)
/* orthonormalize, by the method of qcc, the dimensions[c] consecutive     */
/* vectors of each character c, without orthogonalizing the vectors of     */
/* different characters against each other (they lie in orthogonal         */
/* isotypic subspaces); a character of dimension 0 is skipped              */
/* if theta is not NULL it is updated as in orthogonalize_vectors, at the  */
/* positions of the vectors of each character                              */
{
    size_t i_char, sum_dimensions = 0;
    int code;

    buffer_to_last_slice(qcc);
    for (i_char = 0; i_char < nb_char; ++i_char)
    {
        if (dimensions[i_char] > 0)
        {
            if (sum_dimensions + dimensions[i_char] > qcc->nb_vectors)
                return LYAPUNOV_ERROR_ARGUMENT;
            code = orthonormalize_block(qcc, sum_dimensions, dimensions[i_char], theta);
            if (code != LYAPUNOV_SUCCESS)
                return code;
        }
        sum_dimensions += dimensions[i_char];
    }

    return LYAPUNOV_SUCCESS;
}

void
check_orthogonality(quad_cover * qcc)
{
    double s;
    double *vv;
    size_t i1, i2, j, k;

    for (i1 = 0; i1 < qcc->nb_vectors; ++i1)
    {
        for (i2 = i1; i2 < qcc->nb_vectors; ++i2)
        {
            s = 0;
            for (j = 0; j < qcc->nb_labels; ++j)
            {
                vv = (qcc->labels)[j].v;
                for (k = 0; k < qcc->degree; ++k)
                    s += vv[i1 + qcc->nb_vectors * k] * vv[i2 +
                                                           qcc->nb_vectors *
                                                           k];
            }
            printf("<v%d,v%d> = %f\t", (int) i1, (int) i2, s);
        }
        printf("\n");
    }
}


int
check_orthogonality_iso(quad_cover * qcc, size_t nb_char, size_t * dimensions)
{
    double s;
    double *vv;
    size_t i1, i2, j, k, i_char;
    size_t sum_dimensions = 0;

    for (i_char = 0; i_char < nb_char; ++i_char)
        sum_dimensions += dimensions[i_char];

    if (sum_dimensions != qcc->nb_vectors)
        return LYAPUNOV_ERROR_ARGUMENT;

    sum_dimensions = 0;

    for (i_char = 0; i_char < nb_char; ++i_char)
    {
        for (i1 = sum_dimensions; i1 < sum_dimensions + dimensions[i_char];
             ++i1)
        {
            for (i2 = i1; i2 < sum_dimensions + dimensions[i_char]; ++i2)
            {
                s = 0;
                for (j = 0; j < qcc->nb_labels; ++j)
                {
                    vv = (qcc->labels)[j].v;
                    for (k = 0; k < qcc->degree; ++k)
                        s += vv[i1 + qcc->nb_vectors * k] * vv[i2 +
                                                               qcc->
                                                               nb_vectors * k];
                }

                if (i1 == i2 && (s - 1) > 0x40000000000)
                    return LYAPUNOV_ERROR_ORTHOGONALITY;

                if (i1 != i2 && s > 0x40000000000)
                    return LYAPUNOV_ERROR_ORTHOGONALITY;
            }
        }
        sum_dimensions += dimensions[i_char];
    }

    return LYAPUNOV_SUCCESS;
}


/*TODO: inline troubles*/
void
project_isotypic(quad_cover * qcc, size_t nb_char, size_t * dimensions,
                 double *projections)
{
    /*
       We compute the product of the nb_char matrices of projection, of size : size_of_matrix = nb_labels*degree
       M_(i_char)[(lab_i, deg_i), (lab_j, deg_j)] = projections [i_char*(size_of_matrix**2) + (deg_i*nb_labels + lab_i)*size_of_matrix + (deg_j*nb_labels + lab_j)]

       So the product is
       M*v(lab_i, deg_i) = sum (lab_j, deg_j)  M[(lab_i, deg_i),(lab_j, deg_j)] * v[lab_j, deg_j]

       We project the dimension[0] first vectors with M_0
       Then the dimension[1] next with M_1 and so on

       v_k[lab_i, deg_i] = labels[lab_i].v[ k + nb_vector * deg_i]

       Hence :
       M_k * v_l (lab_i, deg_i) = sum (lab_j, deg_j) projections[k*(size_of_matrix**2) + (deg_i*nb_labels + lab_i)*size_of_matrix + (deg_j*nb_labels + lab_j)]
       * labels[lab_j].v[ l + nb_vector * deg_j]
     */
    size_t i_char, i_vec, lab_i, lab_j, deg_i, deg_j, sum_dimensions;

    size_t size_of_matrix = qcc->degree * qcc->nb_labels;
    size_t sq_size = size_of_matrix * size_of_matrix;

    double res;

    sum_dimensions = 0;

    for (i_char = 0; i_char < nb_char; ++i_char)
    {
        for (i_vec = 0; i_vec < dimensions[i_char]; ++i_vec)
        {
            for (lab_i = 0; lab_i < qcc->nb_labels; ++lab_i)
                for (deg_i = 0; deg_i < qcc->degree; ++deg_i)
                {
                    res = 0.;
                    for (lab_j = 0; lab_j < qcc->nb_labels; ++lab_j)
                        for (deg_j = 0; deg_j < qcc->degree; ++deg_j)
                            res += (double) projections[i_char * (sq_size) +
                                                        (deg_i *
                                                         qcc->nb_labels +
                                                         lab_i) *
                                                        size_of_matrix +
                                                        (deg_j *
                                                         qcc->nb_labels +
                                                         lab_j)] *
                                (qcc->labels)[lab_j].v[sum_dimensions + i_vec +
                                                       qcc->nb_vectors *
                                                       deg_j];
                    (qcc->v_buffer)[lab_i + qcc->nb_labels * deg_i] = res;
                }

            for (lab_i = 0; lab_i < qcc->nb_labels; ++lab_i)
                for (deg_i = 0; deg_i < qcc->degree; ++deg_i)
                    (qcc->labels)[lab_i].v[sum_dimensions + i_vec +
                                           qcc->nb_vectors * deg_i] =
                        (qcc->v_buffer)[lab_i + qcc->nb_labels * deg_i];
        }
        sum_dimensions += dimensions[i_char];
    }
}


/*TODO: inline troubles*/
double
max_norm(quad_cover * qcc)
{
    double sqnorm = 0., max = 0.;
    size_t i_vec, lab, deg;

    for (i_vec = 0; i_vec < qcc->nb_vectors; ++i_vec)
    {
        for (lab = 0; lab < qcc->nb_labels; ++lab)
            for (deg = 0; deg < qcc->degree; ++deg)
                sqnorm +=
                    (qcc->labels)[lab].v[i_vec +
                                         qcc->nb_vectors * deg] *
                    (qcc->labels)[lab].v[i_vec + qcc->nb_vectors * deg];
        if (sqnorm > max)
            max = sqnorm;
        sqnorm = 0;
    }

    return max;
}
