/*****************************************************************************
 *       Copyright (C) 2026 Vincent Delecroix <20100.delecroix@gmail.com>
 *
 *  Distributed under the terms of the GNU General Public License (GPL)
 *  as published by the Free Software Foundation; either version 2 of
 *  the License, or (at your option) any later version.
 *                  https://www.gnu.org/licenses/
 *****************************************************************************/

#ifndef LYAPUNOV_RANDOM_H
#define LYAPUNOV_RANDOM_H

#include <stdint.h>
#include <float.h>

/* Pseudo random generator of the Lyapunov exponents computations.
 *
 * The generator is xoshiro256++ and the seeding is done with splitmix64,
 * see D. Blackman and S. Vigna, "Scrambled linear pseudorandom number
 * generators", ACM Trans. Math. Softw. 47 (2021).
 *
 * The state lives in the structure of an experiment, so that nothing is
 * shared between experiments (and between threads). The stream of the
 * experiment e of a seed is the one whose four state words are the four
 * successive splitmix64 outputs from the state key + e, where key is the
 * first splitmix64 output from the state seed. Distinct experiments of one
 * seed start from distinct splitmix64 states, hence from distinct states of
 * the generator, and the result of an experiment depends on (seed,
 * experiment) only. The state is never all zero (which xoshiro256++ does not
 * leave), as the output of splitmix64 is a bijection of its state and the
 * four states used are distinct. */

typedef struct {
    uint64_t s[4];
} lyapunov_rng;

static inline uint64_t
lyapunov_splitmix64(uint64_t *x)
{
    uint64_t z;
    *x += UINT64_C(0x9E3779B97F4A7C15);
    z = *x;
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}

static inline uint64_t
lyapunov_rotl(uint64_t x, int k)
{
    return (x << k) | (x >> (64 - k));
}

/* initialize the stream of the given experiment of a seed */
static inline void
lyapunov_rng_seed(lyapunov_rng *r, uint64_t seed, uint64_t experiment)
{
    uint64_t state = seed;
    uint64_t key = lyapunov_splitmix64(&state);
    int i;

    state = key + experiment;
    for (i = 0; i < 4; i++)
        r->s[i] = lyapunov_splitmix64(&state);
}

/* next 64 random bits (xoshiro256++) */
static inline uint64_t
lyapunov_rng_next(lyapunov_rng *r)
{
    uint64_t *s = r->s;
    const uint64_t result = lyapunov_rotl(s[0] + s[3], 23) + s[0];
    const uint64_t t = s[1] << 17;

    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = lyapunov_rotl(s[3], 45);

    return result;
}

/* uniform double in [0, 1): the 53 top bits times 2^-53 */
static inline double
lyapunov_rng_double(lyapunov_rng *r)
{
    return (double) (lyapunov_rng_next(r) >> 11) * 0x1.0p-53;
}

/* uniform long double in [0, 1)
 *
 * The number of bits used is the one of the mantissa: the conversion of 64
 * bits to a shorter mantissa rounds to nearest and could return 1. */
static inline long double
lyapunov_rng_long_double(lyapunov_rng *r)
{
#if LDBL_MANT_DIG >= 64
    return (long double) lyapunov_rng_next(r) * 0x1.0p-64L;
#else
    return (long double) (lyapunov_rng_next(r) >> (64 - LDBL_MANT_DIG))
           / (long double) (UINT64_C(1) << LDBL_MANT_DIG);
#endif
}

#endif
