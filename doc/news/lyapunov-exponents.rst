**Added:**

* Added the argument ``seed`` to the Lyapunov exponents computations
  (``Origami.lyapunov_exponents_approx``,
  ``PermutationCover.lyapunov_exponents_H_plus``,
  ``lyapunov_exponents_approx``, ``lyapunov_exponents_H_plus`` and
  ``lyapunov_exponents_H_minus`` of the permutations, and
  ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``
  with its argument ``first_experiment``): with the same seed a run gives the
  same output. Without it, the seed is drawn from the random state of Sage, so
  that ``set_random_seed`` makes a run reproducible.

* Added the argument ``return_error`` to the Lyapunov exponents computations
  (``Origami.lyapunov_exponents_approx``,
  ``PermutationCover.lyapunov_exponents_H_plus``, and
  ``lyapunov_exponents_approx``, ``lyapunov_exponents_H_plus`` and
  ``lyapunov_exponents_H_minus`` of the permutations and of the strata
  components): the output then comes with the standard error of the mean
  over the experiments of each exponent (and of the speed with
  ``return_speed``). The error does not account for the bias of a finite
  orbit piece.

* Added ``surface_dynamics.misc.statistics.mean_and_standard_error``.

* Added the argument ``teichmueller_time`` to the Lyapunov exponents
  computations (``Origami.lyapunov_exponents_approx``,
  ``PermutationCover.lyapunov_exponents_H_plus``,
  ``lyapunov_exponents_approx``, ``lyapunov_exponents_H_plus`` and
  ``lyapunov_exponents_H_minus`` of the permutations and of the strata
  components, and
  ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``):
  each experiment stops at the given Teichmüller time, ``nb_iterations``
  being then a cap. The fluctuations of an experiment are of order
  `T^{-1/2}` in its Teichmüller time `T`, so that a given time gives a
  comparable precision on every stratum. An experiment that reaches
  ``nb_iterations`` first is left out of the averages with a
  ``RuntimeWarning``.

* Added ``Origami.isotypic_hodge_data()`` and
  ``Origami.lyapunov_exponents_forced_zeros()``: for a regular origami, the
  multiplicity and the Hodge signature of each irreducible character of the
  automorphism group in the homology, and the number of zero Lyapunov
  exponents that they force (a lower bound), from the character table of the
  group. Added the documentation page "Zero Lyapunov exponents of
  square-tiled surfaces", which tests the regular examples of Matheus,
  Yoccoz and Zmiaikou.

* Added ``origamis.RegularOrigami``, the regular origami of a finite group with
  two generators: its squares are the elements of the group, and the two
  generators give the right and the top neighbours. The group and the
  generators come from SageMath or from libgap.

* Added the argument ``orthogonalization_time`` to the Lyapunov exponents
  computations of interval exchanges and of their covers
  (``PermutationCover.lyapunov_exponents_H_plus``,
  ``lyapunov_exponents_approx``, ``lyapunov_exponents_H_plus`` and
  ``lyapunov_exponents_H_minus`` of the permutations, and
  ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``):
  the vectors are orthogonalized only once the Teichmüller time has grown by
  this amount. Its default is 16 when the vectors carry the non-negative
  exponents only, and 4 beyond them and on the covers without
  ``isotypic_decomposition``, which may carry two close exponents whose
  split a longer interval biases (always 4 for
  ``lyapunov_exponents_H_plus_cover``, which does not know the number of
  non-negative exponents).

* Added the argument ``orthogonalization`` (default ``'auto'``) to the same
  computations: the method that orthonormalizes the vectors,
  ``'gram-schmidt'`` (the classical Gram-Schmidt process, with the fewest
  operations but a loss of orthogonality that grows with twice the
  exponent),
  ``'householder'`` (a Householder LQ factorization written in C),
  ``'lapack'`` (that of LAPACK) or ``'auto'`` (``'householder'`` for small
  blocks of vectors, ``'lapack'`` for large ones).

* Added the argument ``isotypic_group`` (default ``'deck'``) to
  ``PermutationCover.lyapunov_exponents_H_plus`` and
  ``PermutationCover.isotypic_projectors``: with ``'monodromy'``,
  ``isotypic_decomposition`` splits the exponents by the real characters of
  the monodromy group instead of the deck group, each exponent of the part of
  a character `\chi` coming `\dim \chi^H` times (`H` the stabilizer of a
  sheet). On a regular cover the parts are those of the deck group; on
  another one they split them further. The parts are computed from the
  orbits of the monodromy group on the pairs of sheets, without its elements
  nor its character table, which only naming a part by its character needs.

* Added the arguments ``orthogonalization_time``, ``orthogonalization``,
  ``isotypic_decomposition``, ``isotypic_group`` (default ``'monodromy'``)
  and ``return_char`` to ``Origami.lyapunov_exponents_approx``, with the
  meaning they have on ``PermutationCover.lyapunov_exponents_H_plus``:
  ``isotypic_decomposition`` splits the exponents by the parts of the
  monodromy group of the origami, or by the characters of its automorphism
  group with ``isotypic_group='deck'``.

* Added the build variable ``SURFACE_DYNAMICS_LAPACK`` that links the Lyapunov
  exponents extension to a LAPACK library of the system (``system``, or the
  name of a pkg-config package) instead of the routines of SciPy, the
  default.

**Changed:**

* The counts of the Lyapunov exponents computations of interval exchanges
  and of their covers (``PermutationCover.lyapunov_exponents_H_plus``,
  ``lyapunov_exponents_approx``, ``lyapunov_exponents_H_plus`` and
  ``lyapunov_exponents_H_minus`` of the permutations and of the strata
  components) default to ``nb_iterations=None`` and
  ``teichmueller_time=None``: with neither, each experiment runs a default
  Teichmüller time, a deterministic function of the input (the number of
  letters, the degree of the cover, the number of vectors and of characters,
  and ``nb_experiments``) sized for a call of a few seconds, the same on
  every machine so that a seed gives the same output everywhere. It replaces
  the default of `2^{16}` iterations, whose Teichmüller time depended on the
  stratum.

* With several vectors, the Lyapunov exponents computations of interval
  exchanges and of their covers now orthogonalize the vectors at the default
  ``orthogonalization_time`` instead of at every step, which makes them much
  faster on large strata and changes their results at the level of rounding.
  ``orthogonalization_time=0`` gives the former results up to rounding.

* The speed returned with ``return_speed``, and given by the verbose report,
  is the Teichmüller time per Zorich step (a maximal run of Rauzy steps with
  the same winner), which converges as the run grows, instead of the
  Teichmüller time per Rauzy step, which tends to 0. ``nb_iterations`` counts
  Zorich steps.

* The Lyapunov exponents computations of interval exchanges and of their
  covers orthogonalize the vectors by a Householder LQ factorization,
  written in C for small blocks of vectors and of LAPACK through SciPy for
  large ones, instead of a classical Gram-Schmidt process, which keeps them
  orthogonal over longer intervals of Teichmüller time. Their
  results change at the level of rounding. SciPy becomes a build
  dependency.

* The Lyapunov exponents computations draw from a generator of their own
  (xoshiro256++, seeded per experiment) instead of the ``random()`` of the
  libc, and every experiment starts from the given permutation instead of
  where the previous one ended: the value of an experiment depends on the seed
  and on its index only.

* The verbose report of ``PermutationCover.lyapunov_exponents_H_plus`` (and
  of the permutation methods) gives the standard error of each mean instead
  of the standard deviation and a confidence radius, and names the exponents
  ``theta_1``, ``theta_2``, ... as the warnings do.

* ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``
  raises ``TypeError`` when ``nb_experiments`` is not an integer.

* ``Origami.lyapunov_exponents_approx`` computes on the cover
  ``iet.Permutation('a b', 'b a').cover([o.r(), o.u()])`` of the once
  punctured torus, with the code of the interval exchanges, instead of a code
  of its own. Its output starts with the computed top exponent
  `\lambda_1 = 1`, ``[1.0..., lambda_2, ..., lambda_g]``, and with an
  involution the exponents of `E^+` start with it; ``nb_vectors`` defaults
  to the genus `g` (instead of `g - 1`), ``nb_vectors_p`` to the genus of the
  quotient (instead of that genus minus one) and counts the 1, and
  ``zero_test`` needs ``nb_vectors`` below `g` (instead of `g - 1`), the
  tested exponent being the one after the ``nb_vectors`` returned. Its
  counts are those of the interval exchanges: ``nb_iterations=None`` and
  ``teichmueller_time=None`` give the default Teichmüller time,
  ``nb_iterations`` counts Zorich steps (about 1.2 units of Teichmüller
  time each, against about 12 for an iteration of the former code), and the
  default ``orthogonalization_time`` applies. The steps of the records of
  ``Origami._lyapunov_exponents_raw`` are Zorich steps, and the database
  builder ``build_lyapunov_exponents`` takes ``teichmueller_time`` instead of
  ``nb_iterations`` and keeps storing `\lambda_2, \ldots, \lambda_g`.

* The checks of the arguments of ``Origami.lyapunov_exponents_approx`` raise
  ``ValueError`` instead of ``AssertionError``: a negative number of
  vectors, more vectors than twice the number of squares, more vectors
  than the dimension of a part of an involution, ``involution=True`` on an
  origami whose automorphism group does not have order 2, and an involution
  that is not one or does not commute with `r` and `u`.

**Deprecated:**

* ``nb_iterations`` without ``teichmueller_time`` in the methods of
  Lyapunov exponents of interval exchanges and of their covers is
  deprecated: it runs ``nb_iterations`` Zorich steps per experiment, whose
  Teichmüller time depends on the stratum, and issues a
  ``DeprecationWarning``. Give ``teichmueller_time``, of which
  ``nb_iterations`` is then a cap on the Zorich steps. The same holds for
  ``Origami.lyapunov_exponents_approx``.

**Removed:**

* Removed the arguments ``lengths`` and ``verbose`` of
  ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``,
  which had no effect.

**Fixed:**

* Fixed the argument ``seed`` of ``Origami.lyapunov_exponents_approx``, which
  was ignored.

* Fixed the Lyapunov exponents computations running again, silently, an
  experiment with a non-finite value (NaN or infinity): it is now left out of
  the averages with a ``RuntimeWarning``, and a ``RuntimeError`` is raised
  when every experiment fails. An experiment that meets a tie of two lengths
  in a Zorich step is left out in the same way.
  ``Origami.lyapunov_exponents_approx`` did not return on a torus origami.

* Fixed the Lyapunov exponents computations of interval exchanges, of their
  covers and of origamis leaving out an experiment for a tie of two lengths,
  or raising ``ValueError``, about once in `10^9` Zorich steps: after two
  close lengths, the length left held too few significant bits, and the next
  steps ended on a zero length. The lengths are now renormalized as soon as
  one of them is small, which changes the output at a given seed.

* Fixed ``floating_point=False`` being ignored by
  ``PermutationCover.lyapunov_exponents_H_plus``.

* Fixed ``PermutationCover.lyapunov_exponents_H_plus`` with
  ``isotypic_decomposition=[]``, which ran without decomposition: it raises
  ``ValueError``.

* Fixed ``Origami.widths_and_heights()`` and
  ``Origami.sum_of_lyapunov_exponents()`` on torus origamis: the torus is a
  single cylinder and the sum of the Lyapunov exponents is 1.

* Fixed the Lyapunov exponents of interval exchanges and of their covers
  killing the Python process on invalid arguments (such as more vectors
  than the dimension): a ``ValueError`` is raised instead, and the errors
  of the C code raise exceptions without leaking memory.

* Fixed ``lyapunov_exponents_approx(nb_vectors=1)`` and the other
  computations with a single vector, which did not return when no
  renormalization happened within the given number of iterations (the
  principal strata of genus 15 or more with 1024 iterations); the last
  partial segment of the orbit is now accounted for.

* Fixed ``lyapunov_exponents_H_minus(return_speed=True)``, which returned
  the speed alone instead of the pair ``(speed, exponents)``, on the
  permutations and on the components of quadratic strata.

* Fixed the computations of Lyapunov exponents of interval exchanges, of
  their covers and of origamis, which ignored Ctrl-C and ``alarm`` until
  they returned: they can now be interrupted, and the next computation in
  the same session works.

* Fixed ``PermutationCover.lyapunov_exponents_H_plus`` with
  ``isotypic_decomposition``: a single character of dimension 1 returned the
  top exponent of the whole cover; a character of dimension 0 alone raised
  an error; ``return_char`` returned the wrong characters for a subset of
  the characters; a list of characters raised ``TypeError``; ``nb_vectors``
  given with it, or to ``lyapunov_exponents_H_minus``, was ignored and now
  raises ``ValueError``.
