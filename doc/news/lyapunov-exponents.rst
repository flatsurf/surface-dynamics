**Removed:**

* Removed the arguments ``lengths`` and ``verbose`` of
  ``surface_dynamics.interval_exchanges.lyapunov_exponents.lyapunov_exponents_H_plus_cover``,
  which had no effect.

**Fixed:**

* Fixed the Lyapunov exponents computations running again, silently, an
  experiment with a non-finite value (NaN or infinity): it is now left out of
  the averages with a ``RuntimeWarning``, and a ``RuntimeError`` is raised
  when every experiment fails. ``Origami.lyapunov_exponents_approx`` did not
  return on a torus origami.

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
  the speed alone instead of the pair ``(speed, exponents)``.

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
