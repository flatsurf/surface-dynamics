**Fixed:**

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
