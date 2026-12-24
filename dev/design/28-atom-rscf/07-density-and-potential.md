### 28.7 The Density and the Potential

**The density.** With w_k the number of electrons in orbital k, the
radial density is

    n(r) = sum over k of  w_k * (probability of orbital k at r)

using the probability of 28.2 for the equation in use. n(r) dr is
the number of electrons between r and r + dr, and the density per
volume is rho(r) = n(r) / (4 pi r^2). Core and valence orbitals are
also summed separately, for the measures of 28.11.

**The integrated charge is reported at every iteration and never
corrected** (ruled 2026-12-23). The integral of n over the grid
should equal the number of electrons. `atomSCF` rescales the density
at every iteration to make it so and warns only when the correction
exceeds 1%. `atomRSCF` writes the integral and its difference from
the number of electrons in the log at every iteration and leaves the
density as it is. Each orbital is normalized by the same integration
rule, so a difference means an error in the program or a grid that
cuts an orbital off, and either should be seen.

**The potential** an electron moves in has four parts:

    V(r) = V_nuc(r) + V_shell(r) + V_H(r) + v_xc(r)

- **The nucleus.** `NUCLEUS_MODEL point`: V_nuc = -Z / r. This is
  the one model of the first version, as in DESIGN 25.5. A nucleus
  of finite size (TODO R27) changes this term, the starting values
  of 28.6, and nothing else.
- **The charged shell,** carried over from `atomSCF` (ruled
  2026-12-23). A charge Q_s spread over a sphere of radius R_s:

      V_shell = -Q_s / R_s     inside R_s
      V_shell = -Q_s / r       outside it

  A positive Q_s attracts electrons. With Q_s = 0, the default,
  there is no shell. It is a way of binding an electron that the
  bare atom does not hold, such as the outermost electron of a
  negative ion.
- **The other electrons** (the Hartree potential):

      V_H(r) = (1/r) * integral from 0 to r of n(r') dr'
               + integral from r to R_max of n(r') / r' dr'

- **Exchange and correlation,** v_xc, a function of rho(r) alone
  (28.8).

