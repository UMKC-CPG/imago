### 28.4 The Grid

The grid is that of `atomSCF`, made by the same shared module
(`O_RadialGrid`, `src/radialGrid.f90`), so that the two programs can
be compared point by point (check 1 of 28.14). The module's comments
say its author did not know what the parameters mean. This
subsection states it; the same explanation goes into the comments
of the new program.

**The formula.** Three numbers are read: the largest radius
R_max, and two that are called here the inner fineness A and the
points per e-fold B. With

    a = exp(-A) / Z            Z the nuclear charge

point i (counted from 1) is at

    r_i = a [ exp((i - 1) / B) - 1 ]

and the number of points is the largest N with r_N not above R_max.
The first point is the nucleus, r_1 = 0.

**What it produces.**

- *Near the nucleus,* where r is much less than a, the exponential
  is nearly linear and the points are evenly spaced, a / B apart.
- *Far from it,* where r is much more than a, each point is a fixed
  percentage beyond the one before: the ratio is exp(1 / B). There
  are B points in every stretch over which r grows by the factor
  e = 2.718, whatever the stretch.
- *The change-over* between the two is near r = a.

The spacing at radius r is (r + a) / B. This is also the rate at
which r changes with the point number, dr/di, which is what the
module stores in its second array (`radialPoints2`), and it is the
weight every integral over the grid needs: an integral over r of
f(r) is the integral over i of f(r_i) (dr/di).

**What each number changes.**

- *R_max* cuts the grid off. Raising it adds points at the outer
  end only, B of them for each factor of e. It must lie beyond the
  place where the outermost orbital has died away.
- *A* sets where even spacing gives way to proportional spacing,
  and so how close to the nucleus the first points lie. Raising A
  by 1 moves the change-over radius inward by the factor e and adds
  B points, all of them inside the old change-over radius. Nothing
  outside it changes.
- *B* sets the fineness everywhere. Doubling it halves the spacing
  at every radius and doubles the number of points.
- *Z* enters through a only: the inner part of the grid shrinks in
  proportion to 1 / Z, as the innermost orbital does.

**With the values every shipped atom uses** (R_max = 80, A = 5,
B = 50), the spacing is 2% of the radius, 0.02 Bohr at r = 1 and
0.10 Bohr at r = 5, for every element, and:

| Element | Z | Points | a (Bohr) | First step (Bohr) | Inside 1 Bohr |
| --- | --- | --- | --- | --- | --- |
| H | 1 | 470 | 6.7e-3 | 1.4e-4 | 251 |
| Si | 14 | 602 | 4.8e-4 | 9.7e-6 | 382 |
| Fe | 26 | 633 | 2.6e-4 | 5.2e-6 | 413 |
| U | 92 | 696 | 7.3e-5 | 1.5e-6 | 477 |

**When a user would change them.** A diffuse orbital of a negative
ion or of an atom in a charged shell may need a larger R_max.
Checking that a result does not depend on the grid is done by
raising B. A is raised if the innermost orbital of a heavy element
in the Dirac equation is not resolved; whether the present value
serves uranium is something the checks of 28.14 show.

**The three numbers are input** (28.12) under names that say what
they are, and their values are written in the record. They are not
written into the Fortran.

**Integrals over the grid** use Simpson's rule in the point number
i, with dr/di as the weight. `atomSCF` does the same: the alternating
factors 2 and 4 in its sums and the division by 3 that its comments
question are Simpson's rule. Running integrals (the charge inside
each radius, needed for the electrostatic potential) use a rule of
the same order that gives a value at every point; `atomSCF` fits a
spline to the density for this, with a library of 600 lines that is
not carried over. PSEUDOCODE states the rules.

