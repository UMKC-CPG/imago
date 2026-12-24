## 28. `atomRSCF`: the Atom on a Radial Grid

*Serves VISION Goal 9 ("the atomic functions are made at the level
of the layer"). Placed by ARCHITECTURE 17.6, whose rulings of
2026-12-23 this section follows. It is the design of TODO R26 and
meets the requirement R36 puts on it. PSEUDOCODE 54 is written from
it; nothing under `src/` is to be written from this section
directly.*

*Read by the programmer on 2026-12-23; his rulings are in 28.18.
Paragraphs marked "amended" were changed after that reading, while
PSEUDOCODE 54 was written and checked against this section.*

### 28.1 Problem

The basis route of ARCHITECTURE 17 has three steps: solve the atom
on a grid, fit its potential with Gaussians, solve the atom again in
a list of Gaussians. `basisContract` (DESIGN 25) is the third step
and can solve the Schroedinger, the scalar-relativistic and the Dirac
equation. The first step is still `atomSCF`, which can solve only
the Schroedinger equation. A relativistic basis is therefore made
today in a non-relativistic potential, which is adequate for light
elements and wrong for heavy ones (ARCHITECTURE 17.4).

`atomRSCF` is the first step for all three equations. Four things
are asked of it:

1. **The potential,** in the file `gaussFit` reads. This is what the
   program is for.
2. **One statement of the physics** (equation, functional, nucleus,
   occupations and the rest), written once, here, in a form the
   later steps can read, so that the atom, the basis and the engine
   can be held to the same physics.
3. **Measures of how far each orbital and the density reach,** for
   the step that chooses an element's Gaussian list.
4. **The orbitals themselves on the grid,** as the check on what
   `basisContract` finds in Gaussians.

`atomSCF` is the guide. 28.15 goes through everything it does and
says what is kept, what is changed and what is dropped, with the
reason for each.

### 28.2 Units, Symbols and the Three Equations

**Hartree atomic units throughout.** Lengths in Bohr, energies in
Hartree. `atomSCF` works in Rydberg and stores most potentials
multiplied by r; neither is carried over. The speed of light is
c = 1 / alpha = 137.035999..., from `fineStructure` in
`constants.f90`, as in DESIGN 25.2. An orbital energy E is measured
from the rest energy of the electron in all three equations, so a
bound orbital has a negative E in each and the three can be
compared.

**Symbols.** For an orbital, P(r) = r R(r) is the radial function
of DESIGN 25.3: P(r)^2 dr is the probability of finding the electron
between r and r + dr (for the Schroedinger equation; the other two
add a small second part, below). V(r) is the whole potential the
electron moves in (28.7). l is the orbital angular momentum, and for
the Dirac equation kappa carries l and j together as in 25.3:

    j = l + 1/2 :  kappa = -(l + 1)
    j = l - 1/2 :  kappa = +l

**`schroedinger`:**

    -(1/2) P''  +  [ l(l+1) / (2 r^2)  +  V ] P  =  E P

**`dirac`:** each orbital has a large component P and a small
component Q, and

    P' = -(kappa / r) P  +  2 c M Q
    Q' = +(kappa / r) Q  -  [ (E - V) / c ] P

    M(r) = 1 + (E - V(r)) / (2 c^2)

The probability between r and r + dr is (P^2 + Q^2) dr. The first
line, solved for Q, is Q = (P' + kappa P / r) / (2 c M); for a slow
electron M is 1 and this is the rule by which DESIGN 25.3 builds its
small-component functions, so the two programs mean the same thing
by "small component".

**`scalar`:** the Dirac equation with its dependence on the
direction of the spin averaged out. It must be the equation
`basisContract` solves under the same name (DESIGN 25.4), because
the fourth check of ARCHITECTURE 17.8 compares the two programs
orbital by orbital. 25.4 defines it for Gaussians by averaging the
matrix W over the two j values of an l with weights l and l + 1.
Carried out on the Dirac equations above, the same average gives

    P' = +(1 / r) P  +  2 c M Q
    Q' = -(1 / r) Q  +  [ l(l+1) / (2 M c r^2)  -  (E - V) / c ] P

with the same M. (The average of kappa over the two j values is -1,
and the average of kappa^2 is l(l+1) + 1; the first gives the 1 / r
terms and the second the l(l+1) term.) Eliminating Q gives one
second-order equation,

    -(1/(2M)) [ P'' - l(l+1) P / r^2 ]
        -  (V' / (4 M^2 c^2)) (P' - P / r)  +  V P  =  E P

which is the scalar-relativistic equation of Koelling and Harmon
(1977). For l = 0 it is identical to the Dirac equation with
kappa = -1, as 25.4 says it must be. The probability between r and
r + dr is

    [ P^2  +  Q^2  +  l(l+1) P^2 / (2 M c r)^2 ] dr

which is the average over the two j values of the Dirac P^2 + Q^2
and agrees with the normalization of 25.4.

*Found 2026-12-24 (28.14, results of checks 4 and 5) and ruled on
the same day.* Two statements of this subsection do not hold as the
chain needs them. The equation above is the `scalar` of 25.4 only
for l = 0; for l > 0 the two differ in the fourth order of Z/c, and
`basisContract` solves the other one (TODO R49). And the
probability above is not the one of the NIST scalar tables, which
is P^2 alone (TODO R50). **For `scalar`, 28.20 now governs:** the
equation is that of 25.4 and the probability is P^2. What is said
of `scalar` here and in 28.5 and 28.6 describes the program as it
is coded today, until the pseudocode and code follow 28.20.

**One form for all three.** Write the Schroedinger equation with
the second function G = P' - P / r:

    P' = +(1 / r) P  +  G
    G' = -(1 / r) G  +  [ l(l+1) / r^2  +  2 (V - E) ] P

Each of the three is then a pair of first-order equations

    P' = a(r) P + b(r) Q
    Q' = c(r) P + d(r) Q

with its own four coefficient functions, and one integration routine
serves all three (28.6). `schroedinger` remains a branch in its own
right, as ARCHITECTURE 17.3 requires: its coefficients do not
contain the speed of light, so nothing is lost to cancellation.

Neither relativistic form contains the derivative of the potential
when written as a pair. That matters at a point nucleus, where V'
grows as 1 / r^2.

### 28.3 The Orbitals and Their Electrons

**Every orbital is listed in the input,** with n, l, the number of
electrons it holds, and whether it is core or valence (28.12).
`atomSCF` instead builds the core from a list of fifteen orbitals
written into its source, each taken as full, and reads only the
valence orbitals. A program that is told every orbital has no such
list to outgrow, and an ion with a hole in an inner orbital can be
stated. The driver (ARCHITECTURE 17.7) will write the list from the
element data, as `makeBDB.py` writes the valence part today.

**The number of electrons may be a fraction, and may be zero.** A
fraction is how a partly filled orbital of a spherical atom is
stated. An orbital with no electrons adds nothing to the density and
is solved once, after convergence, so that its energy and reach are
in the record; `atomSCF` treats such an orbital the same way.

**The sum of the electrons need not equal the nuclear charge.** An
ion is stated by its occupations.

**Equal numbers of spin-up and spin-down electrons** (ARCHITECTURE
17.6, ruled 2026-12-23). An orbital's electrons are not divided by
spin. So that two spin directions can be added later for
`schroedinger` and `scalar`, the density and the electrons'
potential are held as arrays with an index for the spin direction
whose only value is 1 in this version.

**For `dirac`, each listed orbital becomes two,** one for each j
(one only, for l = 0). The electrons are divided in proportion to
the number of states each holds:

    j = l - 1/2 :  electrons * l / (2l + 1)
    j = l + 1/2 :  electrons * (l + 1) / (2l + 1)

A full p orbital of 6 electrons becomes 2 and 4. A d orbital holding
6 of its 10 becomes 2.4 and 3.6. This is the spherical average with
every state of the orbital equally filled, and it is the same
division `atomSCF` writes for its unfinished relativistic option.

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

### 28.5 Solving for One Orbital: the Plan

For a given potential, an orbital (n, l) or (n, l, j) is found by
choosing a trial energy, integrating the pair of equations of 28.2
outward from the nucleus and inward from large r, and adjusting the
energy until the two pieces join. This is what the second solver of
`atomSCF` does. What is changed is how the first trial energy is
found.

**`atomSCF` uses two solvers.** While the potential is far from
converged it writes the Schroedinger equation as a matrix over the
grid points and takes its lowest solutions, which needs no trial
energy. Once the potential is nearly converged it changes over to
integration, starting from the energies of the iteration before.

**`atomRSCF` uses integration only, and finds the first trial
energy by counting nodes.** An orbital (n, l) has n - l - 1 nodes
(radii other than zero at which P changes sign); this holds for the
large component in the relativistic equations as well. Integrating
outward at a trial energy and counting the nodes says at once
whether the energy is too high (too many nodes) or too low (too
few or just enough). Halving the interval between an energy known
to be too low and one known to be too high closes in on the orbital
from any start. No matrix is needed.

The reason for the change is the Dirac equation. A matrix over the
grid points made from its two first-order equations has solutions
that belong to no electron state, and separating them from the true
ones is a known difficulty. Node counting has no such difficulty and
is the same for all three equations. It is the method of the atomic
program of Certik, Pask and Vackar (2013), among many others.

*What is given up:* the matrix solver returns an energy for every
orbital, bound or not. Node counting finds bound orbitals only. An
orbital that is not bound is reported as not bound (28.6) and no
energy is given for it. *Considered and not adopted:* keeping the
matrix solver for `schroedinger` and `scalar` alone, which would
give the program two ways of starting that could disagree.

### 28.6 Solving for One Orbital: the Steps

1. **Bracket.** The upper end of the energy interval is just below
   zero. The lower end starts at the energy the orbital would have
   with no other electrons, -Z^2 / (2 n^2), and is lowered by
   doubling until the trial there is certainly too low. The first
   trial energy is the middle of the interval, or, from the second
   self-consistency iteration on, the orbital's energy in the
   iteration before.
2. **Halve by node count** while the outward solution at the trial
   energy has more nodes than n - l - 1 (too high) or fewer (too
   low). With exactly that many nodes the trial is close enough for
   steps 3 and 4.
3. **Integrate from both ends.** Outward from the nucleus to the
   *turning point*, the outermost radius at which
   V + l(l+1) / (2 r^2) is below E (the outermost place an electron
   of that energy and angular momentum could be found if it obeyed
   classical mechanics; amended 2026-12-23 to include the second
   term), and
   inward from *practical infinity*, a radius beyond which the
   orbital is negligible, to the same point. The inward piece is
   scaled so that P is continuous there. The second function (Q or
   G) then has a jump at the turning point unless E is an orbital
   energy.
4. **Correct the energy from the jump.** For a function that
   satisfies the equation everywhere except for a jump at r_t, the
   energy that makes the whole function stationary differs from the
   trial energy by an amount proportional to the jump:

       schroedinger:
         dE = (1/2) P(r_t) [ G_out - G_in ] / (integral of P^2)
       dirac and scalar:
         dE = c P(r_t) [ Q_out - Q_in ] / (norm)

   where "out" and "in" are the values just inside and just outside
   r_t and the norm is the integral of the probability of 28.2.
   Steps 3 and 4 repeat until dE is below the tolerance. If a
   corrected energy leaves the interval of step 2, the interval is
   halved instead.

   *The signs above were derived by Claude for this section and are
   to be confirmed when the pseudocode is written; a wrong sign
   cannot pass check 2 of 28.14, since the iteration then moves away
   from the exact energy.*
5. **Normalize** so that the integral of the probability is 1, with
   P positive next to the nucleus, the sign rule of DESIGN 25.8.

**The step-by-step integration** is by an Adams formula in the
point number i. `atomSCF` uses a pair of them: one that predicts
the next point from earlier ones, and one that corrects the
prediction using the equation at the new point. *Amended
2026-12-23:* `atomRSCF` uses the correcting formula alone. Because
each of the three equations is linear in P and its second function,
that formula can be solved exactly for the new point, as two
equations in two unknowns, and no prediction is needed. PSEUDOCODE
54.8 gives the order and the formulas.

**The first points next to the nucleus** cannot come from the
integration formula, which needs several earlier points, and are
set from the known behaviour of the solution there. With a point
nucleus V approaches -Z / r, and P varies as a power of r:

    schroedinger:   P ~ r^(l+1)
    dirac:          P ~ r^g,   g = sqrt( kappa^2 - (Z/c)^2 )
    scalar:         P ~ r^g,   g = sqrt( l(l+1) + 1 - (Z/c)^2 )

with the second function in a fixed ratio to P:

    dirac, kappa < 0:   Q / P = Z / ( c (kappa - g) )
    dirac, kappa > 0:   Q / P = (kappa + g) c / Z
    scalar:             Q / P = (g - 1) c / Z      (l > 0)
                        Q / P = -Z / ( c (1 + g) ) (l = 0)

(Each pair of forms is the same number; the one shown is the one
that does not subtract two nearly equal quantities.) The power g is
less than l + 1: this is the behaviour DESIGN 25.5 describes, which
Gaussians cannot follow and a grid can.

*Amended 2026-12-23 while the pseudocode was written.* **These
forms hold only very close to the nucleus, and for a light atom the
first grid points are not that close.** In the relativistic
equations the power g and the fixed ratio describe the solution
where r is much less than Z / (2 c^2), which is 2.7e-5 Bohr times Z.
Farther out the solution goes over to the non-relativistic shape,
r^(l+1). The second grid point of silicon is at 1e-5 Bohr, inside
that region; that of hydrogen is at 1.4e-4 Bohr, five times outside
it, and with `LIGHT_SPEED_FACTOR` at 16 it is a thousand times
outside. A power series in r about the nucleus does not bridge the
two regions: for `scalar` it converges only inside Z / (2 c^2).

So the first grid points are reached by a short integration of
their own. It begins at a radius far inside both the second grid
point and Z / (2 c^2), where the forms above are exact to one part
in a million, and it steps outward evenly in the logarithm of r, by
a method that needs no earlier points, to grid points 2 to 5. The
same procedure serves all three equations (for `schroedinger` it
begins from r^(l+1)) and every element, and it does not constrain
the grid numbers of 28.4. Inside the fifth grid point the potential
of the electrons, which is nearly constant there and thousands of
times smaller than that of the nucleus, is taken by straight-line
interpolation between grid points. `atomSCF` sets its first points
from three terms of the Schroedinger series, which has no second
region to cross.

**The first points at practical infinity** are set from the decay
of a bound orbital, P ~ exp(-q r) with q = sqrt(-2E) for
`schroedinger` and q = sqrt(-2E - E^2 / c^2) for the other two, and
the second function in the ratio the equations give for that decay.

**An orbital that is not bound.** If the outward solution at an
energy just below zero still has too few nodes, the potential holds
no such orbital. `atomSCF` meets this case by setting the energy to
-0.0001 and carrying on, which lets a search begin but hides the
fact. `atomRSCF` does this instead:

- an orbital that holds electrons and is not bound stops the program
  with a message that names the orbital and says that the atom as
  stated does not hold that electron, and that a charged shell
  (28.7) is the means provided for binding it;
- an orbital with no electrons that is not bound is written in the
  record as not bound, with no energy and no measures.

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

### 28.8 The Functionals

**The interface.** One routine takes the name of the functional,
whether the relativistic correction to exchange is on, and the
density rho at one point; it returns e_xc, the exchange-correlation
energy for each electron, and v_xc, the potential. Nothing else in
the program knows which functional is in use. Each functional
behind it is written to the contract of ARCHITECTURE 18.2 (the
density and the spin difference in; the energy and the potential of
each spin direction out), with the spin difference always zero in
this version, so that a functional can later move into the shared
module of ARCHITECTURE 18 without a change to its arguments. A
functional that needs the gradient of the density (`pbe`), the
functionals of `libxc`, and functionals of Imago's own are later
additions behind this interface (ARCHITECTURE 17.6; TODO R39).

**The names are those of `xc_code.dat`** (R36). The first version
offers the three that do not use the gradient:

| Name | Correlation |
| --- | --- |
| `wigner` | Wigner 1934 |
| `ceperley-alder` | Ceperley and Alder 1980; fit of Perdew and Zunger 1981 |
| `hedin-lundqvist` | Hedin and Lundqvist 1971 |

**A fourth, for reference only** (ruled 2026-12-23):
`vosko-wilk-nusair`, the fit of Vosko, Wilk and Nusair (1980) to
the same Ceperley-Alder energies, in the form for equal spin
populations. It is the functional of the published tables of check
5 (28.14). The engine does not offer it yet, so it is not in
`xc_code.dat`; the record marks a run made with it as
`reference_only`, and the driver is to refuse it for a basis until
the engine has it. Its formula, with x = sqrt(r_s),
X(x) = x^2 + b x + c and Q = sqrt(4 c - b^2):

    e_c = A { ln(x^2 / X(x)) + (2 b / Q) atan(Q / (2x + b))
              - (b x0 / X(x0)) [ ln((x - x0)^2 / X(x))
                + (2 (b + 2 x0) / Q) atan(Q / (2x + b)) ] }
    v_c = e_c - (x / 6) de_c/dx
    A = 0.0310907, x0 = -0.10498, b = 3.72744, c = 12.9352

(The symbol c is the constant of the fit here, not the speed of
light.) *These constants are written from memory and are to be
compared with the paper before the functional is used; the tests
of the pseudocode check that v_c is the derivative the formula
implies and that the published energies are reproduced, which a
wrong constant would not survive.*

**The formulas,** in Hartree, with the density parameter
r_s = (3 / (4 pi rho))^(1/3):

    exchange (all three):
      e_x = -(3/4) (3/pi)^(1/3) rho^(1/3) = -0.458165 / r_s
      v_x = (4/3) e_x

    wigner:
      e_c = -0.44 / (r_s + 7.8)
      v_c = -0.44 (4 r_s / 3 + 7.8) / (r_s + 7.8)^2

    hedin-lundqvist, with x = r_s / 21:
      e_c = -0.0225 [ (1 + x^3) ln(1 + 1/x) + x/2 - x^2 - 1/3 ]
      v_c = -0.0225 ln(1 + 1/x)

    ceperley-alder, r_s >= 1:
      e_c = g / (1 + b1 sqrt(r_s) + b2 r_s)
      v_c = e_c (1 + (7/6) b1 sqrt(r_s) + (4/3) b2 r_s)
                / (1 + b1 sqrt(r_s) + b2 r_s)
      g = -0.1423, b1 = 1.0529, b2 = 0.3334

    ceperley-alder, r_s < 1:
      e_c = A ln(r_s) + B + C r_s ln(r_s) + D r_s
      v_c = A ln(r_s) + (B - A/3) + (2/3) C r_s ln(r_s)
            + (2 D - C) r_s / 3
      A = 0.0311, B = -0.048, C = 0.0020, D = -0.0116

In each case v = d(rho e)/d(rho), and the constants are carried in
double precision with exact fractions.

**The relativistic correction to exchange** (MacDonald and Vosko
1979), when the input asks for it. With

    beta = (3 pi^2 rho)^(1/3) / c  =  0.0140 / r_s
    eta  = sqrt(1 + beta^2)
    xi   = ln(beta + eta)

the exchange above is multiplied by

    e_x:  1 - (3/2) [ (beta eta - xi) / beta^2 ]^2
    v_x:  -1/2 + (3/2) xi / (beta eta)

Both factors are 1 at low density and fall below 1 where the density
is high, close to a heavy nucleus. These are the factors `atomSCF`
applies. It is refused with `EQUATION schroedinger`. The engine has
no such correction (ARCHITECTURE 17.6), so a basis made with it
carries that fact in the record.

**Ceperley-Alder and the correction to exchange are not coded
here at all.** RULED 2026-12-23, later the same day than the ruling
of the next paragraph. `atomRSCF` compiles the module of functionals
that the engine compiles, `O_XCFunctionals` (ARCHITECTURE 18), and
takes from it every functional the module holds. It holds
Ceperley-Alder (DESIGN 29.3), and the relativistic correction to
exchange as a routine of its own (DESIGN 29.12) whose result
`atomRSCF` adds to that of whichever functional is in use. Each
functional is called to the contract of ARCHITECTURE 18.2, with a
spin difference of zero. The formulas above for those two remain as
the statement of what `atomRSCF` expects of the module.

**The formulas of Wigner and of Hedin-Lundqvist are coded a second
time,** beside the engine's own routines in `potentialUpdate.F90`,
until each is moved into that module (ruled 2026-12-23; TODO R38).
The reference functional of Vosko, Wilk and Nusair is coded here
and nowhere else, since the engine does not have it. Three things
keep the duplication visible:

- a comment at the head of the functional module of `atomRSCF`
  names the engine's routines and the test;
- a comment beside the engine's routines names the module and the
  test. That comment is an edit to the engine's source and waits for
  the pseudocode of this section, which will say exactly where it
  goes;
- a test evaluates both codings over a range of densities and
  compares them (check 6 of 28.14).

**The two codings do not agree today, and the test says by how
much.** Reading both on 2026-12-23 showed:

- *Wigner.* The engine's constants are rounded to three figures
  and its result is smaller in size by 0.08% to 0.12%. `atomRSCF`
  uses the unrounded form; the engine is to follow (R40). Until it
  does the test allows this difference and no more.
- *Hedin-Lundqvist.* The same formula in both. The engine carries
  some constants in single precision, a difference near one part in
  ten million.
- *Ceperley-Alder.* **The engine appears to apply half the
  correlation.** Its routines add an exchange energy in Rydberg to
  a correlation energy computed with the constants above and then
  halve the sum to reach Hartree. The constants above are already
  in Hartree: A = 0.0311 is (1 - ln 2) / pi^2, the known
  high-density coefficient in Hartree, and `atomSCF`, which works in
  Rydberg, doubles every one of them. If that reading is right the
  engine's codes 101, 301, 150 and 350 have had half the correlation
  of the functional they name. This is recorded as TODO R42 and is
  the programmer's to confirm against the paper; nothing in the
  engine is changed by this section. DESIGN 29, drafted the same
  day, takes the engine's correction up, and by the ruling above
  `atomRSCF` then uses the corrected routine itself, so that for
  this functional there are no two codings to compare.

`atomSCF`'s own codings of Ceperley-Alder and Hedin-Lundqvist are
wrong in other ways (R41) and are not the model for anything here.

### 28.9 Reaching Self-Consistency

The loop is that of `atomSCF`, restated in Hartree:

1. **Start** from a density of simple form holding the right number
   of electrons, n(r) = N (d^3 / 2) r^2 exp(-d r), with the decay
   constant d an input (`atomSCF` has 0.5 written in its source).
   Compute the electrons' potential V_H + v_xc from it.
2. **Solve every orbital that holds electrons** in the present
   input potential (28.5, 28.6).
3. **Form the density** and write the integrated charge (28.7).
4. **Compute the output potential** V_H + v_xc from that density.
5. **Measure the change:** the largest difference, over the grid,
   between the output and the input potential of the electrons, in
   Hartree. If it is below the tolerance the atom is converged.
6. **Mix:** the next input potential is the input potential plus
   the mixing factor times (output minus input). If the change of
   step 5 is larger than in the iteration before, the mixing factor
   is multiplied by 0.8, but never taken below a floor. The starting
   factor, the reduction and the floor are input; `atomSCF` reads
   the first and has 0.8 and 0.25 in its source.
7. Repeat from 2 until converged or until the iteration limit. On
   reaching the limit without convergence the program writes its
   log and its record, says so in both, and writes no potential
   file: a potential that is not converged must not reach the fit.

After convergence every orbital, including those with no electrons,
is solved once more in the final potential, the measures of 28.11
are taken, and the output is written.

*Changed from `atomSCF`:* its measure of the change divides the
difference by 1 plus the sum of two potentials. The potential of the
electrons can be negative, so that divisor can pass through zero.
The plain difference in Hartree has no such defect.

### 28.10 The Total Energy

    E_total = sum over k of w_k E_k
              - (1/2) integral of n V_H
              - integral of n v_xc
              + integral of n e_xc

The first term already holds the attraction of the nucleus and of
the shell, the electrons' repulsion counted twice, and v_xc; the
others remove the double counting and replace v_xc by the energy.
The four terms and their sum go in the log and the record. The total
energy is not handed to any later step. It is there because it is
the number published tables give (check 5 of 28.14).

`atomSCF` also prints each orbital's kinetic and potential energy
and a test of the virial theorem. The two orbital energies are kept
for `schroedinger` and left out for the other two. The virial test
is not carried over (amended 2026-12-23): it needs the correlation
part of the energy and of the potential on their own, and a
functional written to the contract of ARCHITECTURE 18.2 returns
exchange and correlation together.

### 28.11 Measures of Reach

**For every orbital,** from its probability p(r) of 28.2 on the
grid:

- its energy, and whether it is bound;
- the number of nodes of P and their radii;
- the peak radius: where p is largest;
- the mean radius: the integral of r p;
- r50, r90 and r99: the radii inside which 50%, 90% and 99% of the
  electron is found;
- the root-mean-square radius;
- for `dirac` and `scalar`, the share of the probability that is
  not P^2 (the weight of the small component of DESIGN 25.4).

The definitions are those of DESIGN 26.4, so that a number here and
the number `basisQuality.py` gives for the same orbital in Gaussians
can be set side by side. One difference is stated in the record:
26.4 works with P^2 of the function in the basis file, scaled to
hold one electron, while the probability here includes the small
part. For a valence orbital the two differ by far less than the
digits reported.

`atomSCF` computes the nodes, the extrema and the 90% and 99% radii
and prints them in its log. They are kept and moved to the record.

**For the density,** taken three ways (all electrons, core only,
valence only): the radii inside which 50%, 90%, 99% and 99.9% of
that charge is found, and its mean radius. The valence radii are
the element-specific lengths that the rule for an element's smallest
exponent (TODO R35) can draw on, beside the tabulated covalent and
ionic radii.

### 28.12 Input

One file, `atomRSCF.dat`, in the directory the program is started
in, in the labelled form of `atomSCF.dat` and read with the shared
reader (`O_ReadDataSubs`). First a title line, then:

| Label | Holds |
| --- | --- |
| `ELEMENT_NAME` | the element's symbol |
| `ATOMIC_NUMBER` | Z |
| `EQUATION` | `schroedinger`, `scalar` or `dirac` |
| `NUCLEUS_MODEL` | `point` |
| `NUCLEAR_ALPHA` | the cut-off of 28.13, as in DESIGN 25.5 |
| `LIGHT_SPEED_FACTOR` | a multiplier on c; 1.0 in every real use |
| `BARE_NUCLEUS_TEST` | 1 leaves out the electrons' potential; else 0 |
| `FUNCTIONAL` | a name of 28.8 |
| `EXCHANGE_RELATIVISTIC` | 1 for the correction of 28.8, else 0 |
| `SHELL_CHARGE` | Q_s of 28.7; 0 for no shell |
| `SHELL_RADIUS` | R_s of 28.7 |
| `RADIAL_GRID` | R_max, A and B of 28.4 |
| `MAX_ITERATION` | the iteration limit |
| `CONVG_TOLERANCE` | the tolerance of 28.9 step 5, in Hartree |
| `MIXING` | starting factor, reduction and floor of 28.9 |
| `INITIAL_DENSITY_DECAY` | d of 28.9 step 1 |
| `FIT_SETTINGS` | number of terms, smallest and largest exponent |
| `NUM_ORBITALS` | a count, then one line for each orbital |

An orbital's line holds n, l, its number of electrons, and the word
`core` or `valence`.

**No value has a default inside the program.** Every label must be
present. The values used for a released basis are the driver's to
write, in one place, from the element data.

**`EQUATION`, `NUCLEUS_MODEL` and `LIGHT_SPEED_FACTOR`** have the
names, the values and the meaning they have in `basisContract.dat`
(DESIGN 25.7). The names and the speed of light come from one
module that both programs compile (28.16). With a
`LIGHT_SPEED_FACTOR` other than 1.0 the program writes its log, its
record and its orbitals and no potential file, for the reason 25.7
gives.

**`BARE_NUCLEUS_TEST`** exists for check 2 of 28.14 and for nothing
else. With the value 1 the potential of the electrons (V_H and
v_xc) is left out, the orbitals are solved once in the potential of
the nucleus and the shell, and no potential file is written, as
with a changed speed of light.

**`FIT_SETTINGS`** are copied into the head of the potential file
for `gaussFit`. `atomSCF` has 30 terms and the exponents 0.12 and
10,000,000 in its source. In the mode that file selects, `gaussFit`
uses the two exponents only to lay out its starting list and then
moves every exponent freely; the number of terms is the one setting
that is held (28.16).

**Refused at input,** each with a message that names the label:
an `EQUATION`, `NUCLEUS_MODEL` or `FUNCTIONAL` that is not in the
list; `EXCHANGE_RELATIVISTIC 1` with `schroedinger`; an orbital with
l not below n, with a negative number of electrons or with more than
2 (2l + 1); the same (n, l) twice; a shell charge with a radius that
is not positive. *Amended 2026-12-23,* three more:

- **`EQUATION dirac_high_j`.** That is a choice of what
  `basisContract` writes; the potential for such a basis is that of
  a `dirac` atom.
- **A nuclear charge of c or more** with a relativistic equation,
  where the power g of 28.6 is not a real number. No element is
  near it (Z / c is 0.67 for uranium); it can be reached only by
  lowering `LIGHT_SPEED_FACTOR`.
- **An orbital with l above 3.** Nothing later in the chain holds a
  g orbital (ARCHITECTURE 17.3), and no element through Z = 120
  has an electron in one. The solver itself has no such limit, and
  the number is one named parameter. This is a limit on the l of
  the large component, by which an orbital is labelled. In the
  Dirac equation the small component of an orbital has an angular
  part one unit of l away from that of the large component, so an
  f orbital with j = 7/2 has a small component with the angular
  form of a g function. That needs nothing here: on the grid the
  small component is only the radial function Q, and its angular
  part is never formed. It will matter in the engine, for a basis
  file that carries both components (TODO R28).

**Not carried over from `atomSCF.dat`:** `SPIN_POLARIZATION_FLAG`
and `RELATIVISTIC_FLAG`, replaced by `EQUATION` and the ruling on
spin; `EXCHANGE_CORRELATION_CODE`, replaced by `FUNCTIONAL`;
`MAX_ORB_ANGMOM_QN`, `NUM_CORE_ORBITALS` and `NUM_VALE_ORBITALS`,
replaced by the list of orbitals.

### 28.13 Output

Five files. The program refuses to overwrite any of them, as
`atomSCF` and `basisContract` do.

**`numericalPot.dat`**, the potential for `gaussFit`, in exactly the
layout `atomSCF` writes, since `gaussFit` is used unchanged: seven
labelled settings, then one line for each grid point after the
first, holding r, the potential to be fitted, and the whole
potential. The potential to be fitted is

    V_fit(r) = V(r) + Z exp(-alpha_nuc r^2) / r

that is, the whole potential with the short-range part of the
nuclear attraction taken out. What is left is smooth at the nucleus
and can be fitted by Gaussians; `basisContract` and the engine put
the short-range part back in closed form (DESIGN 25.5). `atomSCF`
does the same. *One difference:* with a charged shell, `atomSCF`
also takes out a share of the shell's potential, which nothing
later puts back. Here the shell's potential stays whole inside
V_fit.

**`numericalRho.dat`**, in the layout of `atomSCF`: r, half the
radial density, the same half again, and the whole. The two halves
are the spin-down and spin-up columns of the old file.

**`numericalOrbitals.dat`**, new: for every orbital a header line
(n, l, twice j, the number of electrons, the energy) followed by one
line for each grid point with r, P and the second function. No
program reads this file yet; its first reader will be the test that
compares it with `basisContract` (check 4), and its layout is free
to change until then.

**`atomRSCF.toml`**, the record, read with `tomllib` by tests and
scripts (ARCHITECTURE 13). It holds:

- *the statement of the physics* of ARCHITECTURE 17.6: equation,
  functional, whether exchange is corrected, the spin treatment
  (`equal`), the nucleus model and cut-off, the speed of light used,
  the shell, and every orbital with its electrons;
- the grid numbers and the number of points; the fit settings;
- whether the atom converged, in how many iterations, the last
  change of the potential, and the integrated charge;
- the terms of the total energy (28.10);
- for every orbital, the measures of 28.11;
- for the density, the measures of 28.11.

**`atomRSCF.out`**, the log, for a person: the input as read, one
line for each iteration (the change of the potential, the mixing
factor, the integrated charge and its difference from the number of
electrons), and the final tables.

### 28.14 Checks

Each is a test the program could fail.

1. **Against `atomSCF`.** `schroedinger`, `wigner`, with the grid
   and occupations of the shipped silicon and iron atoms: the
   potential file against the shipped `numericalPot.dat`, point by
   point, and the orbital energies against `atomSCF.out`. Check 7 of
   ARCHITECTURE 17.8. Both programs converge to 10^-8, but their
   rules of integration differ, so agreement is asked to 10^-6
   Hartree, a first estimate that the first run settles. Silicon is
   an automated test; iron is compared by hand.
2. **One electron and a bare nucleus.** One orbital holding one
   electron, with the electrons' potential switched off for the
   test, for Z = 1, 14, 26, 80 and 92. `schroedinger` against
   -Z^2 / (2 n^2); `dirac` against the closed form of DESIGN 25.9
   check E; `scalar` against `dirac` for l = 0, where they are the
   same equation. This tests the solver of 28.5 and 28.6 against
   exact answers, and shows whether the grid serves a heavy nucleus.
3. **The limit of slow electrons.** `dirac` and `scalar` with
   `LIGHT_SPEED_FACTOR` raised in steps of two against
   `schroedinger`: the differences must fall by four at each step,
   as in DESIGN 25.9 check D.
4. **`basisContract` in the same potential.** The potential of
   `atomRSCF` is fitted, `basisContract` is run in the fit with the
   same equation, and its energies and mean radii are compared with
   the grid's, orbital by orbital. Check 4 of ARCHITECTURE 17.8. It
   is the test that the two programs mean the same equation by
   `scalar`.
5. **Published energies.** Total and orbital energies against the
   tables of Kotochigova and others (1997), which give every atom
   from hydrogen to uranium in the non-relativistic, the
   scalar-relativistic and the Dirac local-density approximations.
   Check 5 of ARCHITECTURE 17.8. **Those tables use the functional
   of Vosko, Wilk and Nusair, which the engine does not offer,** and
   the relativistic correction to exchange of 28.8. The check is
   therefore made with the reference functional of 28.8.
6. **The functionals against the engine's coding** (28.8), over
   r_s from 0.01 to 100: Wigner and Hedin-Lundqvist, the two that
   are coded a second time. Ceperley-Alder and the correction to
   exchange have one coding, tested by DESIGN 29.9.
7. **Independence of the grid.** Silicon and uranium with B doubled
   and with R_max raised from 80 to 120: no orbital energy is to
   move by more than 10^-6 Hartree, a first estimate that the first
   run settles.
8. **Refusals.** Each input error of 28.12 stops the program with
   its message; an orbital that holds electrons and is not bound
   stops it; a run that does not converge writes no potential file.

**Results, 2026-12-24.** Checks 2, 3, 6 and 8 are automated tests
and pass (`src/tests/test_atom_rscf.py`). The others were run by
hand in `jobs/claude/atom_rscf/step6/` (silicon also in
`si_first/`); energies are in Hartree. Three of them found
something that is not settled: the paragraphs marked OPEN.

*Check 1, against `atomSCF`.* The 10^-6 asked for is not met, and
the reason is the accuracy of `atomSCF` with the shipped grid, not
of `atomRSCF`. Largest difference of an orbital energy between
`atomRSCF` (B = 50) and `atomSCF`:

```
            atomSCF with B = 50      atomSCF with B = 100
             (the shipped files)
silicon         4.6e-6                    3e-7
iron            1.1e-5                    2.6e-7
uranium         7.5e-5                    2.6e-6
```

The potentials agree with the shipped files to 1.2e-5 (silicon),
1.6e-5 (iron) and 9.8e-5 (uranium) out to the radius where the
density falls to 10^-8 electrons per cubic Bohr (12.9, 12.5 and
15.8 Bohr). Beyond it the potential of `atomRSCF` is higher by up
to 0.0037, because the functional module returns zero below that
density and `atomSCF`'s functional does not (TODO R47).

*Check 4, `basisContract` in the same potential.* Silicon and iron
and uranium with all three equations. Largest difference between
the basis and the grid (the uranium column is `schroedinger`; the
relativistic uranium atom follows the table):

```
                         silicon     iron       uranium
core s, energy           2.5e-4      3.4e-3     7.1e-3
core p, d, f (not        6e-7        5e-6       8.0e-3
  scalar), energy                               (4f)
outermost orbital,       4.6e-3      8.5e-3     5.9e-2
  energy                 (3p)        (4s)       (7s)
outermost orbital,       -6.8%       -8.1%      -23%
  mean radius
```

The core differences are the cost of fitting the potential with 30
Gaussians. The outermost orbitals are too compact in the basis
because the smallest exponent of the shipped lists, 0.12, cannot
follow their tails; this is the same with every equation and is
the subject of TODO R33 to R37, not of this program.

Uranium with `dirac`: the orbitals with j = 1/2 are higher in the
basis than on the grid, 1s by 0.86, 2s by 0.15, 2p(1/2) by 1.5e-2,
falling to 5e-4 for 6s. At a point nucleus those orbitals rise as
a power of r that is not a whole number, which no list of
Gaussians reproduces; the same 0.5 appears for one electron and a
bare nucleus of charge 92, and it is the reason for the nucleus of
finite size of TODO R27. Every other core orbital agrees to
between 3e-5 and 1.2e-2 (the 4f, as with `schroedinger`).

OPEN. With `scalar` the core p orbitals differ by more: silicon 2p
2.9e-5, iron 2p 2.0e-3 and 3p 2.6e-4, uranium 2p 5.4, 3p 1.3 and
3d 4.8e-2, the basis lower. The cause is
that the two programs do not solve the same equation, contrary to
28.2. `atomRSCF` solves the equation of Koelling and Harmon;
`basisContract` averages the matrix W of the Dirac problem over the
two j (25.4). The two are the same for l = 0 and differ for l > 0
in the fourth order of Z/c. Shown with one electron and a bare
nucleus, where the Schroedinger and Dirac energies of the two
programs agree to 10^-7 of the energy:

```
          Koelling-Harmon     averaged W       difference
          (atomRSCF)          (basisContract)
Z = 26  2p    -84.944210       -84.947728       -3.5e-3
        3d    -37.623310       -37.623362       -5.2e-5
Z = 92  2p  -1130.3363       -1136.9081         -6.6
        3d   -481.1429        -481.2520         -0.11
        4f   -267.4776        -267.4850         -7.5e-3
```

That dividing the Dirac equation into a part without spin and a
part with it can be done in more than one way, with results that
differ in this order, is in the literature (Visscher and van
Lenthe 1999; cited from memory, to be checked with the rest of
TODO R46). Which of the two the chain is to use is TODO R49.

*Check 5, the NIST tables* (Kotochigova, Levine, Shirley, Stiles
and Clark; NIST Standard Reference Database 141; the pages
`www.nist.gov/pml/atomic-reference-data-electronic-structure-`
`calculations/atomic-reference-data-electronic-7-12`, `-7-25` and
`-7-90` for silicon, iron and uranium, read 2026-12-24). Run with
`vosko-wilk-nusair`, and with the relativistic correction to
exchange for the two relativistic equations, which is what the
tables' own description states. `atomRSCF` less the table, B = 100:

```
                      total energy   largest orbital difference
silicon  schroedinger    4e-7            8e-7
         dirac           5e-7            8e-7
iron     schroedinger    2e-7            7e-7
         dirac           1.1e-6          6e-7
uranium  schroedinger   -1e-7            1.9e-6
         dirac           8.1e-4          1.2e-4
```

The tables are given to 10^-6. The uranium `dirac` difference is
the speed of light: the tables use 137.0359895 and say themselves
that the newer value moves uranium's total energy by 4.6e-4 and
its 1s energy by 1.1e-4. With the tables' value (and B = 200) the
differences are 1.3e-4 and 5.5e-6. The constants of Vosko, Wilk
and Nusair, written from memory (28.8), are confirmed by this
agreement to the precision of the tables.

OPEN. With `scalar` the agreement is poor: the 1s energy differs
by 4.8e-3 in silicon, 5.3e-2 in iron and 6.3 in uranium, and the
total energy by 3e-6, 1.3e-4 and 0.32. The cause is one choice. The
tables build the scalar density from the large part of each orbital
alone ("without an explicit contribution from the minor
component"); 28.2 builds it from the large and small parts
together. A copy of the program with that one line changed
(`step6/majoronly/`, not in the repository) gives the tables:
silicon and iron to 1e-6 in every energy, uranium to the same
1e-4 as `dirac`. So the equation is the tables' equation and the
density is not the tables' density. Which density the chain is to
use is TODO R50; it bears on which of the two matches the engine,
whose density has no small part.

*Check 7, independence of the grid.* Movement of the orbital
energies from the default grid (R_max 80, A 5, B 50):

```
                        B = 100    B = 200    R_max = 120
silicon, all three      6e-8       8e-8       1e-14
uranium schroedinger    6.7e-6     6.9e-6     5e-13
uranium scalar, dirac   4.6e-5     3.9e-5     5e-13
```

R_max of 80 is ample. Silicon meets the 10^-6. Uranium does not:
with the Schroedinger equation B = 50 costs 7e-6 (all of it in 1s)
and B = 100 is converged; with the relativistic equations the
orbital energies move by 4e-5 and the total energy by 1.4e-3
between B = 50 and 100, and by a further 8e-6 and 2e-4 between 100
and 200, which is slower than the method of integration should
give. OPEN: the cause is not established (TODO R51). The size is
small beside the differences above, and no basis has been made
with it.

### 28.15 What `atomSCF` Does, and What Becomes of Each Part

Each line names a part of `atomSCF`, then what becomes of it and
where the reason is.

*Input and the atom*

- Labelled input read with the shared reader. KEPT: one style of
  input along the chain.
- Core orbitals taken from a list in the source, all full. CHANGED:
  every orbital is input (28.3).
- Valence orbitals with spin-down and spin-up electrons. CHANGED:
  one number for each orbital (the ruling on spin).
- Fractional and zero occupations; ions. KEPT (28.3).
- The grid and its three numbers. KEPT, renamed and documented
  (28.4).
- Rydberg units, and potentials stored multiplied by r. CHANGED:
  Hartree and plain potentials (ruled 2026-12-23).

*Solving the orbitals*

- The matrix solver used in the first iterations. DROPPED in favour
  of node counting (28.5).
- Integration outward and inward, joined at the turning point.
  KEPT (28.6).
- The energy set to -0.0001 when it is not negative. CHANGED: the
  orbital is reported as not bound, or the program stops (28.6).
- The relativistic flag, with j held in the spin labels and no
  integration routine. DROPPED (ARCHITECTURE 17.6); the three
  equations of 28.2 take its place.

*Density, potential and self-consistency*

- Starting density of exponential form. KEPT; its decay constant
  becomes input (28.9).
- A spline fitted to the density for the running integrals.
  CHANGED: a direct integration rule (28.4).
- The density rescaled to the number of electrons at each
  iteration. CHANGED: reported and not corrected (ruled
  2026-12-23).
- Linear mixing of the potential, the factor cut by 0.8 with a
  floor of 0.25. KEPT; the three numbers become input (28.9).
- A measure of convergence whose divisor can vanish. CHANGED: the
  plain difference (28.9).
- The charged shell. KEPT (ruled 2026-12-23).

*Exchange and correlation*

- Functionals numbered 0 to 6. CHANGED: the engine's three, by
  name (28.8; R36).
- Exchange alone (code 0) with its strength a parameter. DROPPED:
  the engine has no such functional.
- Spin-polarized functionals and the mixing by spin difference.
  DROPPED for now (the ruling on spin).
- The relativistic correction to exchange. KEPT, as a stated input
  (ruled 2026-12-23).

*Output*

- The short-range nuclear term taken out before the fit. KEPT
  (28.13).
- A share of the shell's potential taken out with it. CHANGED: the
  shell stays whole (28.13).
- Fit settings written in the source. CHANGED: input (28.12).
- The potential and density files. KEPT in the same layout, since
  `gaussFit` is unchanged.
- Orbital nodes, extrema and the 90% and 99% radii, in the log.
  KEPT, extended and moved to the record (28.11).
- Orbital kinetic and potential energies. KEPT for `schroedinger`
  only (28.10).
- The virial test. DROPPED: the functionals no longer return
  correlation separately (28.10).
- The total energy and its terms. KEPT (28.10).
- Progress marks on the terminal. KEPT: harmless, and `makeBDB.py`
  captures them.

Three things in `atomSCF` whose purpose its comments could not
state, now explained: the grid parameters (28.4); the second grid
array, which is dr/di (28.4); the factors 2 and 4 and the division
by 3, which are Simpson's rule (28.4).

### 28.16 Seam Inventory

Every quantity the program takes from, or hands to, existing code.

Consumed:

- **The input file.** Written by hand under `jobs/claude/` until the
  driver exists (TODO R24). Read through `readLabel` and `readData`
  of `O_ReadDataSubs`. Two files at the top of `src/` hold a module
  of that name; `atomRSCF` compiles `src/readDataSerial.f90`, the
  one `atomSCF`, `gaussFit` and `basisContract` compile.
- **The grid.** `setupRadialGrid(atomicNumber)` of `O_RadialGrid`
  takes Z as a real number and reads three module variables that
  the caller must set first: `radialMaxDist`, `aaWhatever` (A) and
  `bbWhatever` (B). It sets `numRadialPoints` and allocates and
  fills `radialPoints` (r_i), `radialPoints2` (dr/di) and
  `radialIntFactors`. `atomRSCF` uses the first two arrays and the
  count, and computes its own integration weights; it does not use
  `radialIntFactors`, whose pattern takes no care of the two ends.
  The module's comments are replaced by the description of 28.4
  (ruled, 28.18 item 4). No statement and no name in it changes,
  so `atomSCF` and `contract`, which also compile it, are
  unaffected; that they still build and that `atomSCF` still gives
  the shipped silicon potential is the check.
- **The functionals that have one coding.** From `O_XCFunctionals`
  (`src/xcFunctionals.f90`; ARCHITECTURE 18), which the engine also
  compiles and which the work of DESIGN 29 creates. Three routines
  are called, each a function of its arguments alone, with nothing
  to allocate or load:
  `ceperleyAlder` (total density and spin difference in; energy for
  each electron and the potential of each spin direction out),
  called with a spin difference of zero;
  `exchangeUnpol` (density in; exchange energy and potential out),
  used by the functionals coded in `atomRSCF`;
  `exchangeRelCorrection` (density and speed of light in; what the
  correction adds to the energy and to the potential out), called
  with the speed of light `atomRSCF` solves its equation with.
  All are in Hartree, and all return zeros below the density
  `smallThresh` of `constants.f90` (10^-8). `atomRSCF` calls them
  once for each grid point after the first, in each iteration,
  where it forms the potential of the electrons. The file must
  exist before `atomRSCF` can be built.
- **c.** From `fineStructure` in `constants.f90`, which holds the
  fine-structure constant in units of 0.001, times
  `LIGHT_SPEED_FACTOR`. `basisContract` computes the same number
  inside `O_ContractData` (`contractData.f90`).
- **The names of the equations and of the nucleus model.** Declared
  today as constants inside `O_ContractData`.
- **kappa, j and the number of states.** From `O_AtomicLabels`
  (`src/atomicBasis/atomicLabels.f90`), written for both programs.

**One change to existing code follows from the last three.** The
names of the equations, the name of the nucleus model and the
computation of c move out of `O_ContractData` into a small module
of `src/atomicBasis/` that both programs compile, so that agreement
on them is a property of the build (ARCHITECTURE 17.2).
`basisContract` then takes them from there and behaves exactly as
before; its existing tests are the check. PSEUDOCODE 51 is edited to say
so before the source is touched.

Produced:

- **`numericalPot.dat`.** Read by `gaussFit` (`gaussFit.f90`):
  seven labels through `readData` in a fixed order
  (`COEFFS0_ALPHAS1`, `NUM_GAUSSIAN_TERMS`, `MIN_GAUSSIAN_ALPHA`,
  `MAX_GAUSSIAN_ALPHA`, `NUM_NUMERICAL_POINTS`, `RMS_RADIAL_WEIGHT`,
  `RADIAL_COEFF`), then that many lines from which it takes the
  first two numbers and ignores the third. With `COEFFS0_ALPHAS1`
  equal to 1 it lays its starting exponents out evenly in ratio
  between the smallest and the largest, then varies each exponent
  in turn by a pattern search, solving for the coefficients at
  every trial. Nothing keeps an exponent inside the starting range
  or positive (TODO R37).
- **`numericalRho.dat`.** Read by `makeBDB.py` and `makePotDB.py`
  for the potential database, which is not part of this work
  (ARCHITECTURE 17.10 item 8). The layout is kept so that nothing
  is closed off.
- **`atomRSCF.toml`.** No reader exists. Its first readers are the
  tests; later `basisContract` and the driver, which are to hold
  the basis to the statement of the physics (ARCHITECTURE 17.6;
  TODO R34 and R36). That enforcement is not designed here.

Points at these seams where an error would be silent:

1. **alpha_nuc must be the same number in three places:** here, in
   the fit (through the potential file) and in `basisContract.dat`
   (DESIGN 25.10 point 1). The record of each program holds the
   value it used.
2. **The unit of the potential file is Hartree.** `atomSCF` halves
   its Rydberg potential on the way out; `atomRSCF` has nothing to
   halve. A factor of two here passes every check except 1 and 4.
3. **The first grid point, r = 0, is left out of the potential
   file,** and the count in the header is N - 1, as in `atomSCF`.

### 28.17 What This Section Does Not Settle

1. How `basisContract`, the driver and `makeinput.py` read the
   record and refuse a mismatch (ARCHITECTURE 17.6; R34, R36).
2. The nucleus of finite size (R27).
3. Two spin directions (ARCHITECTURE 17.6).
4. `pbe`, `libxc` and functionals of Imago's own (R39).
5. Whether the present grid numbers serve every element in the
   Dirac equation. Checks 2 and 7 decide.
6. Whether a basis should be solved in a potential that contains a
   charged shell, or only its density be shaped by one (R33).
7. The module layout and the build, which belong to PSEUDOCODE and
   to ARCHITECTURE 1, 2 and 4.

### 28.18 For the Programmer's Ruling

1. **Node counting in place of the matrix solver** (28.5). It
   departs from what was said in conversation on 2026-12-23, when
   the matrix solver was to be kept as the first stage. The cost is
   that an orbital that is not bound gets no energy at all.
2. **The functional of Vosko, Wilk and Nusair, for check 5 only**
   (28.14). The engine does not offer it, so it would be marked in
   the program and the record as a reference functional that no
   basis is to be made with. Without it there is no published table
   to compare the relativistic total energies against; checks 1 to
   4 would still stand.
3. **The engine's Ceperley-Alder correlation** (28.8; R42): to be
   confirmed or refuted against Perdew and Zunger's paper. DESIGN
   29.2 gives an argument that does not need the paper; the
   comparison itself is check 5 of DESIGN 29.9.
4. **The comments of the shared grid module** (`radialGrid.f90`).
   They say the meaning of the parameters is unknown. 28.4 could
   replace them, changing comments only and no statement. The module
   is shared with `atomSCF`, which is otherwise left alone.
5. **Every label required, no defaults in the program** (28.12).

RULED 2026-12-23, after the programmer read this section:

1. Node counting is used.
2. The functional of Vosko, Wilk and Nusair is added as a reference
   functional. The programmer intends to add it to the engine soon,
   at which point it stops being reference only.
3. The engine's Ceperley-Alder routines are being corrected
   (DESIGN 29).
4. The comments of `radialGrid.f90` are replaced by the description
   of 28.4.
5. Every label is required.

### 28.19 Sources, and What Here Is Not New

**The method is published and standard.** Solving an atom
self-consistently on a radial grid in a local-density potential,
for the Schroedinger, the scalar-relativistic and the Dirac
equation, is done by many programs. A publication that uses
`atomRSCF` cites the method; it does not claim it. Full entries are
in `references.md`.

- **The Dirac equation with a potential that depends on the
  density, and the correction to exchange** (28.2, 28.8):
  Rajagopal and Callaway 1973; MacDonald and Vosko 1979.
- **The scalar-relativistic radial equation** (28.2): Koelling and
  Harmon 1977. That it is the grid form of the `scalar` equation of
  DESIGN 25.4 (Dyall 1994) was worked out for this section.
- **Node counting, integration from both ends and the correction
  of the energy** (28.5, 28.6): textbook methods, going back to
  Hartree; described for all three equations by Certik, Pask and
  Vackar 2013.
- **The functionals** (28.8): Wigner 1934; Ceperley and Alder 1980
  with Perdew and Zunger 1981; Hedin and Lundqvist 1971; Vosko,
  Wilk and Nusair 1980.
- **The numerical rules** (28.4, 28.6): Simpson's rule, the Adams
  formulas and the Runge-Kutta method used to reach the first grid
  points are in every text on numerical analysis; Hairer, Norsett
  and Wanner 1993 is the one named in `references.md`.
- **The two regions next to the nucleus** (28.6, as amended): the
  radius Z / (2 c^2) follows from the equations of 28.2 and was
  worked out for this section; no source was used for it.
- **The reference energies of check 5:** Kotochigova, Levine,
  Shirley, Stiles and Clark 1997.
- **The grid, the mixing rule and the form of the potential file**
  come from `atomSCF`, which descends from the atomic program of
  the OLCAO package.

**How this section was written.** The equations of 28.2 and 28.6
were worked through by Claude on 2026-12-23 from the Dirac equation
and from DESIGN 25, not copied from a source. The entries for
Koelling and Harmon, for Certik and others, for Perdew and Zunger
and for Kotochigova and others were checked against bibliographic
records the same day; those for Wigner, for Ceperley and Alder and
for Hedin and Lundqvist were not, and the formulas of 28.8 were not
compared with the text of any paper. They are the forms in
`atomSCF` and in the engine, corrected where the two disagree by
reasoning that 28.8 sets out, and they are to be compared with the
papers before a basis is released. No source code of any other
program was consulted. As DESIGN 25.13 says of itself, none of this
guarantees that a routine, once written, resembles no routine
elsewhere; the safeguard for the code is that it is written from
this project's own pseudocode.

### 28.20 The `scalar` Equation and Its Density, as Ruled 2026-12-24

*Drafted 2026-12-24 for the programmer's review. It replaces, for
`scalar` only, the equation and the probability of 28.2 and the
parts of 28.5 and 28.6 that solve them. No pseudocode and no code
follow from it until he has read it. `schroedinger` and `dirac` are
untouched.*

**The two rulings** (TODO R49 and R50; the findings are in 28.14):

1. *"Use the matrix average and then solve."* `scalar` in
   `atomRSCF` is the equation `basisContract` solves: the Dirac
   problem of DESIGN 25.4 with the matrix W replaced by its average
   over the two j of each l. It is no longer the equation of
   Koelling and Harmon.
2. *"Use the large part alone."* The density of a `scalar` orbital
   is P(r)^2, with the integral of P^2 equal to one. This is what
   `basisContract` writes for `scalar` (DESIGN 25.8: "the function
   written is the large component, scaled up to that norm") and
   what the engine's density is made of.

**The equation on the grid.** DESIGN 25.4 states the problem with
matrices over Gaussians. The same problem for functions of r has
two unknown functions for each orbital: P, the large part, as in
28.2; and a second function, written F here, from which the small
part is made (in 25.3 the small part of each basis function is made
from the function itself by one fixed rule; F is the function that
rule is applied to). With L = l (l + 1) and V the whole potential,

    F''  =  L F / r^2  -  2 (E - V) P

    P''  =  L P / r^2  -  2 (E - V) P  -  (E - V)^2 P / c^2
                -  V' (F' - F / r) / (2 c^2)

As c grows the last two terms of the second line vanish and it
becomes the Schroedinger equation for P; the first line then only
defines F. The term in (E - V)^2 is the change of mass with speed.
The term in V' is the Darwin term together with what remains of
the coupling to the small part once its dependence on j is
averaged away.

These were worked out for this section from the matrices of 25.4,
by writing V, T and the averaged W as operators on P and F. They
were then tested before being written here: a short program that
solves them for one electron and a bare point nucleus
(`jobs/claude/atom_rscf/scalar_avg/proto.py`, not in the
repository) gives the energies of `basisContract`:

```
              these equations     basisContract (40 Gaussians)
Z = 26  2p     -84.9477280          -84.9477279
        3d     -37.6233624          -37.6233619
        4f     -21.1437008          -21.1436984
Z = 92  2p   -1136.90823          -1136.90811
        3d    -481.252010           -481.252004
```

The basis is above the grid by 10^-7 of the energy or less, as it
is for the other two equations. The Koelling-Harmon energies of
the same orbitals are in 28.14; they differ in the third to fifth
figure.

**For l = 0 nothing changes.** There is one j, the average is over
one matrix, and the problem is the Dirac equation with kappa = -1
exactly (25.4). `scalar` s orbitals are solved as `dirac` s orbitals
are, by the pair of 28.2, and only their density differs: P^2
alone, scaled to one.

**For l > 0 the problem is larger than the one of 28.5.** The pair
of 28.2 is two first-order equations: one solution is regular at
the nucleus, one is bounded far out, and the energy is found where
the two join. The two equations above are second order each, four
first-order equations together, and that changes the search:

- *At the nucleus* two independent solutions are regular. Near a
  point nucleus P rises as r^s and F as r^(s+1), and s is a root of

      [ s (s - 1) - L + g ] [ s (s + 1) - L ]  =  g s,
          g = (Z / c)^2

  which has four roots, near l + 1, l, -l and -(l + 1). The first
  two are kept. Neither is a whole number, as in 28.6.
- *Far out* two independent solutions are admissible: one in which
  P falls as exp(-k r) with k^2 = -2 E - E^2 / c^2, and one in
  which P is negligible and F falls as r^(-l). The second does not
  look bound, but what must be finite is the small part made from
  F, and it is.
- *The energy* is the one at which some mixture of the two inner
  solutions joins some mixture of the two outer ones in all four of
  P, P', F and F' at the joining radius: the determinant of the four
  solutions' values there is zero.

**How the energy is to be found** (a proposal; the pseudocode will
fix the details):

1. Solve the orbital with the Koelling-Harmon pair of 28.2 by the
   method of 28.5, which counts nodes and cannot converge on the
   wrong orbital. Its energy is within the fourth order of Z/c of
   the one wanted: 4e-5 of the energy for iron 2p, 6e-3 for
   uranium 2p.
2. From that energy, find the nearest zero of the determinant
   above, stepping outward from it until the determinant changes
   sign and then closing the interval.
3. Form P from the mixture the zero defines, confirm that it has
   the n - l - 1 nodes of the orbital, and stop the run if it has
   not. Normalize P^2 to one.

The equation of Koelling and Harmon therefore stays in the program
as the first stage of the search, and its node count stays the
guard against the wrong orbital. No theorem known to the author
ties the number of nodes of P to the order of the energies for the
fourth-order problem, which is why the count is used to confirm
and not to search.

**What is reported.** The record keeps `small_weight` for a
`scalar` orbital as a measure, computed from F as 25.3 computes it
from the basis functions, so that it can be compared with the one
`basisContract` records. It no longer enters the density or the
norm. The measures of 28.9 (peak radius, mean radius, r50 and the
rest) are taken with P^2.

**Checks,** replacing those of 28.14 that concern `scalar`:

- One electron and a bare nucleus, l = 1, 2, 3, Z = 26 and 92,
  against `basisContract` with the 40 Gaussians of DESIGN 25.9
  check E: to 10^-6 of the energy.
- l = 0 against `dirac`, as now.
- The limit of slow electrons, as now.
- The chain (check 4): the silicon 2p tolerance of test 13 returns
  from 10^-4 to what the fit costs, about 10^-6, and iron 2p falls
  from 2e-3 to the same.
- The scalar energy of each p and d orbital lies between those of
  its two Dirac partners, as now.

**What is lost, and a question.** The NIST tables are computed with
the equation of Koelling and Harmon. After this change no outside
table checks `scalar` for l > 0; it is checked against
`basisContract` (two codings of one equation by different methods)
and, for l = 0, against `dirac`. Since the Koelling-Harmon solver
stays in the program as the first stage, it could also stay
reachable as an input value that no basis is to be made with, in
the way `vosko-wilk-nusair` is reachable, so that the comparison
with the NIST scalar tables of 28.14 remains a test that can be
run. *For the programmer's ruling:* keep it reachable so, or not.

**Ruled 2026-12-24: "Keep Koelling-Harmon reachable as a
reference."** `EQUATION` gains a value for it, `koelling_harmon`
(the name is proposed here and fixed by the pseudocode). A run with
it is a reference run in the sense of 28.8: it writes its log and
its record, the record says that it is a reference, and it writes
no potential file, so that no basis can be made with an equation
`basisContract` does not solve. Its density is P^2 alone, which is
the density of the NIST scalar tables, so that those tables are a
check of it to their full precision; the probability of 28.2 with
the small part is no longer used by any equation. An automated
test compares it with the NIST scalar tables for silicon and iron,
the numbers copied from the pages named in 28.14.

**What this does not settle.** Whether the engine's own scalar
layer, which carries the same terms to first order only, is well
matched to basis functions made this way is item 4 of DESIGN 25.11
and is unchanged. The slow convergence of the relativistic uranium
atom with the grid (TODO R51) is separate, and the fourth-order
problem will have to be looked at for it too.

**Sources.** The separation of the Dirac equation into a part
without spin and a part with it, in the form DESIGN 25.4 uses:
Dyall 1994 (`references.md`). That the separation can be made in
more than one way and that the results differ in this order:
Visscher and van Lenthe 1999, cited from memory and not yet in
`references.md` (TODO R46). The radial equations above, their
behaviour at the nucleus and far out, and the method of search
were worked out for this section; no source and no other program's
code was used for them.
