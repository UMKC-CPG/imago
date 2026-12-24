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
