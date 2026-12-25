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
   exchange have one coding, tested by DESIGN 29.9. (Ends with
   DESIGN 30, 2026-12-25: all three then have one coding, and the
   last comparison with the engine's own is DESIGN 30.9 check 2.)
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

**Results after 28.20 was coded, 2026-12-24** (PSEUDOCODE 54.20;
runs in `jobs/claude/atom_rscf/step2/`). `scalar` is now the
averaged equation in both programs and its density is made from
the large parts alone; the reference equation is `koelling_harmon`.

*Check 4 again, the chain with `scalar`.* The energy in the basis
less the energy on the grid, Hartree:

```
            before 28.20     now
silicon 2p    2.9e-5         2.7e-7
iron    2p    2.0e-3         2.1e-6
iron    3p                   1.7e-6
iron    3d                   2.1e-5   (a valence orbital)
```

What is left is the cost of the fit and of the list of Gaussians,
as it is for the other two equations. The s orbitals and the
outermost orbitals are as they were (silicon 1s 2.5e-4, 3p 4.6e-3;
iron 1s 3.4e-3, 4s 7.9e-3). On a bare nucleus the two programs
agree to 1.1e-7 of the energy or better for 2p, 3d and 4f at
Z = 26 and 2p and 3d at Z = 92, where they differed by 6.6 Hartree
in the uranium 2p.

Uranium could not be taken through the chain: `gaussFit` returned
a negative exponent for its new potential (TODO R37). The uranium
`scalar` orbitals were compared instead with the separate program
of 28.20 in the same potential, and agree to 1e-9 of the energy.

*Check 5 again.* `koelling_harmon` with the large-part density
gives the tables' scalar numbers, silicon and iron, to 9e-7 in the
total energy and 8e-7 in the orbital energies. This is now an
automated test, with the other two equations of the tables.

*The mean radius is not yet one quantity along the chain.* For a
`scalar` orbital `atomRSCF` takes it from the large part alone and
`basisContract` from both parts; they differ by up to 1.9e-4 of
the radius in silicon and 8e-4 in iron (2s). OPEN, TODO R50.
RULED 2026-12-25: `basisContract` records both (DESIGN 25.8), and
the radius of the large part alone is the one compared with
`atomRSCF`. With it the silicon core agrees to better than 1e-4 of
the radius, which the automated test of the chain requires.

