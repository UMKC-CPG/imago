## 41. `pbe` in the Form of `libxc`, and the Engine's Fit by Parts

*Drafted 2026-12-29 for the programmer's review. Nothing here is
coded and there is no PSEUDOCODE for it. Parent: ARCHITECTURE
18.10, of which this is step 2 of the order of work. It replaces
the formulas of the potential in DESIGN 39.2, the three numbers of
39.3 and the second derivatives of the density; the energy
formulas of 39.2 stand. Part of TODO R43.*

*Read 41.2 first. ARCHITECTURE 18.10 said that integration by
parts on the engine's meshes was "to be shown, not assumed", and
that this DESIGN was to test it before building on it. It was
tested, and it is NOT exact there. The size of the error is
measured below. The programmer ruled on 2026-12-29 to go by
parts all the same, on a condition (41.11).*

### 41.1 What Changes

A functional of the gradient stops returning a finished
potential. It returns the energy for each electron and the first
derivatives of the energy in a unit volume, and the engine forms,
for each Gaussian of the potential, the sum that its fit needs
without ever forming the potential at a point.

With rho the density, sigma the gradient of the density dotted
with itself, and f = rho e the exchange-correlation energy in a
unit volume, the potential is

```
v = f_rho - 2 div( f_sigma grad rho )
```

where f_rho and f_sigma are the derivatives of f with respect to
rho and to sigma. Multiplied by a Gaussian G_i and integrated
over all space, the divergence can be moved onto the Gaussian:

```
integral of v G_i
     = integral of [ f_rho G_i + 2 f_sigma (grad rho . grad G_i) ]
```

The left side needs second derivatives of the density (inside the
divergence). The right side needs first derivatives only. This
section is for equal spin populations (ruling 5 of 18.10); the
argument lists are those of 18.10, which are fixed for spin.

### 41.2 The Test That Had to Come First

**What the engine's sums are.** Reading `makeECMeshAndOverlap`
(`exchCorr.f90`) for this test showed something that 18.10 did
not know. The engine does not integrate the potential against
each Gaussian. It FITS the potential: the matrix it solves with,
`exchCorrOverlap`, is not the overlap of the Gaussians over
space but the sum over the same sample points, with the same
weights, of one Gaussian times another. What `makeExchCorrPot`
solves is therefore the least-squares fit, at the sample points
and with those weights, of the potential's values there. The
points of different sites lie over one another in space, and the
weights are fitting weights (the module's own comment calls them
"weighting factor coefficients"), not the weights of a rule of
integration. On the helium mesh the weighted sum of the density
is 7.94 electrons where there are 2, and the ratio of the sum to
the true integral of the potential against a Gaussian runs from
3.91 for the widest Gaussian to 3.99 for the narrowest.

For a fit that does not matter. A fit needs the potential's
values and any sensible weights. Integration by parts is
different: the two sides of the equation in 41.1 are equal as
INTEGRALS, and on points and weights that are not a rule of
integration the two sums differ.

**What was measured.** For four runs that exist, the script
`jobs/claude/pbe_form/by_parts_check.py` read the weights and the
stored rows from the run's setup file and the fitted charge from
its potential file, and formed both sums at the same density: the
one the engine makes today (the finished potential from the
engine's own test program, times each Gaussian) and the one by
parts (f_rho and f_sigma from a second coding of the energy,
differentiated by the complex-step method, which is exact to
rounding). Each was then put through the fit, and the two fitted
potentials were compared as functions at the sample points. All
figures are in Hartree; "rms" is the weighted root mean square
over the points.

| run | sites | fits differ, rms | largest | today's fit misses, rms |
| --- | --- | --- | --- | --- |
| helium, 8 A box | 1 | 0.00005 | 0.0004 | 0.048 |
| `04_silicon_200` | 2 | 0.0002 | 0.035 | 0.094 |
| `15c_quartz_400` | 9 | 0.0008 | 0.071 | 0.135 |
| `15b_knbo3_400` | 5 | 0.0025 | 0.26 | 0.188 |

The last column is how far today's fitted potential is from the
potential it fits, by the same measure, and is there for scale.
A potential of the density alone, fitted on the same points,
misses by nearly as much (0.036, 0.087, 0.128, 0.181).

**How to read it.**

- By parts does not reproduce today's fit. The two fitted
  potentials differ by about one part in 80 to one part in 900
  of the amount by which the fit already misses the potential.
- The difference grows with the number of sites and with heavier
  atoms. One atom alone gives almost none.
- Averaged over the electrons (the sum of the difference times
  the density, divided by the sum of the density), the potential
  an electron feels moves by 0.00001 Hartree in helium, 0.00006
  in silicon, 0.0002 in KNbO3 and 0.0003 in quartz.
- **What this does to a total energy is not known.** It needs
  the engine run both ways, which is code and so waits for the
  PSEUDOCODE. Check 4 of 41.10 is that comparison, and it is
  placed first in the order of work so that the answer comes
  before the old path is removed.

**Something else the test showed.** At the sample points nearest
a nucleus, today's finished potential of `pbe` is -31 Hartree in
silicon and -85 in KNbO3, where the same functional without its
gradient terms gives -3 and -4.5; and the fit misses it there by
24 and 15 Hartree. That is the Laplacian of the fitted density
at the nucleus, entering through the term in second derivatives.
Those points have almost no weight, so the fit is hardly moved
by them, but it is the second derivatives that put them there,
and by parts never forms them.

### 41.3 The Formulas

In the letters of DESIGN 39.2 and of the present routines, with
s^2 = sigma / (2 k_F rho)^2 and t^2 = sigma / (2 k_s rho)^2.

**Exchange:**

```
e_x     = e_xUnif F                              (39.2, unchanged)
f_rho   = (4/3) e_xUnif ( F - s^2 F1 )
f_sigma = e_xUnif F1 / (8 k_F^2 rho)
F1      = 2 mu / (1 + mu s^2 / kappa)^2
```

**Correlation:**

```
e_c     = e_cUnif + H                            (39.2, unchanged)
f_rho   = e_cUnif - (r_s/3) de_cUnif/dr_s
        + H - (r_s/3) dH/dr_s  -  (7/6) t^2 H1
f_sigma = H1 / (8 k_s^2 rho)
```

with H1 = (1/t) dH/dt and dH/dr_s taken at fixed t, both exactly
as `pbeCorrelation` forms them now (`gradEnergySlope` and
`densityChange`).

**What is no longer needed:** F2 and H2 (the second derivatives
of the enhancement and of H), the change of H1 with A
(`gradEnergyByAT`, `densityChangeAtT`), and every term in the
Laplacian and in the third number. The correlation routine loses
its two longest expressions.

**Tested before it was written here** (2026-12-29,
`jobs/claude/pbe_form/formula_check.py`): at 20,000 points, with
the density from 1e-6 to 1e3 and s from 0 to about 30, the four
lines above agree with complex-step derivatives of a second
coding of the energy to 1.2 parts in 10^14 for f_rho and 1.4 in
10^14 for f_sigma.

**A property worth knowing.** At a gradient of zero the f_sigma
of exchange and of correlation are equal and opposite, because
mu = beta pi^2 / 3 was chosen by the authors of the functional so
that the two cancel there (Perdew, Burke and Ernzerhof, Phys.
Rev. Lett. 77, 3865 (1996), the text after their equation 12).
So the sum is zero at s = 0, and a test of f_sigma must not be a
relative one. The check above first failed for exactly this
reason.

**Density below the threshold** (`smallThresh`): the energy and
both derivatives are zero, as now.

### 41.4 The Routines of the Module

Argument lists as ARCHITECTURE 18.10 fixes them. The names are
for ruling (41.11 item 3).

```
pbe (totalRho, spinDiffRho,
     gradSqTotal, gradTotalDotSpin, gradSqSpin,
     exchCorrEnergy, potUp, potDown,
     energyByGradSqTotal, energyByGradTotalDotSpin,
     energyByGradSqSpin)
```

- `gradSqTotal` is sigma. The next two inputs are the gradient of
  the density dotted with that of the spin difference, and the
  latter dotted with itself.
- `potUp` and `potDown` are f_rho for each spin direction: the
  part of the potential that needs no gradient of anything
  returned.
- The last three are the derivatives of f with respect to the
  three inputs of the gradient; the first is f_sigma.
- For equal spin populations, which is all that is coded by this
  section: a spin difference that is not zero stops the program
  with a message, as now; `potUp` equals `potDown`; and the last
  two outputs are returned as zero. They multiply the gradient of
  the spin difference, which is zero, so nothing reads them. The
  comment says that the third is not in truth zero and is simply
  not formed until R59.

`pbeExchange` and `pbeCorrelation` stay public (PSEUDOCODE 65.8)
and return, each, an energy, an f_rho and an f_sigma.

### 41.5 The Engine

**The setup stage** (`exchCorr.f90`) stores four values for each
Gaussian at each point where it stores ten: the Gaussian, and the
Gaussian times d_x, d_y, d_z (39.3). The six rows of second
derivatives are not made.

**`formMeshDensities`** forms, for a functional of the gradient,
the three components of the gradient of the total density and of
the core density, as it does now, and no second derivative. It
keeps the three components of the total (the fit needs the
vector) and the sigma of each. The eighteen scalars `SX` to
`SZZC` go; what replaces them is named in PSEUDOCODE 66.4.

**`evaluateFunctionalOnMesh`**, in the branch of `pbe`, for each
point j and each Gaussian i with exponent a_i:

```
potential(i) += weight(j) * [ potUp(j) * row1(i,j)
      + 2 f_sigma(j) * (-2 a_i) * ( G_x(j) row2(i,j)
                                  + G_y(j) row3(i,j)
                                  + G_z(j) row4(i,j) ) ]
```

because the gradient of Gaussian i at the point is -2 a_i times
rows 2 to 4. The two energies are accumulated as now: an energy
has no divergence in it. The core density needs its sigma only.

This section leaves the loop over points as it is. Making the
one call take a whole mesh, with these sums as products of a
matrix and a vector, is the revision of DESIGN 40 that follows
(step 4 of 18.10).

### 41.6 The Size of the Change

- **Results with `pbe` change,** by the amount 41.2 measures and
  check 4 turns into energies. The three reference runs with
  `pbe` get new baselines if the change is accepted.
- **Results without `pbe` do not change:** the 19 other reference
  runs byte for byte.
- **The setup file of a run with `pbe`** is 40 per cent of its
  present size in this dataset, and the setup stage makes four
  sums where it made ten.

### 41.7 What Changes Outside the Engine

- `xcFunctionalTest`: the input line of the gradient functional
  becomes the density, the spin difference and the three inputs
  of the gradient, and it prints all the outputs.
- `src/tests/test_xc_functionals.py`: the test of the potential
  as a derivative of the energy keeps its density, its added
  Gaussians and its four reference values (39.2), and forms the
  right-hand side by parts on the radial grid, where the sum IS a
  rule of integration. A new and simpler test compares f_rho and
  f_sigma with differences of the energy at scattered points;
  that one will serve every later functional of the gradient.
- `hdf5SCFExco.f90`: the shape of the dataset.

### 41.8 What This Section Does Not Do

- Unequal spin populations (R59; step 5 of 18.10).
- The one call and whole meshes (DESIGN 40; step 4).
- `libxc` itself (R39; step 6).
- `atomRSCF`, which offers no functional of the gradient.
- **The fit.** That the engine fits on sample points and does not
  integrate, and that the fit misses the potential by the amounts
  of 41.2 whatever the functional, is recorded here because it
  was found here. Whether the sample points should become a rule
  of integration is a larger question than this section and is
  put in TODO, not answered.

### 41.9 Seam Inventory

Read from the source on 2026-12-29.

- **`exchRhoOp(potDim, maxNumRayPoints, numOpValues)`.** Made for
  each site by `makeECMeshAndOverlap` and written to the setup
  file; `numOpValues` is 1, or 10 when `GGA == 1`. Allocated
  again by `makeExchCorrPot` with its own `numOpValues` and read
  for each site inside the loop over sites, before the two
  internal routines are called. Both places and the dataset's
  shape in `hdf5SCFExco.f90` change together from 10 to 4. A
  setup file made before the change cannot be read after it; by
  the programmer's ruling (DESIGN 39.11 item 4) a run is always
  made again from the start.
- **`exchCorrOverlap`.** The sum over the sample points of all
  sites of weight times Gaussian times Gaussian (row 1 only);
  made in the setup stage, read once by `makeExchCorrPot` after
  the loop over sites. Not changed.
- **`radialWeight`.** The fitting weights of one site's points;
  read for each site. Not changed.
- **`potAlphas`.** The exponent of each coefficient, from
  `O_Potential`; already used by `formMeshDensities`. The new
  accumulation uses it as well.
- **`charges%total`, `%core`.** Arguments of `makeExchCorrPot`.
- **The gradient at a point.** Formed in `formMeshDensities`,
  read in `evaluateFunctionalOnMesh`; both are internal routines
  of `makeExchCorrPot` and may declare nothing but loop indices
  (DESIGN 32), so the arrays that carry it are declared in
  `makeExchCorrPot`, where `exchCorrRho` is. The second dimension
  of `exchCorrRho` and `exchCorrRhoCore` is read by nothing
  else.
- **A density that the fit makes negative** is set to zero in
  `formMeshDensities`; its gradient is still formed from the
  coefficients. The functional returns zeros below the threshold,
  so the gradient at such a point multiplies zero.

**Not yet read, to be read for the PSEUDOCODE:** the lines of
`makeECMeshAndOverlap` that fill rows 2 to 10, to say exactly
which are removed; and `hdf5SCFExco.f90`.

### 41.10 Checks

1. **f_rho and f_sigma are derivatives of the energy,** by
   differences at scattered points, for exchange, correlation and
   the sum, measured against a scale that does not vanish (41.3).
2. **The four reference values of DESIGN 39.2** are reproduced
   by parts on the radial grid.
3. **The earlier tests of the energy** pass unchanged: the
   uniform gas, the hydrogen exchange energy, the bound on the
   enhancement, the threshold, the refusal of a spin difference.
4. **The engine both ways, before the old path is removed.**
   Helium in the 8 A box and the three reference runs with `pbe`,
   run with the present engine and with the new one: total
   energy, and for helium the comparison with the published
   value. This is the answer 41.2 could not give. The programmer
   sees these numbers before new baselines are taken.
5. **The engine's sums against the script of 41.2,** at one
   density, for helium and silicon: the right-hand sides agree to
   rounding.
6. **The 19 reference runs without `pbe`,** byte for byte.
7. **Spoiled copies fail.** Two, because the module and the
   engine are tested by different checks: the module with the
   term -(7/6) t^2 H1 left out of the correlation's f_rho is to
   fail checks 1 and 2; the engine with the factor 2 left out of
   the term by parts is to fail check 5. (As first written this
   item had one spoiled copy failing checks 2 and 5, which no
   single change can do: check 2 never runs the engine. Corrected
   2026-12-29 while PSEUDOCODE 66 was written.)
8. **The time of the stage and of the setup** on KNbO3, before
   and after, and how the stage's time divides between the
   functional and the sums.
9. **The full test suite,** and the 80-character check.

### 41.11 For the Programmer's Ruling

RULED 2026-12-29, after a fuller account of item 1: "Yes, go with
by parts; record the ruling, the TODOs, and commit. (Note, I
would definitely like to explore (c) at a later point.)"

- Item 1: course (a), on the terms it was put: the new path is
  first built beside the old one, helium and the three reference
  runs with `pbe` are run both ways, and the programmer sees the
  energies before the old path is removed or a baseline changes.
  If he does not accept them the fall-back is (b).
- Item 2: follows from item 1. He judges from the numbers.
- Item 3 (the names): not ruled on; they are put to him again
  with the PSEUDOCODE.
- Item 4: the entry is TODO R60, which also records course (c)
  as something to be explored later.

1. **By parts, knowing that it is not exact on the engine's
   sample points** (41.2). Three courses:
   - *(a) By parts, as 18.10 has it.* Proposed, on condition of
     check 4: the difference from today's fit is one to two
     orders of magnitude below what the fit already misses, the
     second derivatives go, and the wild values at the nuclei go
     with them. If check 4 shows a change in total energy that
     the programmer does not accept, fall back to (b).
   - *(b) The potential at each point, from second derivatives.*
     The functional returns second derivatives of the energy as
     well (`libxc` supplies them; a functional written here would
     have to), the engine keeps all ten rows and the three
     numbers of DESIGN 39.3, and results do not change at all.
     The contract with `libxc` holds, but a functional of
     Imago's own costs more to write and the spin form has many
     more terms.
   - *(c) Make the sample points a rule of integration first.*
     Then by parts would be exact. It is a change to every
     calculation with every functional and is not proposed here.
2. **What check 4 must show for (a) to stand.** Proposed: the
   programmer judges from the numbers; no limit is set in
   advance, since nothing yet says what size to expect.
3. **The names** of 41.4: `gradSqTotal`, `gradTotalDotSpin`,
   `gradSqSpin`, `energyByGradSqTotal`,
   `energyByGradTotalDotSpin`, `energyByGradSqSpin`.
4. **A TODO entry for the fit itself** (41.8): that the engine's
   exchange-correlation step is a fit on weighted sample points,
   how far it misses, and the question of a rule of integration.

### 41.12 Sources

- J. P. Perdew, K. Burke and M. Ernzerhof, "Generalized Gradient
  Approximation Made Simple", Phys. Rev. Lett. 77, 3865 (1996).
- J. P. Perdew and Y. Wang, "Accurate and simple analytic
  representation of the electron-gas correlation energy", Phys.
  Rev. B 45, 13244 (1992).
- That the potential of a functional of the gradient is used by
  moving the derivative onto the basis function, in programs
  that work in Gaussians: J. A. Pople, P. M. W. Gill and B. G.
  Johnson, "Kohn-Sham density-functional theory within a finite
  basis set", Chem. Phys. Lett. 199, 557 (1992). Cited from
  memory; to be confirmed against the paper.

### 41.13 Check 4, and the Spacing of the Sample Points

RULED 2026-12-29, on the numbers below: "Accept by parts with a
0.9 default for gradient functionals (and 0.8 for non-gradient
functionals)."

**What was run.** Check 4 as 41.10 has it
(`jobs/claude/pbe_form/runs_check4/`), and then, because quartz
stood out, every system both ways with the convergence limit at
1e-7 and four radial spacings of the sample points
(`jobs/claude/pbe_form/quartz/`, `jobs/claude/pbe_form/mesh/`).
"Old" is the engine installed on 2026-12-29 (the potential at
each point, from second derivatives); "new" is by parts. The
radial spacing is the third number of
`RADIAL_SAMPLE-IN_OUT_SPACING` in `imago.dat`: each radius along
a ray is the one before it times this number, so a number nearer
1 gives more points.

New minus old, total energy of the cell, in millihartree:

| Spacing | Helium | Silicon | KNbO3 | Quartz |
|---------|--------|---------|-------|--------|
| 0.8 | +0.0006 | +0.032 | -0.073 | +2.82 |
| 0.9 | +0.0005 | +0.004 | +0.003 | -0.23 |
| 0.95 | +0.0005 | +0.010 | +0.003 | -0.04 |
| 0.975 | +0.0005 | +0.012 | +0.003 | -0.16 |

How far the total energy moves from spacing 0.8 to 0.975, in
millihartree:

| System | Old | New |
|--------|-----|-----|
| Helium | -0.029 | -0.029 |
| Silicon | -0.33 | -0.35 |
| KNbO3 | -0.59 | -0.52 |
| Quartz | -0.65 | -3.62 |

**What they show.**

- The two ways approach the same energies as the spacing is
  refined. The formulas and the code of by parts are not in
  doubt.
- At the spacing every run has used until now (0.8), by parts is
  as good as the old way for helium, silicon and KNbO3 and is
  clearly worse for quartz. At 0.9 the two agree within 0.23
  millihartree for the cell in all four.
- Doubling the number of rays moves quartz by 0.05 to 0.1
  millihartree in either way: the radial spacing is what
  matters, not the angular sampling.
- BOTH ways move by 0.3 to 0.65 millihartree between 0.8 and
  0.975, and the highest occupied level of KNbO3 by about 0.07
  eV. The spacing 0.8 is not converged for this functional
  whichever way the potential is fitted. Whether the functionals
  of the density alone move as much has not been measured (TODO
  R61).

**Not explained.** Why quartz is so much more sensitive than the
other three. And why raising the outer radius number from 3.5 to
5.0 left the quartz energies the same to every printed digit
(TODO R61).

**What the ruling adds to this section.** The default radial
spacing becomes 0.9 for a functional of the gradient and stays
0.8 for a functional of the density alone. The cost is about
twice the points on each ray (ln 0.8 / ln 0.9 = 2.1), so about
twice the size of the setup file's exchange-correlation group
and about twice the time of the exchange-correlation step, for
runs with `pbe` only. Against that, 41.6 took the stored rows
from ten to four.

**Where the default lives.** Not in the engine: the engine reads
the three numbers from `imago.dat` and has no default of its
own. `makeinput.py` writes them, from its resource-control file
or from its option `-samp`. So the change is to `makeinput.py`
and its resource-control file alone, and the engine's files of
41.5 are as they were coded.

**How `makeinput.py` chooses.** The functional is named by its
code, and the table of codes (`xc_code.dat`, DESIGN 38) has a
column that says whether a code uses the gradient. `makeinput.py`
looks the code in use up in the table and takes the spacing from
one of two entries of the resource-control file: the existing
`xc_spacing_samp` (0.8), or a new `xc_spacing_samp_gradient`
(0.9). A spacing given with `-samp` is used as given, whatever
the functional. Nothing else of the mesh depends on the
functional.

**Seam inventory for this addition.**

| Quantity | Comes from | Read or set by | When |
|----------|------------|----------------|------|
| the code in use | `xc_code` of the resource-control file, or `-xccode` | `ScriptSettings` of `makeinput.py` | options are read |
| whether the code uses the gradient | column `GGA` of `$IMAGO_DATA/xc_code.dat` | `read_xc_table` of `makeinput.py`, which today returns the codes only and is opened only when `-xccode` is given | options are read; from now on in every run |
| the two default spacings | `makeinputrc.py` (`src/scripts/`; the user's copy is in `$IMAGO_RC`) | `assign_rc_defaults` | before the options |
| a spacing given by the user | `-samp` | where the options are applied | after the defaults |
| the spacing written | `settings.xc_spacing_samp` | the writer of `imago.dat` (unchanged) | the deck is written |
| the spacing used | `RADIAL_SAMPLE-IN_OUT_SPACING` of `imago.dat` | `readExchCorrMeshParameters` of `exchCorr.f90` (unchanged) | setup |

Three consequences of that inventory:

- `makeinput.py` will open the table in every run, not only when
  `-xccode` is given, and so needs `$IMAGO_DATA` in every run. It
  already needs it for the databases of basis functions and
  potentials unless both are named by option.
- A user's resource-control file written before this change has
  no `xc_spacing_samp_gradient`. For the ruling (item 1 below).
- A deck that exists keeps the spacing written in it. The decks
  of the reference runs carry 0.8; those with `pbe` are given 0.9
  when their baselines are made again.

**Checks added.**

10. `makeinput.py` writes 0.9 for codes 200 and 400 and 0.8 for
    every other code of the table; `-samp` is written as given
    for a code of either kind; a code whose row is missing from
    the table stops with a message.
11. The three reference runs with `pbe` and helium, with the new
    engine and spacing 0.9 in their decks, at the decks' own
    convergence limits: these become the baselines.
12. Check 8 (time and size) compares the present engine at 0.8
    with the new one at 0.9, since that is what a user will see.

**Results of checks 1 to 9** (2026-12-29; everything under
`jobs/claude/pbe_form/`; decks at spacing 0.8).

- Checks 1 to 3 (the module): the derivatives agree with
  differences of the energy to 1e-8; the four earlier reference
  values of the potential are reproduced by parts to 1e-7; 39
  tests pass. A copy of the module without -(7/6) t^2 H1 fails
  four of them.
- Check 4: the tables above.
- Check 5: the engine's sums by parts agree with a separate
  calculation (`engine_sum_check.py`: the setup file's four rows,
  the coefficients the engine printed, derivatives of a second
  coding of the energy) to 6e-11 of their size for helium and
  2e-10 for silicon. This is not the 1e-14 of rounding; the
  cause is taken to be cancellation among large terms near the
  nucleus and has not been proved. With the factor -4 made -2
  the difference is 0.92 (check 7), while the total energy of
  silicon moves by only 5.5e-6 Hartree: the energy alone would
  not have caught that error.
- Check 6: the 19 reference runs without `pbe` are the same byte
  for byte in their three data files, and the same in their main
  output apart from the lines that differ between any two runs
  (`runs_check7/`, `rerun_check7.log`).
- Check 8, on `15b_knbo3_400`, serial:

  | Engine, spacing | "Make SCF Potential", mean | Setup file |
  |-----------------|----------------------------|------------|
  | present, 0.8 | 0.61 s | 46.3 MB |
  | new, 0.8 | 0.26 s | 24.5 MB |
  | present, 0.9 | 1.32 s | 85.0 MB |
  | new, 0.9 | 0.51 s | 40.2 MB |

  So the new way at 0.9 costs less in time and in space than the
  present way at 0.8. The time of the setup stage that makes the
  mesh was not separated out.
- Check 9: the full suite, 2112 passed, 1 failed, 1 expected
  failure. The failure is
  `test_element_data.py::TestLJPairCoeffs::test_silicon_coeffs`,
  which expects 0.03 and 2.5 where `elements.dat` has held other
  numbers for silicon since commit `6b61c29`; it fails the same
  way with the installed data and is no part of this work. No
  line of the six changed source files passes 80 characters.

**Results of checks 10 and 11** (2026-12-29).

- Check 10: `test_xc_code_selection.py`, 66 tests pass; the full
  suite has the one failure of check 9 and no other. Decks made
  for silicon by the `makeinput.py` of the source
  (`jobs/claude/pbe_form/makeinput_check/`) carry 0.8 for code
  100 and for no code given, 0.9 for codes 200 and 400, and 0.7
  for code 200 with `-samp 0.1 3.5 0.7`.
- Check 11, the baselines (`jobs/claude/pbe_form/runs_baseline/`;
  new engine, 0.9 written into copies of the decks, the decks'
  own convergence limits; iteration counts as before):

  | Run | Total energy (Hartree) | Iterations |
  |-----|------------------------|------------|
  | `he_8A_200` | -2.89158942 | 5 |
  | `he_12A_200` | -2.89158933 | 5 |
  | `04_silicon_200` | -7.76180696 | 5 |
  | `15c_quartz_400` | -109.08184057 | 10 |
  | `15b_knbo3_400` | -104.26382840 | 16 |

  The runs of the present engine at 0.8 stay where they are
  (`jobs/claude/r44_pbe/runs_check6/`, `r44_pbe/helium/`) as the
  record of the old way.

**For the programmer's ruling.** RULED 2026-12-29: "I approve
all three items".

1. **A resource-control file without the new entry.** Proposed:
   as was done for the three convergence limits, read it with a
   fall-back written in `makeinput.py` (0.9), so that an older
   file of a user keeps working and gets the finer mesh for
   `pbe`. The cost is the number 0.9 written in two places. The
   alternative is to stop with a message telling the user to add
   the entry.
2. **The name** `xc_spacing_samp_gradient`.
3. **The baselines of the runs with `pbe`** are made again with
   0.9 in the decks (check 11), and the existing ones are kept
   beside them as the record of the old way.
