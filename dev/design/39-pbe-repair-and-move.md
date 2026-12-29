## 39. `pbe` Repaired and Moved to the Functional Module

*Drafted 2026-12-27 for the programmer's review, on his ruling of
that day that `pbe96` is repaired now (ARCHITECTURE 18.9). Coded
2026-12-27 to 2026-12-29 by PSEUDOCODE 65; the results of the
checks are in 39.10. Not installed. Parent:
ARCHITECTURE 18 (the contract of 18.2 for a functional of the
gradient). Carries out TODO R44 and the last move of R38. The six
things put to him in 39.11 were ruled on the same day.*

### 39.1 The Problem

Codes 200 and 400 of `xc_code.dat` name the functional of Perdew,
Burke and Ernzerhof (39.12), which depends on the gradient of the
density as well as on the density. In the engine it is the routine
`pbe96` of `scfExchCorrPot.F90`, fed with derivatives of the
density that `formMeshDensities` forms from rows 2 to 10 of the
mesh operator `exchRhoOp`, which the setup stage
(`makeECMeshAndOverlap` of `exchCorr.f90`) fills.

The routine and both of the places that feed it were read on
2026-12-27 against the three papers of 39.12. Eight defects were
found. Three are in the routine, four in what it is given, one at
the call.

1. **`pbe96`: the radius.** The radius of the sphere that holds
   one electron is coded as (3 pi rho / 4)^(1/3). The papers
   define it as (3 / (4 pi rho))^(1/3). It feeds the whole
   correlation part.
2. **`pbe96`: a term that should be zero.** The derivative of the
   correlation energy with respect to the spin fraction (`ECZET`)
   is set to a number that is not zero. For equal spin
   populations it is zero. It is added to the potential.
3. **`pbe96`: no guard.** Nothing guards a density of zero or a
   gradient of zero, and the routine divides by both.
   `formMeshDensities` sets a negative density to exactly zero,
   so such points occur.
4. **`makeECMeshAndOverlap`: the stored rows.** Each stored
   derivative row is accumulated as (exponent) x (running sum) +
   (new term). What is meant is (running sum) + (exponent) x (new
   term). The rows are wrong wherever more than one site or
   periodic image contributes to a point.
5. **`formMeshDensities`: missing coefficients.** The mixed
   second derivatives (`SXY`, `SXZ`, `SYZ`) are sums of the
   operator with no charge coefficient. In `SXX`, `SYY`, `SZZ`
   the coefficient multiplies only the second of two terms.
6. **`formMeshDensities`: a missing exponent.** That second term
   of `SXX`, `SYY`, `SZZ` lacks the exponent of the Gaussian.
7. **`formMeshDensities`: forced signs.** The first derivatives
   of the core density and of the spin difference are forced to
   be at least 10^-8. A derivative has a sign.
8. **The call.** The call for the core density passes
   `exchCorrRho(10,j)` where `exchCorrRhoCore(10,j)` is meant.

**The size of 1 and 2** (computed 2026-12-27 from the formulas,
Hartree, at a gradient of s = 0.5 in the measure of 39.2). The
energy and potential are those of the uniform-gas correlation;
the last column is the term of defect 2.

| true r_s | r_s used | energy | as coded | potential | as coded | term |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | 0.825 | -0.0598 | -0.0643 | -0.0675 | -0.0722 | +0.025 |
| 2 | 0.413 | -0.0448 | -0.0816 | -0.0515 | -0.0902 | +0.031 |
| 4 | 0.206 | -0.0319 | -0.1003 | -0.0375 | -0.1095 | +0.037 |
| 6 | 0.138 | -0.0254 | -0.1117 | -0.0304 | -0.1212 | +0.041 |

**The consequence of 4 to 7** is that the routine has never been
given a correct gradient or second derivative in a crystal. No
result with code 200 or 400 can be relied on.

**The energies of NaN** that every run with these codes prints
(R44) are consistent with defect 3 and have not been traced to
it. Check 6 of 39.10 settles whether they go.

**What is right.** The exchange energy is equations 10 and 14 of
the paper with its constants. The gradient correction to the
correlation energy is equations 7 and 8 with its constants. The
uniform-gas correlation (`GCOR2`) is the form and constants of
Perdew and Wang (39.12). The potentials, apart from defect 2,
are the derivatives of those energies (39.2).

### 39.2 The Formulas

For equal spin populations, in Hartree units. rho is the density,
g the size of its gradient, L its Laplacian, and q the gradient
multiplied, component by component and summed, with the gradient
of its own size (the three numbers of ARCHITECTURE 18.2).

**Measures of the density and gradient** (paper, text after
equations 3 and 9):

```
k_F = (3 pi^2 rho)^(1/3)          Fermi wave number
r_s = (3 / (4 pi rho))^(1/3)      radius of one electron's sphere
k_s = sqrt(4 k_F / pi)            screening wave number
s   = g / (2 k_F rho)             gradient, measured for exchange
t   = g / (2 k_s rho)             gradient, measured for correlation
```

**Exchange energy for each electron** (equations 10 and 14):

```
e_x  = e_xUnif F(s)
e_xUnif = -3 k_F / (4 pi)
F(s) = 1 + kappa - kappa / (1 + mu s^2 / kappa)
kappa = 0.804       mu = beta pi^2 / 3 = 0.2195149727645171
```

**Correlation energy for each electron** (equations 3, 7 and 8):

```
e_c = e_cUnif(r_s) + H(r_s, t)
H   = gamma ln{ 1 + (beta/gamma) t^2 (1 + A t^2)
                                    / (1 + A t^2 + A^2 t^4) }
A   = (beta/gamma) / [ exp(-e_cUnif / gamma) - 1 ]
beta = 0.0667245506031492     gamma = (1 - ln 2) / pi^2
```

e_cUnif is the correlation energy of the uniform gas with equal
spin populations in the form of Perdew and Wang (their equation
10):

```
e_cUnif = -2 a (1 + a1 r_s) ln[ 1 + 1 / (2 a P) ]
P = b1 r_s^(1/2) + b2 r_s + b3 r_s^(3/2) + b4 r_s^2
a = 0.0310907   a1 = 0.21370   b1 = 7.5957   b2 = 3.5876
b3 = 1.6382     b4 = 0.49294
```

**The potential** is the derivative of the energy of the whole
density with respect to the density at a point. For an energy
for each electron that depends on rho and g it is

```
v = d(rho e)/d(rho) - div[ (d(rho e)/dg) (grad rho) / g ]
```

and the second term is where L and q enter. Written out, with
u = q / (rho^2 (2 k_F)^3) and w = L / (rho (2 k_F)^2):

```
v_x = e_xUnif [ (4/3) F - (u - (4/3) s^3) F2 - w F1 ]
F1  = (1/s) dF/ds = 2 mu / (1 + mu s^2 / kappa)^2
F2  = dF1/ds      = -4 (mu/kappa) s F1 / (1 + mu s^2 / kappa)
```

and, with u_c = q / (rho^2 (2 k_s)^3), w_c = L / (rho (2 k_s)^2),
H1 = (1/t) dH/dt and H2 = dH1/dt:

```
v_c = e_cUnif - (r_s/3) de_cUnif/dr_s
    + H - (r_s/3) dH/dr_s
    + t^2 H1 / 6 + 7 t^3 H2 / 6 - u_c H2 - w_c H1
```

where dH/dr_s is taken at fixed t and acts through A alone. None
of the three papers prints these; they are the form of the
reference routines that the paper's authors distributed, which
`pbe96` follows. They are not taken on trust here. On 2026-12-27
they were transcribed and tested as derivatives: for a spherical
density made of three Gaussians, the change of the energy when a
small Gaussian is added was compared with the integral of the
potential over that Gaussian.

| exponent added | part | change of energy | from the potential |
| --- | --- | --- | --- |
| 1.5 | exchange | -2.615644140 | -2.615644140 |
| 1.5 | correlation | -0.154708927 | -0.154708927 |
| 0.3 | exchange | -16.063284149 | -16.063284149 |
| 0.3 | correlation | -1.666171287 | -1.666171288 |

**Nothing in these formulas divides by the gradient.** At a
gradient of zero s, t, u and u_c are zero, the terms in w and
w_c remain, and every quantity is finite. The only division by
the gradient is in forming q (39.3), which is the caller's.

### 39.3 The Three Numbers, and How the Engine Forms Them

The fitted density is a sum over the potential's Gaussians,
coefficient c_i and exponent a_i, each centred on every site of
its type and on every periodic image. With d the vector from a
centre to the point, and the sum over centres written S:

```
rho          =  sum_i c_i S[ exp(-a_i d^2) ]
d rho / dx   =  sum_i c_i (-2 a_i) S[ d_x exp(-a_i d^2) ]
d2 rho/dx dy =  sum_i c_i { 4 a_i^2 S[ d_x d_y exp(-a_i d^2) ]
                          - 2 a_i delta_xy S[ exp(-a_i d^2) ] }
```

These are exact derivatives of the fitted density; nothing is
differenced.

**What the setup stage stores.** Row 1 of `exchRhoOp` is
S[exp(-a d^2)], as now. Rows 2 to 4 become S[d_x e], S[d_y e],
S[d_z e], and rows 5 to 10 become S[d_x d_x e], S[d_x d_y e],
S[d_x d_z e], S[d_y d_y e], S[d_y d_z e], S[d_z d_z e], in the
present order. They are plain sums over centres with no exponent
in them. This removes defect 4 by removing the multiplication it
got wrong. The vector d is `latticeOffset - cellDimsReal`, which
is the point less the centre (read 2026-12-27), so the signs
above are the right ones.

**What `formMeshDensities` forms.** The exponents enter where the
coefficients do, from `potAlphas` of `O_Potential`, which holds
the exponent of each coefficient. Each first derivative is the
sum over i of -2 a_i c_i times its row; each second derivative is
the sum over i of c_i times (4 a_i^2 times its row), less, for
the three with both directions the same, 2 a_i c_i times row 1.
That removes defects 5 and 6. Nothing is forced to a least value
(defect 7).

From the three first derivatives (the vector G) and the six
second derivatives (the symmetric matrix M) it then forms

```
g = |G|
L = M_xx + M_yy + M_zz
q = (G . M G) / g          and q = 0 where g = 0
```

The last line is right because |q| is never more than g times
the largest second derivative, so q goes to zero with g. The
three numbers are formed for the total density and again for the
core density. They are held in rows 2 to 4 of `exchCorrRho` and
`exchCorrRhoCore`, which shrink from ten rows to four.

**The derivatives of the spin difference** (`SXS`, `SYS`, `SZS`)
are formed today and read by nothing. They are not formed.
Unequal spin populations need more than this (39.8).

### 39.4 The Routine

One public routine of `O_XCFunctionals`, written from 39.2 and
not carried over from `pbe96`:

```
pbe (totalRho, spinDiffRho, gradSize, laplacian,
     gradDotGradOfSize, exchCorrEnergy, potUp, potDown)
```

- It is the contract of ARCHITECTURE 18.2 with the three numbers
  added after the two densities. Hartree; no state.
- Below the module's low-density threshold it returns three
  zeros, as every routine of the module does. That removes defect
  3 on the side of the density.
- It is for equal spin populations. potUp and potDown are equal.
  What it does when given a spin difference is put in 39.11
  item 2.
- The uniform-gas correlation of Perdew and Wang is a private
  routine of the module that returns the energy and its
  derivative with respect to r_s. `pbe` is its only caller today;
  it is kept apart because a functional of the density alone
  with that correlation is a likely later row.
- Every constant is a named parameter of the module with its
  source beside it. mu is computed from beta, as the paper
  defines it.
- The exchange and the correlation are computed in two clearly
  separated parts, each with the equation numbers of the paper in
  its comments, and the potential's terms are named for what
  they are (39.2), not `COMM`, `FACT3`, `Q8`.

### 39.5 What Changes in the Engine

1. `exchCorr.f90`, `makeECMeshAndOverlap`: rows 2 to 10 are
   accumulated as plain sums (39.3). The comment above them says
   what each row holds and where the exponents are applied.
2. `scfExchCorrPot.F90`, `formMeshDensities`: forms the
   derivatives and the three numbers as in 39.3. `potAlphas`
   joins the names taken from `O_Potential`. The eighteen sums of
   the total and core (`SX` to `SZZC`) remain as names of
   `makeExchCorrPot`; the three of the spin difference go.
3. `evaluateFunctionalOnMesh`: the branch for 200 and 400 makes
   two calls of `pbe`, one at the total density and one at the
   core density, each with that density's own three numbers and
   a spin difference of zero, in the shape of every other branch.
   Defect 8 goes with the old call.
4. `pbe96` and `GCOR2` are deleted. With DESIGN 38 done as well,
   `scfExchCorrPot.F90` holds no functional, and its note on the
   kept functionals goes.
5. Nothing else. The paths for a functional of the density alone
   (`GGA == 0`) allocate one row of `exchRhoOp` and do not pass
   through any line this section changes.

**Order with DESIGN 38.** The two do not touch the same lines
except the note of item 4. DESIGN 38 is coded first, as ruled.

**Setup results already on disk.** A setup file made with code
200 or 400 before this change holds rows 2 to 10 in the old,
wrong form, and the new engine would read them as the new form
without complaint. See 39.11 item 4.

### 39.6 The Size of the Change

Every result with codes 200 and 400 changes, and by a great
deal: the correlation potential alone moves by several hundredths
of a Hartree (39.1), and the gradients become right for the
first time. There is no old result to stay close to. The three
reference runs with these codes (`04_silicon_200`,
`15b_knbo3_400`, `15c_quartz_400`) get new baselines from this
work, which are accepted on the checks of 39.10 and not on
agreement with the old ones.

Every result with any other code is unchanged, byte for byte.

### 39.7 What Changes Outside the Engine

- `src/imago/auxiliary/xcFunctionalTest.f90` and
  `src/tests/test_xc_functionals.py` gain `pbe`.
- `xc_code.dat` is unchanged: rows 200 and 400 stay, with spin 1.
- `atomRSCF` is unchanged. Its input still offers no gradient
  functional (the programmer's ruling: left off for now). The
  routine is there for it when wanted, and the three numbers are
  what it can form from its radial derivatives (ARCHITECTURE
  18.2).
- The reference set stays at 22 runs; three get new baselines.

### 39.8 What This Section Does Not Do

- **Unequal spin populations.** The functional for them needs
  the gradient of each spin direction's density, and the gradient
  of the spin fraction, which is more than the three numbers of
  18.2. No row of `xc_code.dat` asks for it. TODO R59.
- It does not add the relativistic correction to exchange for
  this functional (ARCHITECTURE 18.2 offers none for a functional
  of the gradient).
- It does not make the one call of the functional. That is step
  7 of ARCHITECTURE 19.6, which this section and DESIGN 38
  together leave held up by nothing.
- It does not touch the +U code, which is still carried as it is.
- It does not change how the energy for each electron is fitted.

### 39.9 Seam Inventory

Read in `src/imago/exchCorr.f90`, `src/imago/scfExchCorrPot.F90`,
`src/imago/potential.f90` and `src/xcFunctionals.f90` on
2026-12-27.

- **`exchRhoOp(:,:,1:10)` at setup.** Made by
  `makeECMeshAndOverlap` of `exchCorr.f90`, which allocates it
  with ten rows when `GGA == 1` and one otherwise. Accumulated
  over the sites of a type and their periodic images, inside the
  loop over the points of one site's mesh. Written to the setup
  file by `h5dwrite_f` on `exchRhoOp_did(i)`, once for each
  potential site.
- **`exchRhoOp` in the cycle.** Allocated by `makeExchCorrPot`
  (`numOpValues` rows) and read from the setup file by
  `h5dread_f` on `exchRhoOp_did(i)`, once for each site in each
  iteration, before `formMeshDensities` is called.
- **`potAlphas(potDim)`.** A name of `O_Potential`
  (`potential.f90`), allocated there and filled at input from
  each type's exponents at that type's `cumulAlphaSum`. It lives
  for the run.
- **`charges%total`, `charges%core`.** The argument of
  `makeExchCorrPot`; the caller's, set by the fit of the charge
  in each iteration.
- **`GGA`, `xcCode`, `spin`.** Names of `O_Potential`, set at
  input from the row of `xc_code.dat`, before the setup stage.
- **`exchCorrRho`, `exchCorrRhoCore`.** Allocated by
  `makeExchCorrPot`, with rows 1 to 4 when `GGA == 1`; set by
  `formMeshDensities` once for each site.
- **The three numbers into `pbe`.** Rows 2 to 4 of those two
  arrays, read at each point by `evaluateFunctionalOnMesh`.
- **`exchCorrEnergy`, `potUp`, `potDown` out of `pbe`.** Scalars
  of `makeExchCorrPot`, accumulated into `exchCorrIntegrals` as
  the other branches accumulate theirs.

**One thing in this list rests on reading two places and is
tested, not assumed:** that the index of a coefficient in
`exchRhoOp` (a running count over types in the order the sites
meet them, in `makeECMeshAndOverlap`) is the index of its
exponent in `potAlphas` (`cumulAlphaSum` of its type). Row 1 and
the charges already rely on the first; the second is new here.
Check 3 of 39.10 fails if they differ.

### 39.10 Checks

Each is a test that the code could fail. Checks 1 and 2 are
judged by files of `src/tests/`; the others are runs under
`jobs/claude/r44_pbe/`.

1. **The potential is the derivative of the energy.** The test of
   39.2, made with the compiled routine: a spherical density of
   Gaussians, the energy integrated on a radial grid, a small
   Gaussian added, the change compared with the integral of the
   potential, for exchange and correlation together, to eight
   figures.
2. **The energies against the paper.** (a) At a gradient of zero
   the exchange is -3 k_F / (4 pi) and the correlation is Perdew
   and Wang's, at r_s of 0.5, 1, 2, 4 and 6, against values
   computed in the test from 39.2. (b) The exchange energy of the
   hydrogen atom's density, by the relation between one spin
   direction and equal spins (equation 11 of the paper: the
   routine at twice the density, halved), is -0.3059 Hartree, the
   published value for this functional (39.12); the transcription
   gives -0.30594. (c) The enhancement of exchange never exceeds
   1.804 (the bound the paper builds in), at s up to 100.
3. **The three numbers at the points of the mesh.** A build in
   the kept tree with a print, not committed, of the density and
   the three numbers at every point of the first site's mesh in
   `04_silicon_200`. A script computes the same four from the
   printed coefficients, the exponents, the positions of the
   atoms and the cell, summing over periodic images itself, and
   forms the derivatives by differences of the density at
   displaced points. Agreement to six figures at every point
   where the density is above the threshold. Silicon has two
   sites of one type and many images within reach, which is what
   defect 4 needs to show itself.
4. **A spoiled build fails check 3.** The accumulation of row 2
   put back to its present form; check 3 is to fail. Then
   restored.
5. **The other 19 reference runs** against the baseline
   `jobs/claude/makescfpot_step5/runs_5c/` (or the one DESIGN 38
   leaves): byte for byte.
6. **The three runs with `pbe`** print finite energies in every
   iteration and converge. Their total energies are compared with
   the same structures under code 101 or 301 and the differences
   written into this section; a difference for each atom far
   outside what the two functionals give for free atoms stops
   the work.
7. **A helium atom alone in a large box,** code 200: its total
   energy against the published value for this functional
   (39.12), within what the basis allows. Looked at and written
   down; it is costed before it is run.
8. **The full test suite,** and the 80-character check on every
   file touched.
9. **Silicon with no frozen core,** codes 101 and 200. Added
   2026-12-29, at the programmer's suggestion of `makeinput.py
   -nocore`, because check 6 left a question open (see its
   result).

**Results, 2026-12-27 to 2026-12-29,** all under
`jobs/claude/r44_pbe/`, coded by PSEUDOCODE 65.

- *Check 1:* passed. For exchange, correlation and their sum, and
  for added Gaussians of exponent 1.5 and 0.3, the two sides agree
  to 6 parts in 10^11 or better (the test asks for 1e-7), on
  15,001 radial points; four times as many points agree no
  better. The numbers are those of the table of 39.2. A copy of
  the module with the term `u_c H2` left out of the correlation
  potential (`spoiled/`) fails this test for the correlation and
  for the sum, and passes the other 33 tests.
- *Check 2:* passed. (a) To 1e-13; the correlation at r_s = 2 is
  -0.0448. (b) -0.3059 to four places. (c) The factor runs from 1
  to below 1.804 and never falls as s grows.
- *Check 3* (`check3/check3.py`, `check3/result_good.out`): passed
  at all 4,356 points of the first site's mesh. Largest difference
  between the engine and the script, as a fraction:

  | quantity | total density | core density |
  | --- | --- | --- |
  | density | 7e-14 | 1e-11 |
  | g | 3e-11 | 1e-11 |
  | L | 8e-9 | 7e-9 |
  | q | 2e-9 | 9e-10 |

  The script takes q from its definition, the gradient dotted
  with the gradient of g, by differences of g along the gradient,
  so it uses no matrix of second derivatives. Its step is 5e-4 of
  the distance to the nearest site, in extended precision, and
  the leading error of the differences is removed by combining
  the step with half the step. A first pass without that
  (step 2e-3) disagreed with the engine by up to 1e-3, exactly
  one third of the script's own change on halving the step, which
  is the mark of the script's error and not the engine's. L and q
  pass through zero, so each is measured against a size that does
  not: for L the larger of |L| and g over the distance to the
  nearest site, for q the larger of |q| and g times that.
- *Check 4* (`check3/result_spoiled.out`, every tenth point):
  with row 2 accumulated in the old form, g is wrong by up to a
  factor of 17 and q by 16, while the density and L, which do not
  use that row, still agree. The check fails as it should. That
  one row alone moves the total energy of silicon from -7.7616 to
  -7.7344 Hartree. The print and the old form were taken out by
  visible edits; `git status` then showed no file of `src/`
  changed, and the rebuilt engine repeated the run of step 3 byte
  for byte.
- *Check 5* (`runs_check5/`, `rerun_check5.log`): all 19 runs the
  same byte for byte in the three data files and the main output,
  against `jobs/claude/r38_vbh/runs_check5/`.
- *Check 6* (`runs_check6/`): all three print a finite total
  energy in every iteration, where the old path printed NaN, and
  converge in as many iterations as before.

  | run | iterations | total energy | same structure, other code |
  | --- | --- | --- | --- |
  | `04_silicon_200` | 5 | -7.76157825 | -7.80415179 (101) |
  | `15b_knbo3_400` | 16 | -104.26348268 | -104.00046369 (300) |
  | `15c_quartz_400` | 10 | -109.08171023 | -108.59637674 (300) |

  The comparison this check intended is not all there. The
  reference set has a run with Ceperley-Alder for silicon only;
  KNbO3 and quartz have Wigner (300), so their differences mix
  two things. And a total energy of a run with a frozen core
  leaves the core out, so none of the three can be set beside a
  published energy. In silicon the functional of the gradient
  comes out 0.043 Hartree HIGHER than Ceperley-Alder. Checks 7
  and 9 were used to find out whether that is a fault.
- *Check 7* (`helium/`): one helium atom, which has no core, in a
  cubic box, with codes 101 and 200.

  | box edge | code 101 | code 200 | 200 less 101 |
  | --- | --- | --- | --- |
  | 8 Angstrom | -2.83386527 | -2.89156710 | -0.05770 |
  | 12 Angstrom | -2.83386511 | -2.89156701 | -0.05770 |

  Each run takes under half a second and converges in 5
  iterations; the box changes the energy by 2e-7. Published total
  energies of the helium atom are about -2.835 in the local
  density approximation and -2.893 with this functional, a
  difference of about -0.058. **Those two figures are from memory
  and have not been checked against a paper in hand** (39.12);
  the agreement is to the third decimal until they are.
- *Check 8:* 2,105 tests pass; one fails
  (`test_element_data.py`, `test_silicon_coeffs`), as before this
  work and for a reason that has nothing to do with it. No line
  of a file touched is over 80 characters.
- *Check 9* (`silicon_nocore/`): the structure and k-points of
  the reference runs, made with `makeinput.py -nocore`.

  | run | code 101 | code 200 | 200 less 101 |
  | --- | --- | --- | --- |
  | frozen core | -7.80415179 | -7.76157825 | +0.043 |
  | no frozen core | -576.78596207 | -578.77502556 | -1.989 |

  With every electron counted the functional of the gradient is
  lower by 0.995 Hartree for each atom; for the free silicon atom
  the published difference is about 1.04 (from memory, as above).
  So the sign of check 6 is not a fault of the functional. What
  fits both rows is that each frozen-core total has the core's
  own exchange-correlation energy taken out, and that this piece
  is much the larger under the functional of the gradient. The
  subtraction has not been followed term by term; that
  explanation is the one that fits, and is not proved here.

### 39.11 The Programmer's Rulings

RULED 2026-12-27: "I agree with all six recommendations." Each
item below is adopted as proposed. On item 4 he added, the same
day: "There is no need to worry about reusing a setup file. We
will always just rerun from scratch." So nothing is read or
changed in `imago.py` for it, and the note of item 4 is all
that is done.

1. **The stored rows are plain sums and the exponents are
   applied in the cycle** (39.3). The alternative is to keep the
   exponents in the stored rows, corrected, and to store one
   more row for the term that lacks it. Proposed: plain sums;
   one fewer thing stored, and each formula of 39.3 visible whole
   in one place.
2. **A spin difference given to `pbe`.** The contract gives every
   functional one. Proposed: the routine stops with a message if
   it is not zero, because returning the answer for equal spins
   would be wrong with nothing said. The engine cannot reach
   this today (rows 200 and 400 have spin 1). It would be the
   module's first stop; the alternative is to ignore the
   argument and say so in the comment.
3. **The derivatives of the spin difference are no longer
   formed** (39.3), since nothing reads them.
4. **Old setup files.** Proposed: nothing is added to detect
   one. Every result of codes 200 and 400 made before this change
   is wrong whichever engine reads it, and a line in the release
   note of this work says they must be remade from the setup
   stage on. The alternative is a mark in the setup file that
   the engine tests, which is a change to the file's layout.
5. **New baselines for the three runs,** accepted on checks 1 to
   4, 6 and 7 (39.6).
6. **Unequal spin populations are not done here** (39.8; R59).

### 39.12 Sources

J. P. Perdew, K. Burke, M. Ernzerhof, "Generalized Gradient
Approximation Made Simple," Phys. Rev. Lett. 77, 3865 (1996).
Read 2026-12-27 from the programmer's copy. Equations 3, 7, 8,
10, 11 and 14 and the constants are as 39.2 gives them.

J. P. Perdew, K. Burke, Y. Wang, "Generalized gradient
approximation for the exchange-correlation hole of a
many-electron system," Phys. Rev. B 54, 16533 (1996). Read the
same day. Its equation 17 gives r_s = (3 / (4 pi n))^(1/3).

J. P. Perdew, K. Burke, "Comparison shopping for a
gradient-corrected density functional," Int. J. Quantum Chem.
57, 309 (1996). Read the same day; its equation 7 gives the same
radius.

J. P. Perdew, Y. Wang, "Accurate and simple analytic
representation of the electron-gas correlation energy," Phys.
Rev. B 45, 13244 (1992). Read 2026-12-27 from the programmer's
copy. Its equation 10 is the form of 39.2, and the column of its
table I for equal spin populations gives the six constants
(0.031091, 0.21370, 7.5957, 3.5876, 1.6382, 0.49294). Its
equations A5 to A8 are the derivative with respect to r_s that
`GCOR2` codes. Its equation 1 gives r_s = (3 / (4 pi n))^(1/3).
Its equation A3 shows that the derivative with respect to the
spin fraction is zero for equal spin populations, which is
defect 2 of 39.1. The first constant is printed to five figures;
the engine and the reference routines use 0.0310907, which is
(1 - ln 2) / pi^2, the exact value the paper constrains it to,
and the new routine computes it from that expression.

The reference routines of the paper's authors (`EXCHPBE`,
`CORPBE`, `GCOR2`, distributed by K. Burke), which `pbe96`
follows and whose form of the potential 39.2 uses. Compared from
memory, not from a copy; the derivative test of 39.2 is what the
potential rests on.

Not checked against a record, given as remembered, to be checked
before they are relied on: the exchange energy of the hydrogen
atom with this functional, -0.3059 Hartree (Y. Zhang, W. Yang,
Phys. Rev. Lett. 80, 890 (1998), and the reply of the paper's
authors that follows it); the total energy of the helium atom
with this functional, -2.8929 Hartree (S. Kurth, J. P. Perdew,
P. Blaha, Int. J. Quantum Chem. 75, 889 (1999)).
