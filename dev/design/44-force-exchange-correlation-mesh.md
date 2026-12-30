## 44. The Force on the Atoms: the Exchange-Correlation Mesh Term

**Status: drafted 2026-12-30; its four points were ruled on the
same day (44.14).** Its PSEUDOCODE is sections 71 (part A and
form 2) and 72 (the mesh), drafted 2026-12-30; nothing is coded.
The shared mesh routines it asks for (44.8) are DESIGN 45, coded
and tested.

Parent: ARCHITECTURE 20 (forces and stress), which serves VISION
Goal 10. This section completes DESIGN 42 (the plain case): it is
term 7 of DESIGN 42.5, the derivative of the exchange-correlation
energy with the fitted charge held fixed. The notation of DESIGN
42.2 is used. The theory is in note 3,
`notes/forces-fitted-charge-terms-2026-12-29.md`, sections 3 to 7.

Lengths are in bohr and energies in hartree throughout.

The code was read for this section on 2026-12-30, after the work
that gave the engine one call of the functional had been committed
(`20e8958`): `getECMeshParameters`, `gatherRayBounds` and
`makeECMeshAndOverlap` of `exchCorr.f90`, `makeExchCorrPot` of
`scfExchCorrPot.F90`, `sumTotalEnergy` of `scfEnergy.F90`, and
`evaluateFunctional` of `xcFunctionals.f90`.

### 44.1 What the Section Covers

The force from the exchange-correlation energy, in the two forms
ruled on 2026-12-29 (note 3, section 7, item 2):

- **Form 1, the mesh followed.** The derivative of the energy
  exactly as the engine sums it, with everything that moves when
  an atom moves: the Gaussians, the mesh points, the lengths of
  the rays, the weights. This is what a finite difference of the
  energy over a short displacement measures.
- **Form 2, the mesh taken as exact.** The derivative the energy
  would have if the mesh sums were exact integrals and the fits
  on it were exact. It is cheaper and does not follow the ripple
  that the mesh puts on the energy.

Neither is chosen as the force of a run until both exist and have
been compared (same ruling). Each is a complete term 7: a run uses
one or the other, never their sum.

Under the conditions of the plain case (DESIGN 42.1). Sections
44.2 to 44.8 are written for a functional of the density alone.
A functional that also uses the gradient of the density (`pbe`)
adds one term to form 1 and nothing to the shape of form 2; 44.9
gives both, and the first coded version includes them (ruled
2026-12-30). Spin polarization is left out and built for (44.10).

### 44.2 The Energy, as the Engine Computes It

**The mesh.** Around every potential site lies a set of points,
each with a weight `w` (`radialWeight`). For potential Gaussian
(term) k and mesh point p,

    g_k(p) = sum over the sites of the type of k and their
             periodic images of exp(-alpha_k d^2)

with d the distance from that site to p (`exchRhoOp(k,p,1)`).

**The fit on the mesh.** With the sums running over every point of
every site's mesh:

    M_kl  = sum_p w_p g_k(p) g_l(p)            (exchCorrOverlap)
    rho_X(p) = max( 0, sum_k q_X,k g_k(p) )    (formMeshDensities)
    b_X,k = sum_p w_p eps(rho_X(p)) g_k(p)     (exchCorrIntegrals)
    e_X   = M^-1 b_X                           (exchCorr%energy...)

X stands for one of two charges: the total (`charges%total`,
giving `energyTotal`) and the core alone (`charges%core`, giving
`energyCore`). `eps` is the exchange-correlation energy for each
electron that the functional returns at a density. `e_X` is
therefore a least-squares fit of that function to the potential's
Gaussians, with the mesh deciding what "least squares" means.

**The energy** (`sumTotalEnergy`), with S the exact overlap of the
terms (`potAlphaOverlap`):

    E_xc = q_tot . S . e_tot  -  q_core . S . e_core

**The weights are those of a fit, not of an integral.** The decks
give every direction the weight 0.5 (`WTIN_WTOUT`), where an
integral over the sphere with 100 directions would need 4 pi / 100
= 0.126. Nothing in the energy notices: multiplying every weight
by one number multiplies M and b alike and leaves `e_X` where it
was. So no sum over the mesh points may be used as an integral by
itself; a mesh sum means something only after it has been divided
by M. Form 2 was first written as a plain mesh sum and was wrong
by exactly this factor (44.6).

### 44.3 How the Mesh Depends on the Positions

From `getECMeshParameters`, `gatherRayBounds` and
`makeECMeshAndOverlap`.

- **Directions.** Every site has the same `numSampleVectors` unit
  vectors `u_j`, fixed in space (`makeSampleVectors`).
- **The length of a ray.** Ray j of site i has the length

      R_ij = min( maxRadius, min over planes of |b|^2 / (b . u_j) )

  over the planes with `b . u_j > 0`. A plane stands between site
  i and one periodic image of a site n: `b = f (tau_n + L -
  tau_i)`, the vector from site i to the nearest point of the
  plane, with `f = c_i / (c_i + c_n)` from the covalent radii c
  of the two types. `maxRadius = sqrt(rSampleOut / minPotAlpha)`
  is the same for every site and does not depend on the positions.
- **The points of a ray.** At the radii `R, R s, R s^2, ...` (s is
  `rSampleSpace`) until a radius falls below `minRadius =
  sqrt(rSampleIn / (largest exponent of the type))`; then one
  closing point at `0.75 sqrt(s)` times that last radius. The
  weight of an ordinary point at radius r is
  `a (1 - s) / sqrt(s) r^3`, halved for the outermost point, and
  that of the closing point `a r'^3 / 3` with `r' = sqrt(s)` times
  the last radius; a is the weight of the direction
  (`angSampleWeights`).
- **Position of a point:** the position of site i, taken back into
  the cell by its nearest lattice vector (`potLatticeSep`), plus
  radius times direction.

Two facts follow, and form 1 rests on them. While the number of
points on a ray stays the same,

    every point of the ray is at a fixed fraction c of R_ij,
    every weight of the ray is a fixed number times R_ij^3.

So a ray answers a move in only two ways: it is carried along with
its own site, and its length changes. And its length depends on
the positions through one plane only, the one that ends it: on
`tau_n - tau_i` for that one neighbour n. A ray that reaches
`maxRadius`, or that ends on the plane of an image of its own
site, does not change length when an atom moves.

### 44.4 Form 1: the Mesh Followed

**The derivative, before any mesh enters.** For either charge X,
`E_X = q . S . M^-1 . b`. Define a second list of coefficients,

    lambda_X = M^-1 S q_X

Then `E_X = lambda_X . b_X`, and for any small change with q held
fixed,

    dE_X = q_X . dS . e_X  +  lambda_X . db_X  -  lambda_X . dM . e_X

**At a mesh point.** Write the three lists of coefficients as
functions, evaluated at point p:

    Lam_X(p) = sum_k lambda_X,k g_k(p)
    Fit_X(p) = sum_k e_X,k g_k(p)       the fitted energy for each
                                        electron
    res_X(p) = eps(rho_X(p)) - Fit_X(p) what the fit missed at p

and `eps'_X(p)` for the derivative of `eps` with respect to the
density, at `rho_X(p)`. Putting the changes of `w_p` and of every
`g_k(p)` into `db` and `dM` and collecting:

    lambda . db - lambda . dM . e  =  sum_p of

        dw_p  Lam res
      + w_p [ res  sum_k lambda_k dg_k(p)
              + Lam ( eps' sum_k q_k dg_k(p) - sum_k e_k dg_k(p) ) ]

(X dropped). Everything a move does to the mesh is in `dw_p` and
`dg_k(p)`. It is convenient to give each term k one number at each
point, which multiplies whatever change that Gaussian undergoes
there, already combined over the two charges with their signs:

    C_k(p) = w_p sum over X of (+ for total, - for core)
             [ res_X lambda_X,k + Lam_X ( eps'_X q_X,k - e_X,k ) ]

**If the mesh integrated exactly,** M would equal S, `lambda`
would equal q, `Lam` would be the density, and `res` would vanish.
`lambda - q` and `res` measure how far the mesh is from that, and
form 1 differs from form 2 by terms that carry one or the other.

The derivative has three parts. `F_a` is minus the sum of the
three with respect to `tau_a`.

**Part A: the exact overlap.**

    sum over X of (+, -)  q_X . dS . e_X

S is built in the loop over pairs of potential sites of the
electrostatics (`neutralAndNuclearQPot`), and its derivative is
already taken there for term 5 (DESIGN 42.10). Part A is one more
weight on that same derivative: beside `-vhat_beta q_alpha` of
term 5, the overlap derivative of the Gaussians alpha and beta
receives

    + e_tot,beta q_tot,alpha  -  e_core,beta q_core,alpha

No new loop.

**Part B: a Gaussian moves against a point.** Take a point p of
site i and one Gaussian k centred on site l at the image L, at the
vector `d = p - tau_l - L` from its centre. Its value at p changes
only if l and i move differently:

    d( exp(-alpha_k d^2) ) = 2 alpha_k exp(-alpha_k d^2)
                             d . (dtau_l - dtau_i)

So each such pair gives the vector

    t = C_k(p) 2 alpha_k exp(-alpha_k d^2) d

which is added to the derivative with respect to `tau_l` and
subtracted from that with respect to `tau_i`. A Gaussian of the
point's own site, at any image, gives nothing: it travels with the
point.

**Part C: the rays change length.** For ray j of site i, sum over
its points m, each at the fraction `c_m` of the length:

    A_ij = sum_m [ (3 / R_ij) w_m sum over X of (+, -) Lam_X res_X
                   + c_m u_j . G(p_m) ]

    G(p) = - sum over every Gaussian at every site and image of
             C_k(p) 2 alpha_k exp(-alpha_k d^2) d

`A_ij` is the derivative of the energy with respect to the length
of the ray: its first piece is the growth of the weights, its
second the sliding of the points outward along `u_j`, with G the
gradient with respect to the position of the point. G includes the
Gaussians of the point's own site, because here the point moves
and its site does not.

If the ray is ended by the plane of site n (not an image of i
itself), with b the vector to that plane and f its fraction
(44.3):

    dR_ij / dtau_n = f [ 2 b (b . u_j) - |b|^2 u_j ] / (b . u_j)^2

`A_ij` times this vector is added to the derivative with respect
to `tau_n` and subtracted from that with respect to `tau_i`.

**The forces sum to zero, exactly.** Part A is a sum over pairs
with opposite contributions to the two sites, and every
contribution of parts B and C is added to one atom and subtracted
from another. The printed sum of the forces of form 1 (DESIGN
42.13) is therefore zero to rounding, and anything else is a
fault of the code.

**Checked on a model.** A script with the engine's rules and none
of its code (`jobs/claude/force_mesh_term/mesh_derivative_check.py`;
three atoms, two Gaussians each, 60 directions, rays ending on
planes, closing points, `eps = -rho^(1/3)`) compares parts A, B
and C with a five-point finite difference of the energy at fixed
coefficients. Moving one atom: +3.6556274210 by difference and
+3.6556274201 by the formulas along x; the other two axes agree to
the same ten digits, and the forces sum to 2e-14. This checks the
algebra and the geometry of the rays. It does not check the
engine's mesh, which the tests of 44.11 do.

### 44.5 Where the Energy Has No Derivative

The engine's mesh energy changes in whole steps, or changes slope,
at isolated arrangements. Form 1 is the derivative between them
and says nothing at them. In order of size:

- **The plane that ends a ray gives way to another.** The length
  of the ray is continuous and its slope is not. This is a kink,
  not a step; it is part of the ripple of note 3, section 4.
- **The number of points on a ray changes by one,** when its
  innermost ordinary point crosses `minRadius`. Measured for
  water: a step of 3e-9 in the energy (note 3, section 4), and so
  ignored.
- **A density is cut off at zero** (`formMeshDensities`). Where
  the fitted density of a point is negative it is set to zero,
  and there `eps'` is taken as zero: the point's density does not
  change with a small move. The energy has a kink where a point's
  density passes through zero.
- **A point changes weighting zone.** The weight of a direction
  may differ inside and outside half the covalent radius. The
  decks give both zones the same weight, and then nothing happens.
  With unequal weights a point crossing the boundary is a step,
  and form 1 does not follow it.
- **The cut-offs of the Gaussians at a point**
  (`logElecThresh`): steps of the size of the cut-off, 1e-16.

None of these is repaired or smoothed here. A finite difference
that straddles one of them will disagree with form 1, which is why
the standing test uses a displacement of 0.001 (ruled 2026-12-29).

### 44.6 Form 2: the Mesh Taken as Exact

If the mesh sums were exact integrals and the fits exact, the
energy would be the integral of `rho eps(rho)` for the total
charge, less the same for the core. Its derivative at fixed
coefficients is the potential of the functional, `v = eps + rho
eps'`, against the change of the density, and the density changes
only because the Gaussians of the moved atom move.

**No mesh sum is used directly** (44.2: the weights are not those
of an integral). The potential is fitted to the Gaussians, as the
engine fits it in every iteration, and the integral of a fitted
potential against a moving Gaussian is a derivative of the exact
overlap:

    dE_xc / dtau_a  (form 2)  =
        sum over terms l on atom a, over all terms k, of
        ( v_tot,k q_tot,l - v_core,k q_core,l ) dS_kl / dtau_a

- `v_tot` is the fit of the potential at the total density: the
  coefficients the cycle itself fits (`exchCorr%potential`).
- `v_core` is the same fit at the core density. The cycle does
  not make it. The force stage does, with one more set of mesh
  sums and the same M (44.7).
- `dS_kl / dtau_a` moves only the Gaussian l. In the pair loop of
  DESIGN 42.10 this is the overlap derivative credited to one of
  the two sites and not to the other.

So form 2 needs no loop over the mesh beyond the one that makes
the fits, and no derivative of the mesh: it is a third weight on
the overlap derivative of the pair loop, of the same cost as term
5.

**Its forces do not sum to zero,** because the two Gaussians of a
pair enter with different weights. The sum over the atoms is the
error of the fit acting on the whole structure, and it is printed
as a measure of how far form 2 is from exact.

**Checked on the same model.** With `eps = -rho`, a function the
model's Gaussians fit exactly, form 2 and form 1 and the finite
difference agree to ten digits (+12.2081585961 along x), which
checks the algebra of form 2. With `eps = -rho^(1/3)`, which the
model's six Gaussians fit badly, form 2 is far from form 1 (8.4
against 3.7). The model says nothing about how close the two are
in the engine, where the fit has many more Gaussians; that is the
measurement the ruling of 2026-12-29 asked for.

### 44.7 The Computation

A routine of the exchange-correlation code, called by the force
stage of DESIGN 42.12 (the derivative of a term lives beside the
term, ARCHITECTURE 20.5). It is given the total and the core
charge of the converged iteration and returns, for each atom, the
three components of parts B and C; and it returns the lists of
coefficients that the pair loop of the electrostatics needs for
part A and for form 2. In order:

1. **The lists the cycle already made are held, not made again**
   (ruled 2026-12-30). `makeExchCorrPot` fits `e_tot`, `e_core`
   and `v_tot` in every iteration. They are three lists of
   `potDim` numbers each, and they are handed to the force with
   the charges (DESIGN 42.12). For that they must outlive step 9
   of `makeSCFPot`, which releases them today, six steps before
   the routine knows whether the iteration converged: their
   release moves to the last step of `makeSCFPot`, and a comment
   there says that they are kept for the force and why.

   What holding saves is one pass over the stored meshes of every
   site. The cycle makes two such passes in every iteration, in
   `makeExchCorrPot` and in `measureConvergence`, and they are
   most of the stage "Make SCF Potential" (task R62 measured 510
   ms an iteration for `15b_knbo3_400`, of which the functional
   itself is 55 ms). So making the lists again would cost about
   half of one iteration's share of that stage for each force:
   a few percent of that stage in a run of sixteen iterations,
   and more in a relaxation, where a step may need only a few.
   Holding costs the memory of three lists of `potDim` numbers.
2. **One solve with M** (read from the setup file) for two
   right-hand sides, `S q_tot` and `S q_core`, gives `lambda_tot`
   and `lambda_core`.
3. **Form 1, the pass with derivatives.** For each site i:
   - lay the mesh of the site out again: the planes of the site
     with the neighbour each belongs to, the length of each ray
     and the plane that ends it, the points and weights of each
     ray (44.8 says how this is kept identical to the setup);
   - read the site's Gaussian values from the setup file; form
     `rho`, `eps`, `eps'`, `Lam`, `Fit`, `res` at each point for
     both charges, and from them `C_k(p)`;
   - for each point, walk the sites and their images as
     `makeECMeshAndOverlap` does, with the same cut-offs, and for
     each Gaussian met form the vector t of part B. Subtract it
     from the point's G in every case. If the Gaussian belongs to
     another site, also add it to that site and subtract it from
     site i; if it belongs to site i itself, do neither;
   - for each ray, form `A_ij` and credit it as part C;
   - add the site's share to two sets of mesh sums that ride on
     this pass: of `eps(rho_tot)` against each Gaussian, for the
     check below, and of the potential at the core density, for
     `v_core`.
4. **After the pass:** solve with M once more for `v_core`, which
   form 2 needs and the cycle never makes. And check the held
   lists against the mesh the pass has just walked: M times
   `e_tot` must equal the mesh sums of `eps(rho_tot)` to
   rounding. If it does not, the lists that were held are not
   those of this mesh and the force stops with a message.
5. **Form 2** is then complete apart from the pair loop: it
   needs `v_tot` and `v_core` only. A run that wants form 2
   alone still needs `v_core`, and so one pass that forms those
   mesh sums and nothing else.

**The value of `eps'`** needs nothing new from the functional:
for a functional of the density alone `v = eps + rho eps'`, so
`eps' = (v - eps) / rho`, with v and `eps` from the one call
(`potUp` and `exchCorrEnergy`). It is used only where the density
is greater than zero.

**Cost.** The pass with derivatives has the loops of
`makeECMeshAndOverlap` (points, sites, images, exponents) with a
few more multiplications inside, so form 1 costs about what
laying the mesh out cost in the setup, once. Form 2 alone costs
one pass over the stored meshes, as `makeExchCorrPot` makes in
every iteration.

**Processes.** The setup lays the mesh out on the root process
alone (`setupSCF` calls `makeECMeshAndOverlap` under `mpiRank ==
0`), and so does the plain case here. Each site's mesh is
independent of the others once the six lists exist, so dealing
the sites among the processes is a later step that changes
nothing above.

**The stress** will come from the same pass: each vector t times
the vector d it acts along, and `A_ij` times the change of the
ray length under a strain. The rays that end at `maxRadius` do
not scale with the cell (note 3, section 8). Not in the plain
case.

### 44.8 One Mesh Rule, Used Three Times

Form 1 is the derivative of the energy only if the mesh it lays
out is the mesh the energy was summed on, point for point. Today
the rule for the points of a ray is written twice, in
`getECMeshParameters` (to count them) and in
`makeECMeshAndOverlap` (to place them), and each copy carries the
remark that its three tests are hard to follow. The force would
be a third copy.

This section asks for two small routines in `exchCorr.f90`, and
for the two setup routines to call them, so that there is one
statement of each rule:

- **the rays of a site:** from the planes of the site, the length
  of every ray and which plane ends it. `gatherRayBounds` is
  extended to return, for each plane, the site it belongs to and
  its fraction f, which the setup does not need and the force
  does;
- **the points of a ray:** from a length, the fraction of the
  length at which each point lies and the number that multiplies
  the cube of the length to give its weight.

How the setup routines are changed to call them is for
PSEUDOCODE, with the seam read again there. The change to the
setup is checked by the reference runs: every one must stay
unchanged byte for byte.

**A check in every run.** The weights the force lays out for a
site are compared with those read from the setup file, and the
Gaussian values it sums site by site in part B are compared with
the stored `exchRhoOp`. Both must agree to rounding; the force
stops with a message if they do not.

### 44.9 A Functional of the Gradient: What It Adds

Compared on 2026-12-30 with the gradient functional as the engine
now has it (DESIGN 39, 41; `makeExchCorrPot` and
`evaluateFunctional` as committed in `20e8958`).

For such a functional `eps` depends on the density and on sigma,
the square of the gradient of the density. `formMeshDensities`
forms the gradient at each point from rows 2 to 4 of `exchRhoOp`,
which hold each Gaussian times the components of the vector from
its site to the point.

**Form 1 gains one term, and everything it needs is already
returned by the one call.** Wherever a Gaussian moves against a
point (part B), the gradient of the density at the point changes
as well as the density. The vector t of part B becomes

    t = C_k(p) 2 alpha_k exp(-alpha_k d^2) d
      - 2 w_p sum over X of (+, -)
            Lam_X eps_sigma,X q_X,k  J_k . grad(rho_X)

    J_k = -2 alpha_k exp(-alpha_k d^2)
          ( 1 - 2 alpha_k d d^T )

`J_k` is the matrix of second derivatives of the Gaussian, a
closed form in d; nothing is stored for it. `eps'` in `C_k(p)` is
now the derivative with respect to the density at fixed sigma.
Parts A and C are unchanged: part C uses G, which is minus the
sum of the vectors t, and so carries the new term with it.

The two derivatives of `eps` come from what `evaluateFunctional`
returns in the form the engine adopted with DESIGN 41: with `f =
rho eps`, it gives `f_rho` (`potUp`) and `f_sigma`
(`energyByGradSqTotal`), and

    eps_rho = (f_rho - eps) / rho      eps_sigma = f_sigma / rho

For the core density the cycle asks the call for the energy
alone. The force asks for the two derivatives as well, which the
call allows, and keeps the gradient of the core density as a
vector, of which the cycle keeps only the square.

**Checked on the model.** With `eps = -rho^(1/3) - 0.02 sigma /
(1 + rho)` (`mesh_derivative_check.py gradient`): +3.8440804143
by finite difference and +3.8440804140 by the formulas along x,
the other axes alike, and the forces sum to 8e-15.

**Form 2 keeps its shape.** `v_tot` is the fit the cycle already
makes by parts (DESIGN 41), and `v_core` is fitted by parts in
the same way. One thing is inherited: DESIGN 41.2 measured that
integration by parts is only approximately true on this mesh,
because the mesh is a fit and not an integral (task R60). Form 2
for a functional of the gradient carries that error on top of
its own.

**Three things outside this section bear on it.**

- **The default radial spacing differs.** It is 0.9 for a
  functional of the gradient and 0.8 otherwise (DESIGN 41.13),
  so "the default mesh" of the standing test depends on the
  functional, and the test names the spacing it used.
- **Spin with a functional of the gradient** (task R59) will
  give the call more gradient numbers than the three it has. The
  new term above then has one copy for each, of the same form.
- **A mesh that integrates** (task R60, which the programmer
  wants explored) would change this section more than anything
  else in it. The algebra of 44.4 holds for any points and
  weights, and so does part B. Part C is the derivative of
  today's rule for the rays and would be written again for
  another rule. If the fit on the mesh were replaced by a plain
  sum, `lambda` would become q, `res` would vanish, and forms 1
  and 2 would draw together.

### 44.10 Spin Polarization: the Room Left for It

Left out, by the ruling on DESIGN 42.1. What it will add: `eps`
then depends on the total density and on the spin difference, and
the energy has a second pair of terms for the spin difference
(`sumTotalEnergy` forms `exchCorrEnergyDiff`). In form 1 each
point gains a second density with its own `eps'`; in form 2 each
spin direction has its own fitted potential, which the cycle
already makes. The lists of 44.7, the numbers `C_k(p)` and every
loop over the two charges are therefore written with an index for
the spin direction, of extent one, from the first version.

### 44.11 Tests

On water (`16_water_100`, hydrogen 2 moved along x) at the
settings ruled 2026-12-29, unless said otherwise.

1. **The held lists belong to the mesh:** the check of 44.7,
   step 4, in every run.
2. **The mesh laid out again:** the two checks of 44.8, in every
   run. Also, once: the ray lengths against those the engine
   prints when asked for its mesh (`PRINT_XC_MESH`).
3. **The reference runs** unchanged byte for byte after the setup
   routines are changed to call the shared routines (44.8).
4. **Part A alone:** against a finite difference of `q . S . e`
   with S from displaced setups and the lists fixed.
5. **The length of a ray:** `dR / dtau` against a finite
   difference of the printed ray lengths of displaced setups.
6. **Form 1 whole:** against the slope of the exchange-correlation
   energy recomputed at fixed coefficients from displaced setups,
   which note 3 measured as +0.064260, so that term 7 gives
   -0.064260 on hydrogen 2 along x. The agreement expected is set
   by the first run of the test (ruled 2026-12-29).
7. **The sum of the forces of form 1:** zero to rounding.
8. **Form 2:** no pass or fail. Reported: its difference from
   form 1 and from the finite difference, and the sum of its
   forces over the atoms, at 100, 400 and 1600 directions.
9. **Moving oxygen,** the atom with a core charge: tests 6 and 8
   again, since the core terms of both forms matter only there.
10. **The total** (DESIGN 42.14, item 7) can now be formed.

### 44.12 What This Section Takes from the Running Program

Read from the code on 2026-12-30.

- **The charges** `q_tot` and `q_core`: already in the variable
  that `makeSCFPot` hands to the force (DESIGN 42.12).
- **The fitted lists** `e_tot`, `e_core` (`exchCorr%energyTotal`,
  `%energyCore`) and `v_tot` (`exchCorr%potential`): allocated
  and set by `makeExchCorrPot` (step 6 of `makeSCFPot`), read by
  `makeDarwinPot`, `sumTotalEnergy` and `formOutputPot`, and
  released by `formOutputPot` (step 9). The hand-over step of
  DESIGN 42.12 runs after step 15, so the release moves to
  `releaseUpdateArrays` (step 16) and the hand-over step copies
  the three lists (44.7, step 1). `potentialUpdate.F90` is being
  divided by other work (ARCHITECTURE 19); the move is one
  release changing steps and adds nothing to any existing step.
- **The setup file's mesh data:** for each site the number of
  points, the weights and the Gaussian values (`numPoints_did`,
  `radialWeight_did`, `exchRhoOp_did`), and M
  (`exchCorrOverlap_did`). Written by `makeECMeshAndOverlap`,
  read by `makeExchCorrPot` in every iteration and by
  `measureConvergence`; the handles are open through the cycle.
  The solver destroys the copy of M it is given, so M is read
  afresh.
- **`radialWeight` and `exchRhoOp`** of `O_ExchangeCorrelation`:
  allocated by `makeExchCorrPot`, read again and released by
  `measureConvergence` in every iteration. The force stage finds
  them released and allocates its own.
- **The positions of the mesh points are stored nowhere.** The
  setup keeps the ray lengths (`siteSampleMaxRadius`) and the
  reduced site positions (`potLatticeSep`) only until
  `makeECMeshAndOverlap` has finished, and it never records which
  plane ended a ray. The force lays the mesh out again (44.8).
  Those two arrays are also left allocated on two paths through
  the setup, which is BUG-038 of `campaigns/debug.md`.
- **The directions** (`angSampleVectors`): allocated by
  `makeSampleVectors` before the setup, released by `cleanUpSCF`
  after `mainSCF` returns. Available.
- **Lattice vectors** (`cellDimsReal`, `cellSizesReal`,
  `findLatticeVector`, `negligLimitReal`), **potential sites and
  types** (`potSites`, `potTypes`: positions, exponents, covalent
  radius, `firstPotType`), `minPotAlpha`, `logElecThresh`, and
  the mesh settings (`rSampleIn`, `rSampleOut`, `rSampleSpace`,
  `angSampleWeights`): as the setup uses them.
- **The functional:** `evaluateFunctional` and
  `functionalUsesGradient` of `O_XCFunctionals`, with
  `xcFunctional` of `O_Potential`. The force asks for the
  potential at the core density as well, which the cycle does not
  ask for; the call allows it.
- **S** (`potAlphaOverlap` of `O_ElectroStatics`) and **the
  linear solver** (`solveDPOSVX`): as `makeExchCorrPot` and
  `sumTotalEnergy` use them.
- **A potential site is an atom:** the assumption and the check
  of DESIGN 42.8 hold here too. A site whose type has no covalent
  radius has no mesh and bounds no ray; it still receives force
  from part B through its Gaussians.
- **The pair loop of DESIGN 42.10** receives two more lists of
  weights: part A (`e_tot`, `e_core`) and form 2 (`v_tot`,
  `v_core`).

### 44.13 Alternatives Rejected

- **Form 2 as a sum over the mesh points** of the potential times
  the change of the density. Wrong by the ratio of the weights to
  those of an integral (44.2); found by the model check before
  anything was coded.
- **Making the cycle's fits again in the force stage,** so that
  `makeSCFPot` need not hold them past step 9. First proposed
  here; set aside by the ruling of 2026-12-30, because it costs
  a pass over every site's stored mesh for each force and
  holding costs three short lists (44.7, step 1).
- **Storing the positions of the mesh points in the setup file.**
  The force also needs which plane ended each ray, and laying the
  mesh out is cheap beside summing the Gaussians on it.
- **Differencing the mesh sums** between two displaced meshes to
  avoid the derivation. It costs two setups for each atom and
  direction, and it inherits the steps of 44.5.
- **Smoothing the kinks and steps of 44.5** so that the energy
  has a derivative everywhere. That changes the energy the code
  reports and belongs with the question of the mesh itself (task
  F14), not here.

### 44.14 Open Points

For the programmer:

1. DECIDED (2026-12-30), "for now": form 2 is the fitted
   potential against the overlap derivative (44.6), in the pair
   loop that term 5 already uses, with no derivative of the mesh.
2. DECIDED (2026-12-30): the shared mesh routines of 44.8. The
   two setup routines are changed to call them, so that the rule
   for the points of a ray is written once.
3. DECIDED (2026-12-30): the term of a functional of the
   gradient (44.9) is in the first version. It is tested second,
   after the functional of the density alone has passed on
   water. The programmer first asked that 44.9 be compared with
   the gradient functional as the other work had left it; the
   comparison showed the addition to be one term in part B, made
   from numbers the one call already returns, and it was checked
   on the model.
4. DECIDED (2026-12-30): the fitted lists of the cycle are held
   for the force and not made again (44.7, step 1), the memory
   being three lists of `potDim` numbers. The code says at the
   place of the release what is kept and why.
