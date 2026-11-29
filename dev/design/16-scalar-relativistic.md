## 16. Scalar-Relativistic Correction (Pauli Scheme)

*Serves VISION Goal 9, of which this is the scalar-relativistic
layer. Module placement, and the direction for how a layer is
selected, are ARCHITECTURE 15. This section is
written from three sources, in this order of authority: the
theory (the reduction of the Dirac equation to the Pauli form,
as outlined in Zhong, Xu & Ching 1990 and repeated in Alsharef
2024 -- see `references.md`), the engine the correction
attaches to (16.11 is the inventory of that seam), and the
implementation that predates this chain (16.12 sorts it into
what is kept, repaired and replaced).*

*Status of the mathematics: the mass-velocity integral has
been confirmed numerically (16.3). Every other relation below
was derived on paper against conventions read from the source
and has not been confirmed by a run. 16.13 lists the checks
that do that. The programmer's rulings on the choices this
section had to make are marked where they occur and collected
in 16.15.*

### 16.1 What Is Computed

In heavy atoms the electrons near the nucleus move fast enough
that the Schroedinger equation misplaces their energies by
amounts that matter for chemistry and spectroscopy. The exact
treatment is the four-component Dirac equation. Expanding it
to first order in 1/c^2, and discarding the one term that
couples the two spin directions (the spin-orbit term), leaves
the ordinary Hamiltonian plus two corrections. In Hartree
atomic units (hbar = m = e = 1, c = 1/alpha, with alpha the
fine-structure constant) the one-electron Hamiltonian for
spin direction s is:

```
H_s = -(1/2) del^2 + V_s  -  (alpha^2/8) del^4
                           +  (alpha^2/8) del^2 V_s
```

`V_s` is the potential ENERGY of an electron of spin s: the
attraction to the nuclei, the repulsion from all the electrons,
and the exchange-correlation potential of that spin.

- **The mass-velocity term**, `-(alpha^2/8) del^4`, is the next
  term in the expansion of the relativistic kinetic energy
  `sqrt(m^2 c^4 + p^2 c^2)`. It always lowers the energy, and
  lowers it most for states with large momentum near a nucleus.
- **The Darwin term**, `+(alpha^2/8) del^2 V_s`, corrects for
  the fact that a relativistic electron samples the potential
  over a small neighbourhood rather than at a point. It is a
  function of position, not an operator on the wave function,
  so it acts as an addition to the potential. Its largest part
  sits at each nucleus, is positive, and is felt only by states
  that are nonzero there (s-like states).

The two corrections have opposite signs and comparable size
for s-like states, so an error in either one is not a small
error in the total. For a hydrogen-like 1s state they are
`-(5/8) Z^4 alpha^2` and `+(1/2) Z^4 alpha^2` Hartree: at
Z = 82 about -1505 and +1204, a net -301.

Both terms are independent of the direction of the spin, which
is why this level of theory is called scalar relativistic: the
calculation keeps the one-component (or, spin-polarized,
two-independent-component) form that the rest of Imago uses.

### 16.2 Conventions Taken From the Engine

Each was read from the source at the place named.

**The fine-structure constant** is stored scaled by 1000
(`fineStructure = 7.2973525693`, `constants.f90:50`). The
prefactor `alpha^2/8` is therefore
`(fineStructure * 0.001)**2 / 8`. It has one home, the named
constant `pauliPrefactor` in `constants.f90`, which the
mass-velocity kernel and the Darwin module both use. One
written-out copy is left on purpose, in the numerical
reference routines of the generator `osrecurintgnum.py`: a
reference is worth more when its numbers are written
independently of the thing it checks.

**The potential is a sum of site-centred Gaussians.** Each
potential type owns a list of exponents `a_j`, a geometric
series from a minimum to a maximum read from the potential
database (`potTypes.f90:160-166`), and the potential energy is
`sum_j C_j exp(-a_j r^2)` about every site of that type, plus
the nuclear attraction, which is handled separately. The
coefficient array is `potCoeffs(potDim, spin)`. In a
spin-polarized run **column 1 is the spin-up potential and
column 2 the spin-down potential**, each complete in itself
(`potentialUpdate.F90:1388`; the up-spin band-energy sum at
`valeCharge.F90:1082` pairs `potCoeffs(:,1)` with the up-spin
density).

**Densities are stored as total and difference, not up and
down.** `potRho(potDim, spin)` holds, for each potential
Gaussian j, the integral of that Gaussian against the valence
density: column 1 for the total (up + down) density and column
2 for the difference (up - down) (`valeCharge.F90:1002`). The
energy traces `kineticEnergyTrace(spin)` and
`massVelocityTrace(spin)` follow the same total-and-difference
layout.

**The fitted density** is `generalRho(potDim, 6+spin)`
(`potentialUpdate.F90:381-388`): column 1 the total (core plus
valence) coefficients, column 2 valence, column 3 core, column
8 the spin difference. The coefficients multiply the same
Gaussians as the potential and represent electron NUMBER
density: their dot product with `intgConsts` is the electron
count (`potentialUpdate.F90:303`).

**The exchange-correlation potential** is
`exchCorrPot(potDim, 2+spin)`: columns 1 to `spin` are the
potential of each spin direction in the same Gaussian
representation (`potentialUpdate.F90:1388`); the remaining
columns are energy densities.

**The core is frozen and non-relativistic.** Core orbitals are
removed from the secular equation by orthogonalization, and
their density is read from file every iteration
(`potentialUpdate.F90:321`). See 16.9.

### 16.3 The Mass-Velocity Term

The matrix of `del^4` between two atomic Gaussian orbitals is a
two-centre integral of the same family as the overlap and the
kinetic energy. It is computed by `massVel2CIntg`
(`gaussIntegrals.f90`), which is generated by
`osrecurintgana.py` from the Obara-Saika recurrence relations.
The routine returns `+(alpha^2/8) <A| del^4 |B>`; the minus
sign of the Hamiltonian is applied where the integral is
accumulated (`integrals.F90:1813`, `:4116`).

This kernel is KEPT. Its arithmetic is unchanged; the only
edit is that its prefactor is taken from the named constant of
16.2. It was checked for this section
against an independent calculation: by two integrations by
parts `<A|del^4|B> = <del^2 A|del^2 B>`, and the Laplacian of
a solid harmonic of degree l times a Gaussian is that same
function times `4 a^2 r^2 - 2 a (2 l + 3)`. A Gauss-Hermite
quadrature of that product agreed with the kernel to 1 part in
10^15 for all 256 pairs of s, p, d and f functions at a general
two-site geometry, the matrix was symmetric under exchange of
the two centres to the same precision, and each of the sixteen
angular-momentum branches of the routine reproduced the
corresponding block. 16.13 makes that check a standing test.

One case needs a second form of the reference. When one
exponent is very large and the other small (1e6 with 0.2), the
factor `4 a^2 r^2 - 2 a (2 l + 3)` is a difference of two
large numbers and the reference, not the kernel, loses digits.
Moving the whole operator onto the function with the smaller
exponent, by two more integrations by parts, gives a reference
that keeps its precision; against it the kernel is right to
1 part in 10^15 in that case too. PSEUDOCODE 42.4 states both
forms.

The dissertation derives the same integral differently, as a
weighted sum of ordinary overlap integrals of raised and
lowered angular order (its Eq. 2.40). That formulation is not
what Imago runs and is not carried forward.

The valence-valence matrix is orthogonalized to the core by
the same routine that treats the kinetic energy and is stored
once per k-point in `atomMVOverlap`. The secular equation adds
it to the Hamiltonian with unit weight, and the valence
density is traced against it to give the mass-velocity energy.
None of that changes.

### 16.4 The Darwin Term, Stated Once

The potential energy is separated into three parts,

```
V_s = V_nuc + V_Coul + V_xc,s
```

and the Laplacian is taken of each. For a nucleus of charge Z
at the origin, an electron number density rho, and atomic
units:

```
del^2 V_nuc   = del^2 (-Z/r)  = +4 pi Z delta(r)
del^2 V_Coul                  = -4 pi rho(r)
del^2 V_xc,s                  =  (no closed form)
```

so the Darwin addition to the potential of spin s is

```
D_s(r) = (alpha^2/8) * [ 4 pi Z delta(r)  -  4 pi rho(r)
                         +  del^2 V_xc,s(r) ]
```

Three points about this statement are load-bearing, because
each has been got wrong in a source this section draws on.

1. **The sign is plus, and it multiplies the potential
   energy.** Zhong Eq. 3 writes the term as
   `-(e hbar^2 / 8 m^2 c^2) del.del phi` in terms of the scalar
   potential phi. The potential energy of an electron is
   `-e phi`, which turns the minus into a plus. Zhong then
   switches to the potential energy (Eqs. 12-13) without
   saying so, and Eq. 15 keeps the minus while also writing
   `-Z/r`; as printed, `-del.del(-Z/r) = 4 pi Z delta(r)` is
   false (the left side is `-4 pi Z delta(r)`). The physical
   conclusion drawn there -- a positive shift for s electrons
   -- is right. Dissertation Eq. 2.43 applies the minus to the
   potential energy throughout. **Neither equation is to be
   followed literally.**
2. **The operator is the Laplacian.** Both sources say "second
   derivative". For a function of r alone the Laplacian is
   `d^2/dr^2 + (2/r) d/dr`; for one Gaussian `C exp(-a r^2)` it
   is `2 C a (2 a r^2 - 3) exp(-a r^2)`, where the radial
   second derivative alone gives `(2 a r^2 - 1)`.
3. **rho is the TOTAL electron density** -- core plus valence,
   both spin directions. The electrostatic potential an
   electron feels does not depend on its own spin.

The relative sizes guide how much care each part deserves. For
a hydrogen-like 1s pair with local exchange, the expectation
values stand in the ratio

```
nuclear : Coulomb : exchange  =  1 : -1/(4 Z) : about +0.12/Z
```

(a paper estimate made for this section, not a measurement).
At Z = 82 the electron-electron parts are a few tenths of a
percent of the nuclear part; at Z = 8 they are a few percent of
a correction that is itself negligible.

### 16.5 The Darwin Term in the Potential's Representation

The Darwin addition is expressed as a correction
`darwinPot(potDim, spin)` to the potential coefficients, so
that no new integrals over the basis functions are needed: the
three-centre potential integrals the SCF cycle already holds
carry it into the Hamiltonian. Because the Laplacian is linear
and the potential is a sum over sites, the correction is
computed once per potential type from that type's own
coefficients.

The arithmetic for one potential type lives in the module
`O_Darwin` (ARCHITECTURE 15.2), and the names below are the
ones its code and tests use.

**Coulomb part -- exact in the representation.** The fitted
total density is `sum_j rho_j exp(-a_j r^2)` in the same
Gaussians, so its Darwin correction is `-(alpha^2/8) * 4 pi`
times its coefficients. It is built as two pieces, because
the energy counts them differently (16.7):

```
darwinCore(j) = -(alpha^2/8) * 4 pi * generalRho(j,3)   (core)
darwinVale(j) = -(alpha^2/8) * 4 pi * generalRho(j,2)   (valence)
```

Their sum is the correction from the total density,
`generalRho(j,1)`, and is the same for both spin directions.
No fit and no grid are involved.

**Nuclear part -- a narrow Gaussian standing in for the delta
function.** *(Ruled by the programmer, 2026-11-29: keep the
stand-in and measure its error; 16.15.)*
The delta function is replaced by the sharpest Gaussian the
potential type owns, normalized to unit volume:

```
darwinNuc(j) = (alpha^2/8) * 4 pi Z * (a_max/pi)^(3/2)
               for the j with the largest exponent,
               zero for every other j
```

This is not exact, and the size of the error is known in
closed form. Between two s-type primitive Gaussians of
exponents a and b on the same site, the stand-in gives
`(a_max/(a_max + a + b))^(3/2)` where the delta function gives
1. For lead the potential's largest exponent is 1.0e8 and the
basis's is 5.0e7 (`share/atomicPDB/pb/pot1`,
`share/atomicBDB/pb/contract1_pb`), so for the tightest
primitives the stand-in is far from sharp. What matters is the
contracted orbital, whose density near the nucleus varies on
the scale 1/Z; a paper estimate puts the shortfall near 2 % of
the nuclear Darwin term for lead and larger for elements whose
potential stops at a smaller exponent. 16.13 check 3 measures
it per element instead of estimating it.

The exact alternative is to add `Z * phi_i(R) * phi_j(R)` for
every nucleus R to the Hamiltonian directly. That needs a new
integral stage, a new dataset, a new term in the secular
assembly and a new energy trace. The stand-in is kept, check 3
of 16.13 measures it, and the exact form is opened only if
that measurement says the error matters.

**Exchange-correlation part.** *(Route (a) below, with the
safeguard that follows it; 16.15.)* The Laplacian of
`sum_j C_j exp(-a_j r^2)` is
`sum_j 2 C_j a_j (2 a_j r^2 - 3) exp(-a_j r^2)`, which is not
a sum of the same Gaussians, so it must be projected back onto
them. Three routes were considered:

- *(a) Project analytically.* Choose the coefficients d that
  minimize the volume integral of the squared difference. All
  the integrals are one-centre and closed-form:

  ```
  S_ij = (pi / (a_i + a_j))^(3/2)
  L_ij = -6 a_i a_j / (a_i + a_j) * S_ij
  S d  = L C        darwinExch(:,s) = (alpha^2/8) * d
  ```

  with C the exchange-correlation coefficients of spin s for
  this type. There is no grid and no tunable range. Near the
  nucleus the fitted potential carries small unphysical
  oscillations that two derivatives magnify; why they do not
  mislead this route is argued below. The elements of S span
  many orders of magnitude, as in every Gaussian overlap
  matrix of the potential representation, but the engine's
  existing `solveDPOSVX` rescales the matrix before factoring
  it, and after that rescaling its condition number is modest
  (near 2e7 for lead's 42 exponents, measured). The solver's
  failure code is tested.
- *(b) Evaluate on a radial grid and fit* -- what the code
  does today. It needs a grid chosen to step over the
  oscillations, an extrapolation to r = 0, and a fit whose
  weights are an accident of the grid spacing. See 16.12 for
  why this is not kept.
- *(c) Omit the part.* By the estimate in 16.4 this leaves an
  error of about 0.15 % of the nuclear Darwin term at Z = 82,
  smaller than the stand-in error above.

Route (a) is taken, for every potential type and without
condition (the ruling is recorded further down in this
subsection).

**Why the oscillations near the nucleus do not mislead route
(a).** The concern is real: close to the nucleus the Laplacian
of the fitted potential swings through values that are
artifacts of the fit, orders of magnitude larger than the true
Laplacian, and a fit that chases those swings would be worse
than no correction. Route (a) cannot chase them, for a reason
that is exact and not a matter of weighting. The equations
`S d = L C` say, row by row, that for each potential Gaussian
`g_i` the projected correction and the Laplacian of the fit
have the same integral against `g_i`. Two integrations by
parts move the Laplacian from the potential onto the Gaussian:

```
integral of g_i * del^2 V_fit  =  integral of V_fit * del^2 g_i
```

The right-hand side contains the fitted potential ITSELF, never
its derivatives. The oscillations are small in the potential
(that is what makes it a good fit) and large only after
differentiation, so they enter the equations at their small
size. The quantity the Hamiltonian needs is of the same kind
-- the integral of the correction against a product of two
orbitals -- so it is the integrals, not the point values, that
have to be right.

**Evidence** (an experiment made for this section, and kept
as a standing test: 16.13 check 5, `test_darwin.py`). Lead's
numerical atomic density from the basis database gave a local
exchange potential on the atomic radial mesh; that potential
was fitted with lead's 42 potential Gaussians; and the
integral of `exp(-b r^2)` against the Laplacian was formed
three ways for b from 0.3 to 1e7:

- from the numerical potential by the integration by parts
  above, which differentiates nothing and serves as the truth;
- from route (a), in ordinary double precision;
- from route (b), the grid and fit of the existing code, given
  the correct sign and the correct Laplacian.

The point values of the Laplacian of the fit near the nucleus
were of order 1e9 to 1e10 where the true values are of order
1e7, so the oscillations were present in full. Route (a)
agreed with the truth to better than 0.6 % at every b. Route
(b) disagreed by factors from -40 to -180000. The limits of
the experiment: one element, exchange without correlation, an
isolated atom, a fit made by this experiment and not by the
engine's own fitting stage, and s-like test functions only.

**A second element, and a limit the first one hid.** When the
module was coded, its test repeated the experiment for oxygen,
whose potential has 16 Gaussians with neighbouring exponents a
factor of 2.7 apart, where lead has 42 a factor of 1.6 apart.
For oxygen:

- for b up to about 100, the projected correction was within
  5 to 8 % of the truth, and so was the Laplacian of the fit
  before any projection;
- for b above about 2000, the Laplacian of the fit itself was
  wrong by factors of two to ten, of either sign, and the
  projection with it. The true values there are a thousand
  times smaller than at small b.

The projection is therefore not what limits the accuracy. The
fitted potential is: with so few Gaussians it does not follow
the true potential near the nucleus closely enough for the
integration by parts to give the right answer against a
narrow test function, whatever is done afterward. The
safeguard built into the routine (described at the end of this
subsection) distinguished the two elements unprompted: it
returned 0.017 for lead and 0.21 for oxygen.

How much this matters is a separate question from whether the
test passes. The exchange-correlation part is a small fraction
of the Darwin term (for oxygen, against the nuclear part's
integral at the same b: about 9 % at b = 0.3, 0.5 % at b = 660,
0.02 % at b = 18000), and the Darwin term of a light element
is itself negligible.

**The ruling, and the record that goes with it.** *(Ruled by
the programmer, 2026-11-29; 16.15.)* The exchange-correlation
part is kept for every potential type, whatever its number of
Gaussians, and the safeguard number is reported so that a
doubtful type can be seen. The part is NOT made conditional on
that number. In return, the limit is written down here in
enough detail that a problem traced to it can be recognized,
and so that the same numbers can guide an improvement of the
potential's form.

Measured with the coded module, for the local exchange
potential of the isolated atom fitted with the element's own
potential Gaussians (the test of PSEUDOCODE 42.10):

| Element | Gaussians | Ratio | Safeguard | Error |
| --- | --- | --- | --- | --- |
| Pb | 42 | 1.64 | 0.017 | 0.00009 |
| O | 16 | 2.72 | 0.21 | 0.007 |
| C | 16 | 2.80 | 0.31 | 0.029 |
| H | 6 | 5.49 | 0.53 | 0.083 |

"Ratio" is the ratio of neighbouring exponents in the
element's potential, "Safeguard" is the number the routine
reports, and "Error" is the largest error as a fraction of the
nuclear part. That last column is the quantity that matters to
a calculation: the largest difference, over test exponents b
from 0.3 to 1e6, between the projected exchange-correlation
integral and the true one, divided by the integral of the
nuclear part of the Darwin term at the same b. It says how
large a mistake in the
whole Darwin term the exchange-correlation part can be
responsible for. For lead it is a hundredth of a percent. For
hydrogen it is 8 %, of a Darwin term that for hydrogen is of
the order of a hundred-thousandth of a Hartree.

Reading the table:

- **The error follows the spacing of the exponents.** Lead's
  are a factor of 1.6 apart; the light elements' are 2.7 to
  5.5 apart. The safeguard number rises with the spacing and
  ranks the four elements in the same order as the true error
  does, which is the evidence that it is a usable warning.
- **The heavy elements, where the correction matters, are the
  ones whose potentials are fine enough.** That is a property
  of the present potential database, not a law: a heavy
  element given a coarse potential would lose it.
- **The error is in the fitted potential, not in what is done
  with it.** No improvement to the projection can remove it.

**If a result is suspected of suffering from this.** The
places to look, in order:

1. The line `Darwin exch-corr projection mismatch` in the
   output of every iteration, and with `detail` the value for
   each potential type. Values of a few hundredths are what a
   fine potential gives; values of a few tenths mark a type
   whose exchange-correlation Darwin part is not accurate.
2. With `detail`, the Darwin energy split into its four parts.
   The exchange-correlation part should be small beside the
   nuclear part. If it is not, this limit is the first suspect.
3. The test `test_darwin.py`, run with its printed output
   shown, tabulates for an element the true integral, the
   integral from the fit alone and the integral from the
   projection at every test exponent. It shows at which
   distances from the nucleus the fit stops being good enough.

**As a guide to improving the potential's form.** The same
table is a measure of the potential representation itself,
independent of relativity: it tests whether the fitted
potential is accurate near the nucleus in the sense that
matters for an integral, which the ordinary look of the fit
does not reveal. Two directions follow from it. More
Gaussians, more closely spaced, for the light elements: the
table suggests a ratio near 1.6 is enough and a ratio near 2.7
is not. Or a fitting criterion that asks for accuracy against
narrow test functions as well as broad ones. Either would be
judged by rerunning the test and watching the last two columns
fall. The oxygen case of the test is written to FAIL LOUDLY if
it ever starts to pass, so that such an improvement cannot go
unnoticed (PSEUDOCODE 42.10).

**Safeguard built into the routine.** For each potential type
and spin, after the solve, the routine forms the integral of
`exp(-b r^2)` against the correction two ways -- from the
projected coefficients d and from the Laplacian of the fit --
at exponents b lying midway (in the geometric sense) between
neighbouring potential exponents, where the two are not equal
by construction. Both are closed-form sums over the terms of
the type. The largest relative disagreement over all types is
reported on one line of the output every iteration, with the
type it occurred in; the value for every type is listed when
the run asks for detail (16.10). A projection that had been
pulled toward the oscillating region at the expense of the
rest of space would show there. The number is reported, not
acted on (VISION
Principle 16); what size of disagreement is acceptable is set
after it has been seen on real systems.

One limit of the representation is known from the same
experiment: for test functions broader than the broadest
potential Gaussian the projection is poor (the volume integral
of the projected correction, which should vanish, did not).
Orbital products that broad do not occur, because the basis
exponents have a floor of the same order as the potential's;
the safeguard exponents therefore stay inside the range of the
type's own exponents.

**Total.**

```
darwinPot(:,s) = darwinNuc(:) + darwinCore(:) + darwinVale(:)
               + darwinExch(:,s)
```

### 16.6 Spin Polarization

Each spin direction receives the complete nuclear part and the
complete Coulomb part, computed from the total density. Only
the exchange-correlation part differs between the two, and it
is computed from that direction's own potential:
`exchCorrPot(:,1)` for spin up and `exchCorrPot(:,2)` for spin
down.

Nothing is halved. The total-and-difference layout of the
density arrays (16.2) invites a factor of one half when a
per-spin quantity is assembled; here no per-spin density is
needed at all, because the electrostatic potential is the same
for both directions.

A consequence that 16.13 uses as a check: a spin-polarized run
whose spin difference is zero must reproduce the unpolarized
run exactly.

### 16.7 Total Energy

The total energy the engine reports is the valence energy in
the presence of the frozen core: kinetic plus electrostatic
plus exchange-correlation. A relativistic run adds two terms:

```
E_total = E_kin + E_MV + E_Darwin + E_es + E_xc
E_MV     = massVelocityTrace(1)
```

The Darwin energy is the valence density integrated against
the Darwin correction, with each part counted by the rule the
electrostatic energy already follows (16.15): a part of the
potential that the valence electrons did not produce is
counted in full; a part they produced themselves is counted by
half, because summing over the electrons that feel it visits
every pair twice.

| Part of the Darwin correction | Produced by | Counted |
| --- | --- | --- |
| nuclear | the fixed nuclei | in full |
| Coulomb, core density | the frozen core | in full |
| Coulomb, valence density | the valence electrons | by half |
| exchange-correlation | (see below) | in full |

With `pf = alpha^2/8`, and `rho(j) = potRho(j,1)` the total
valence density integrated against potential Gaussian j:

```
E_Darwin = sum over terms j of rho(j) * [ darwinNuc(j)
               + darwinCore(j)                           (core)
               + darwinVale(j) / 2 ]                     (valence)
         + sum over spin s, terms j of
               darwinExch(j,s) * rho_s(j)
```

where `rho_up = (potRho(:,1) + potRho(:,2))/2` and
`rho_down = (potRho(:,1) - potRho(:,2))/2`, or simply
`potRho(:,1)` in an unpolarized run. No new integral is
needed and the cost is a few sums over the potential terms:
`potRho` already holds the valence density integrated against
each potential Gaussian.

**Why `potRho` and not the fitted density.** Two descriptions
of the valence density exist in `makeSCFPot`: `potRho`, the
integrals of the true valence density (the one built from the
wave functions) against each potential Gaussian, and
`generalRho(:,2)`, the coefficients of a fit to it. The
Hamiltonian meets the Darwin correction through exactly the
integrals that `potRho` holds, so `potRho` gives the true
expectation value of the correction, which is what a
first-order energy is. The fitted density is used only where
the density is the SOURCE of the correction (the two Coulomb
pieces of 16.5). `potRho` must therefore be kept until the
Darwin energy has been formed (16.11).

**The exchange-correlation part has no rule that is right.**
The exchange-correlation energy proper is not a potential
times a density; it has its own formula, and the Darwin
correction built from the exchange-correlation potential
inherits no energy formula from it. The potential times the
density is used as the estimate, by the programmer's ruling,
because it is the natural first-order expression and costs
nothing. The consequence is that the total energy and the
potential are an exactly matched pair in every Darwin part
except this one (16.14).

The Darwin energy is reported on its own line beside the
mass-velocity energy in the main output and as its own column
in the per-iteration energy file, since the two nearly cancel
and neither is interpretable alone.

### 16.8 Selecting a Relativistic Calculation

The engine decides from the exchange-correlation code alone:
`xc_code.dat` carries a `Rel` column, and `rel` is set from
the row whose code matches `XC_CODE` (`potential.f90:413-431`).
Each non-relativistic functional has a relativistic partner
row. The partner uses the SAME exchange-correlation functional
(`potentialUpdate.F90:1020-1102`): the `Rel` column switches
on the two terms of 16.1 and nothing else.

If no row of the table matches `XC_CODE`, the engine is to
stop with a message naming the code and the file. Today the
loop ends without setting `rel`, the spin count or the
gradient flag, and the run continues with whatever those
variables happened to hold.

`makeinput.py -rel` is to select the partner row of whatever
functional is otherwise chosen, by looking it up in
`xc_code.dat` (same functional, same spin, same gradient
flag, `Rel = 1`), and to stop with a message if there is none.
Today the option sets a value that nothing reads. The lookup,
not arithmetic on the code number, is the rule: the table is
data and may grow.

"Same functional" cannot be read from the table as it stands.
The name column does not identify the functional: codes 152
and 352 are the same functional under two different names. The
table therefore gains a sixth column, `Family`, a short word
that is identical on the rows of one functional (for example
`wigner` on rows 100 and 300). The engine's reader takes the
first five fields of each row and is unaffected by a sixth.
`imago.py` finds a row by testing whether the code appears
anywhere in the line; it is to compare the code field exactly,
so that no added column can be mistaken for a code.

This is the mechanism for the repair only. ARCHITECTURE 15.3
records the direction: the relativistic layer becomes an input
of its own, separate from the exchange-correlation code. Inside
the engine, routines test `rel` and never the code number, so
that change will not reach the routines this section governs.

### 16.9 What Is Not Relativistic

A reader must not take "relativistic" to mean more than it
does. With `rel = 1`:

- **The core is non-relativistic and frozen.** The core
  orbitals and the core density come from the atomic program,
  whose own relativistic branch is unfinished and is switched
  off in the database (`RELATIVISTIC_FLAG 0`). The contraction
  of the core that relativity causes, and the weaker screening
  of the nucleus that the valence electrons would then feel,
  are absent.
- **The basis functions are non-relativistic** atomic orbitals.
  The valence states can respond to the two corrections only
  as far as the chosen basis (minimal, full or extended) lets
  them.
- **The exchange-correlation functional is unchanged.**
- **Spin-orbit coupling is absent.**
- **Forces omit the mass-velocity term** (`forces.F90:652`).
  Forces from a relativistic run are not to be trusted until
  that is designed.

### 16.10 Diagnostic Output

All of it goes to the main output file, through the engine's
existing verbosity control (ARCHITECTURE 12). No new file is
written: a new file would have to be carried out of the
scratch directory by `imago.py`, and nothing here is large
enough to need that.

- **Always, once, at input:** one line stating the
  relativistic layer of the run (ARCHITECTURE 15.5).
- **Always, every iteration:** the mass-velocity energy, the
  Darwin energy, and the one-line safeguard result of 16.5.
- **On request for `detail`, every iteration:** the Darwin
  energy split into its four parts (nuclear, core Coulomb,
  valence Coulomb, exchange-correlation), and the safeguard
  value for every potential type. `detail` is the category for
  how a reported number is assembled from its parts, which is
  what this is.
- **On request for `trace`, every iteration:** for every
  potential type, the four parts of the Darwin correction
  (nuclear, core Coulomb, valence Coulomb,
  exchange-correlation), their sum, and the potential being
  corrected, each evaluated at a short fixed list of radii.
  This is the view to use when an element is run for the first
  time, and is long.

### 16.11 Seam Inventory

Every quantity the correction consumes or produces, with where
it comes from, who allocates it, who loads it, and when.

Line numbers without a file name are in `potentialUpdate.F90`,
inside `makeSCFPot`.

- **`rel`.** Module `O_Potential`. Set once at input from
  `xc_code.dat` (`potential.f90:413-431`).
- **`atomMVOverlap` datasets.** The HDF5 group is created
  unconditionally (`hdf5SCFIntg.F90:221`). The datasets are
  filled by `gaussOverlapMV` during setup, before the SCF
  cycle, and only when `rel == 1` (`imago.F90:417`).
- **Mass velocity in the Hamiltonian.** Added with unit weight
  by `assembleSecularSCF` (`secularEqn.F90:580`), on root only,
  every iteration and every k-point.
- **`massVelocityTrace(spin)`.** Module `O_ValeCharge`.
  Allocated at `valeCharge.F90:442`, filled at `:977` every
  iteration, released at the end of `makeSCFPot`.
- **`potRho(potDim,spin)`.** Module `O_ValeCharge`. Allocated
  at `valeCharge.F90:429`, filled at `:1002` every iteration
  before `makeSCFPot` runs, in total-and-difference layout.
  **Released by `makeSCFPot` at `:221`, near its start**,
  directly after being copied into `generalRho(:,1)` and
  `(:,3)` as the right-hand side of the density fit; that copy
  is then overwritten by the fit's solution (`:240`). So as
  the code stands, the projected valence density no longer
  exists anywhere when the energies are formed.
- **`generalRho(:,1)`, `(:,2)` and `(:,3)`.** Local to
  `makeSCFPot`. After the density fit and the reading of the
  core density from `coreChargeDensity_did` (`:321-334`) they
  hold the fitted coefficients of the total, the valence and
  the core density, every iteration, before the
  exchange-correlation fit.
- **Module `O_Darwin`** (`src/imago/darwin.f90`). Holds no
  data. Its routines take one potential type's exponents,
  nuclear charge and coefficients as arguments and return that
  type's correction (ARCHITECTURE 15.2).
- **`exchCorrPot(:,1:spin)`.** Local to `makeSCFPot`. Solved
  at `:1171` every iteration.
- **`potTypes(i)%alphas`, `%nucCharge`, `%numAlphas`.** Module
  `O_PotTypes`. Read at input and fixed thereafter.
- **`darwinPot(potDim,spin)`.** Local to `makeSCFPot`.
  Allocated at `:822`, built after `:1171`, consumed at
  `:1392`, released at `:1407`.
- **The output potential `yl0`.** Formed at `:1388-1393` as
  electrostatic plus exchange-correlation plus Darwin, every
  iteration, before mixing.
- **`potCoeffs`.** Module `O_Potential`. Mixed at `:1667` and
  written to the potential file. It carries the Darwin
  correction from the first mixed iteration on.
- **The total energy.** Formed at `:1246-1267`, printed at
  `:1830-1845`. The header of the per-iteration energy file
  (unit 14) is written at `imago.F90:666`.

Consequences of the seam, none of them a matter of taste:

- **The Darwin correction must be built inside `makeSCFPot`,
  between the exchange-correlation solve and the formation of
  `yl0`.** That is the only place where the fitted density, the
  exchange-correlation coefficients and the output potential
  exist together.
- **The Darwin energy must be formed in the same routine,
  and the release of `potRho` must move to after it.** The
  release is moved from the start of `makeSCFPot` to its end,
  beside the release of the energy traces. That changes no
  result: nothing between the two places allocates `potRho`,
  and the next iteration allocates it afresh. The array is
  one number per potential term and spin, so holding it
  longer costs nothing. The energy is formed from `darwinPot`
  and its parts, not from `potCoeffs`: the mixed coefficients
  blend several iterations.
- **The post-SCF programs need no change.** They read the
  converged `potCoeffs`, which already contain the Darwin
  correction, and `gaussOverlapHamPSCF` recomputes the
  mass-velocity matrix itself (`integrals.F90:4113`).
- **A stored potential from a relativistic run contains the
  Darwin correction.** Used to start a non-relativistic run it
  is a slightly wrong starting guess and nothing worse, since
  the first output potential is rebuilt from the density. The
  initial-potential database (DESIGN 5) does not record which
  kind of run produced an entry; that is noted in 16.14.
- **`imago.py` reads the line `TOTAL ENERGY`** from the SCF
  output to form core-excitation energies as a difference of
  two runs (`imago.py:2525`). The label and its position at the
  end of the line must not change. In a relativistic run the
  energy on that line includes the Darwin energy (16.7).
- **The per-iteration energy file gains a column.** Nothing in
  `src/scripts/` parses its columns (PSEUDOCODE 42.2).

The interface of `solveDPOSVX`, the interface of the verbosity
module, and the restart path of the mass-velocity integral
stage are inventoried in PSEUDOCODE 42.2.

### 16.12 Disposition of the Existing Implementation

**Kept unchanged.** `massVel2CIntg` and its generator (their
arithmetic; the prefactor alone is renamed, below);
`gaussOverlapMV`; the secular assembly; the mass-velocity
trace; the selection of `rel` from `xc_code.dat`; the nuclear
stand-in Gaussian (by the ruling in 16.15); the Coulomb part
for the unpolarized case.

**Repaired.**

- `potentialUpdate.F90:4424-4432` -- the spin-polarized case
  halves the nuclear part and the core density and uses only
  the same-spin valence density. Each spin is to receive the
  full nuclear part and the total density (16.6).
- `potentialUpdate.F90:4300` -- spin down uses the spin-up
  exchange-correlation coefficients. Each spin is to use its
  own (16.6).
- `potentialUpdate.F90:4299-4302` -- the exchange-correlation
  part has the opposite sign to the other two and uses the
  radial second derivative. It is to carry the plus sign and
  the Laplacian (16.4).
- `potentialUpdate.F90:1257` -- the total energy omits the
  Darwin energy (16.7).
- `potentialUpdate.F90:1332-1337` -- on the first iteration the
  two remembered output potentials that the mixing scheme
  starts from are formed without the Darwin correction, while
  the current one (`:1388-1393`) includes it. The mixing then
  sees, as a change between iterations, a difference that is
  only the Darwin correction appearing. All three are to
  include it.
- `secularEqn.F90:581-583` -- a comment describes a factor of
  -1.0 that the call does not pass. It is to state where the
  sign is applied (16.3).
- `potentialUpdate.F90:4092` and `:4244` -- the citation gives
  the page as 1054552. It is 10545.
- `makeinput.py -rel` -- sets a value nothing reads, and its
  help text says the engine cannot do the calculation (16.8).
- `potential.f90:413-431` -- an `XC_CODE` with no row in
  `xc_code.dat` leaves `rel`, the spin count and the gradient
  flag unset and the run continues. It is to stop (16.8).
- `potentialUpdate.F90:221` -- `potRho` is released before the
  energies are formed. The release moves to the end of the
  routine (16.11).

**Replaced.**

- *The grid evaluation and fit of the exchange-correlation
  part* (`gaussFit`, `gaussCalc`, and the grid in
  `darwinCorrectionOnePotType`) by the analytic projection of
  16.5, by the ruling in 16.15. The grid does not do what its
  own description says: the comment and the dissertation both
  place the first evaluated point beyond the region of
  oscillation, near 0.01 Bohr, but the second grid point is at
  2.0e-4 Bohr and 32 of the 300 points lie inside that region.
  The fit's normal equations for lead's 42 exponents have a
  condition number near 2e22, and the failure code of the
  solver is not examined. In the experiment of 16.5 this route
  missed the true integrals by factors of tens to hundreds of
  thousands even with the sign and the operator corrected.
- *The plotting scaffold* (`pot4Plot` and the writes to unit
  22, which is never opened and so leaves a file `fort.22`
  holding only the last potential type) by the requested
  diagnostic of 16.10.
- *The written-out copies of the prefactor* in the kernel, in
  its generator and in the old Darwin routine by one named
  constant (16.2). The copy in the numerical reference
  routines of `osrecurintgnum.py` stays, as an independently
  written number.

### 16.13 Known-Answer Checks

No relativistic result is to be reported as physics until
these pass.

1. **Mass-velocity kernel against quadrature** -- the check of
   16.3, kept as a standing test: all 256 pairs at a general
   geometry, the same-site case, exchange symmetry, each
   angular-momentum branch, and a very narrow function with a
   broad one, which is compared with the second form of the
   reference (16.3).
2. **Polarized equals unpolarized at zero spin difference.**
   One non-magnetic crystal run with an unpolarized
   relativistic functional and with its polarized partner, the
   initial spin splitting set to zero: eigenvalues, both
   relativistic energies and the total energy must agree to
   convergence. This is the check that the present
   spin-polarized branch fails.
3. **The stand-in for the delta function, measured.** For each
   element exercised, compare the stand-in's matrix element
   between the contracted valence s orbitals with the exact
   value, the product of the orbital values at the nucleus.
   Both are closed-form from the basis coefficients. The
   result is a number per element and is reported, not judged
   by the code (VISION Principle 16).
4. **Coulomb part against a closed form.** For a density of
   one Gaussian the Darwin coefficient is known exactly;
   likewise the sign: adding valence charge at a site must
   lower the Darwin potential there.
5. **Exchange-correlation projection against the potential
   itself.** Two parts. First, the sign and the operator: a
   potential of one Gaussian with exponent a and positive
   coefficient has a Laplacian that is negative at the origin,
   and the integral of `exp(-b r^2)` against it is
   `-6 a b / (a + b) * (pi / (a + b))^(3/2)` times the
   coefficient; the projection must reproduce that for b
   inside the range of the potential exponents. Second, the
   experiment of 16.5 made a standing test: a numerical
   exchange potential from the atomic database is fitted,
   projected, and compared with the integral of the numerical
   potential against the Laplacian of `exp(-b r^2)`, which
   differentiates nothing. For lead, whose potential is fine,
   the projection must agree with the truth to 2 %. For
   oxygen, whose potential is coarse, it is known not to
   (16.5), and the test records that as an expected failure
   that turns into an error if it ever passes. For four
   elements the error is also measured as a fraction of the
   nuclear part of the Darwin term and held to the values
   tabulated in 16.5, as a guard against its getting worse.
   The same comparison run through a grid evaluation and fit
   is kept beside these as the control that shows the test can
   fail.
6. **Band-energy cross-check.** The engine already prints the
   sum of occupied eigenvalues beside the same quantity
   rebuilt from traces (`valeCharge.F90:1062-1108`). With the
   Darwin correction inside `potCoeffs` the two must continue
   to agree in a relativistic run.
7. **Published comparison.** The scalar-relativistic bands of
   Ni, Nb, Ce and ferromagnetic Fe against Zhong 1990 and
   against an independent scalar-relativistic calculation. The
   dissertation's Ce result moved the lowest band at Gamma from
   -2.2 to -3.3 eV where Zhong shows about -2.5 to -5 eV; that
   disagreement is open and this check is where it is
   revisited. Agreement here is a judgment for the programmer.
8. **Dependence on the basis.** The same crystal with the
   minimal, full and extended basis, relativistic and not. The
   non-relativistic differences set the scale; a relativistic
   shift that grows without settling as the basis is enlarged
   is the signature of the limit recorded in 16.14.

### 16.14 Known Limits and Alternatives Not Taken

**The Pauli form is used variationally.** The operator
`-del^4` has no lower bound: given freedom to put weight on
ever-tighter functions, a variational calculation would lower
the energy without limit. Imago's contracted atomic basis
does not offer that freedom, which is why the scheme works,
but it means the relativistic shift depends on the basis in a
way the non-relativistic energy does not. Check 8 measures
this. Regular approximations to the Dirac equation (the
zeroth-order regular approximation, Douglas-Kroll-Hess) are
bounded and do not have the problem. Replacing the Pauli
scheme with one of them was considered and deferred by the
programmer's ruling of 2026-11-29: repair the existing scheme
first. A replacement would be a new section, not an edit to
this one.

**The reference atom is non-relativistic** (16.9). A
relativistic core and basis would be the larger physical
improvement for heavy elements and belong to the atomic
program's own chain.

**The exchange-correlation part of the Darwin energy is an
estimate** (16.7). In that one part the total energy and the
potential are not an exactly matched pair, so the
self-consistent cycle settles very slightly away from the
minimum of the reported energy. By the estimate of 16.4 the
part is about 0.15 % of the nuclear Darwin term for lead.

**The exchange-correlation part of the Darwin term is only as
good as the fitted potential near the nucleus** (16.5, "A
second element"). For potential types with few, widely spaced
Gaussians it is inaccurate, by an amount that 16.5 tabulates
and that the output reports for every run. It is kept
regardless, by ruling. This is the first place to look if a
relativistic result for a light element, or for a heavy
element given a coarse potential, is in doubt.

**The exact delta function was not taken** (16.5), by the
programmer's ruling of 2026-11-29. The narrow Gaussian is
kept because it needs no new integral stage; check 3 of 16.13
reports its error for each element, and that number is what
would reopen the question.

**Forces** (16.9).

**Provenance of stored potentials** (16.11): nothing records
whether a stored potential includes a Darwin correction.

**Analytic three-centre evaluation of the whole Darwin term**,
which Zhong mentions as possible, was not taken: it needs new
integral kernels for Gaussians multiplied by r^2, and the
representation in 16.5 reuses the integrals the engine has.

### 16.15 Decisions

**Ruled, 2026-11-29.**

- **The exchange-correlation part for potential types with
  few Gaussians** (16.5, "A second element"). For a coarse
  potential, such as oxygen's, the fitted potential cannot
  carry the Laplacian accurately. The part is kept for every
  type all the same, and the safeguard number is reported. The
  two alternatives considered and not taken were to keep the
  part only for types whose safeguard number is small, and to
  leave it out for every type. The condition attached to the
  ruling is that the limit be documented well enough to be
  found if it ever causes trouble and to guide an improvement
  of the potential's form; 16.5 carries that record.

- **Exchange-correlation part of the Darwin term** (16.5).
  The closed-form projection, route (a), is used. The
  programmer's concern, that a fit of the Laplacian would be
  drawn toward the oscillations near the nucleus, is answered
  by the argument, the experiment and the built-in safeguard
  written into 16.5.

- **Darwin energy** (16.7). The part of the Coulomb Darwin
  correction that the valence electrons produce is counted by
  half. The exchange-correlation part is counted as potential
  times density, on the condition, which holds, that it is not
  costly to compute.

- **Scope.** The Pauli scheme is repaired first; replacing it
  with a regular approximation is deferred (16.14).
- **Nuclear part** (16.5). The narrow-Gaussian stand-in for
  the delta function is kept and its error is measured (16.13
  check 3). The exact contact term is not added now.
- **Earlier results.** This is fresh work; results computed
  before the repair are not tracked or flagged.
- **Standing in the chain.** Relativistic corrections are
  VISION Goal 9, a set of layers the user chooses among, and
  ARCHITECTURE 15 places them. This section is the scalar
  layer.
