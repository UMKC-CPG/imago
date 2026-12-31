## 42. The Force on the Atoms: the Plain Case

**Status: drafted 2026-12-29; its four points for ruling were
decided 2026-12-30 (42.17). One part of the force is not here: the
exchange-correlation mesh term, which is DESIGN 44.** Its
PSEUDOCODE is sections 70, 71 and 73, drafted 2026-12-30;
nothing is coded.

Parent: ARCHITECTURE 20 (forces and stress), which serves VISION
Goal 10. This is step 2 of the order of work in ARCHITECTURE 20.12.
The theory was worked out in five notes, cited where they are used:

- note 1: `notes/forces-energy-hamiltonian-pair-2026-12-27.md`
- note 2: `notes/forces-integral-terms-2026-12-29.md`
- note 3: `notes/forces-fitted-charge-terms-2026-12-29.md`
- note 4: `notes/forces-core-orthogonalization-2026-12-29.md`
- note 5: `notes/forces-metals-symmetry-stress-2026-12-29.md`

Lengths are in bohr and energies in hartree throughout.

### 42.1 What "the Plain Case" Covers

The force on every atom, for one arrangement of the atoms, after
the self-consistent cycle has converged, under these conditions:

- no relativistic layer (`rel == 0`) and no Hubbard U;
- no spin polarization (`spin == 1`);
- whole occupations: every state full or empty, and no excited
  core electron;
- every k-point of the mesh solved, or a structure with no
  symmetry, so that no averaging over operations is needed;
- both builds of the engine: the one for many k-points, with
  complex matrices, and the one for the single k-point at the zone
  centre, with real ones.

A run that asks for a force outside these conditions is refused
with a message that says which condition it fails, until the
section that lifts the condition exists.

**The k-point condition is an order of work, not an open
question.** The engine normally solves only the k-points of the
irreducible wedge. Forces made from those alone are wrong atom by
atom and are put right by averaging over the symmetry operations
with the atom table of `buildAtomPerm` (ruled 2026-12-29; note 5,
section 2; ARCHITECTURE 20.3, stage 6). That averaging is the
first thing added after the plain case passes its tests
(ARCHITECTURE 20.12, step 5). It is left out here only so that the
first comparison with a finite difference has nothing in it but
the terms themselves. No force is ever obtained by computing it on
one atom and copying it to its symmetry partners.

**Spin polarization is left out but built for** (ruled
2026-12-30). Nothing in the plain case may make it hard to add.
In practice:

- every array of the force stage that would differ between the
  two spin directions carries a spin index from the first version,
  of extent one: the density matrices `P'`, `W'`, `P`, `Wtilde`
  and their forms by pair and cell (42.6, 42.7), the potential
  `vhat` (42.4), and the variable that the cycle hands over
  (42.12);
- every loop over them is written as a loop over spin directions;
- the engine's convention for a spin-polarized run is kept in
  view: its density matrices and fitted charges are held as the
  sum and the difference of the two directions, and the potential
  as one list of coefficients for each direction.

What a spin-polarized force will add, so that the plain case
leaves room for it: in term 4 each direction's density matrix
meets that direction's potential; the fit of the spin difference
has an electron-count correction of its own, so 42.4 is repeated
for it; and the exchange-correlation term (DESIGN 44) depends on
both densities. Terms 1, 2, 3, 5 in its electrostatic use, and 6
see only the sum of the two directions.

Left for later sections, in the order of ARCHITECTURE 20.12: the
electron-count question (42.4, task F1), symmetry-reduced k-points,
thermal smearing, spin polarization, the path through `imago.py`,
and the stress. The loop of 42.8 is written so that the stress can
be added to it without changing its shape.

The section is written for any number of processes: every loop
that carries cost adds into a small set of numbers for each atom,
and those are summed over processes at the end (ARCHITECTURE 20.6).
What each process must be given before the loop starts is in 42.7,
which also records that the first coded version runs on the root
process alone, to verify correctness, and that the dealing must
follow soon after.

### 42.2 Notation

- `tau_a`: the position of atom a. `F_a`: the force on it, minus
  the derivative of the energy with respect to `tau_a`.
- Basis functions are numbered over all atoms, core and valence
  alike. A block of a matrix "for the pair (i, j)" has rows for the
  functions of atom i and columns for those of atom j.
- `P'`, `W'`: the density matrix and the energy-weighted density
  matrix in the engine's orthogonalized valence functions, at one
  k-point. `P`, `W`: the same over all basis functions (42.6).
- `O`: the overlap of the core functions with the valence
  functions at one k-point (`coreValeOL`).
- Potential Gaussians ("terms") are numbered 1 to `potDim`, type
  by type. A term stands for the sum of one Gaussian over every
  site of its type.
- `S`: the overlap matrix of the terms (`potAlphaOverlap`).
  `n`: the integral of each term over the cell (`intgConsts`).
- `A_i`: the matrix of term i between basis functions (the
  three-centre overlap integrals of the setup).
- `rho`: the valence charge against each term, `rho_i = Tr(P A_i)`
  (`potRho`). `q`: the fitted valence charge coefficients after
  the electron-count correction (`charges%valence`).
- `v`: the coefficients of the potential that the converged
  iteration produced from its own charge (`outputPot`).

### 42.3 The Energy, as the Engine Computes It

From `sumElecStatEnergy` and `sumTotalEnergy` (`scfEnergy.F90`),
with `rel == 0`:

    E = Tr(P' T') + Tr(P' U') + E_fit(q; positions)
                              + E_xc(q; positions)

- `T'` is the kinetic energy matrix and `U'` the matrix of the
  attraction to the Gaussian-screened nuclei, both in the
  orthogonalized valence functions. The two traces are
  `kineticEnergyTrace` and `nucPotTrace`.
- `E_fit` is the electrostatic energy computed from fitted charges
  alone (42.10).
- `E_xc` is the exchange-correlation energy on the mesh (DESIGN
  44).

The fit (`fitValenceCharge`, `scfChargeFit.F90`) is a least-squares
fit followed by a correction that makes it hold exactly
`numElectrons` electrons:

    q0 = S^-1 rho                  (the uncorrected fit)
    u  = S^-1 n                    (the fit of a constant)
    q  = q0 + u (N - n.q0) / (n.u)

with N the number of valence electrons. The core charge is not
fitted: its coefficients are read from the setup and do not change.

### 42.4 What Is Held Fixed, and the Potential That Results

The force is the derivative of E with the eigenvectors and the
occupations held fixed. Note 1 establishes when that is the whole
derivative: when the Hamiltonian that the eigenvectors solve is the
derivative of E with respect to the density matrix. This section
first finds what that Hamiltonian is.

E depends on the density matrix through the two traces and through
q. Write `g_i` for the derivative of `E_fit + E_xc` with respect to
`q_i`. Note 1 measured that `g = S v` to a few parts in 1e5 for the
electrostatic part and a few in 1e4 for the exchange-correlation
part: the potential the engine fits is the derivative of the
energy with respect to the corrected charge. This section takes
`g = S v` as exact and carries the measured departures as known
errors (42.14).

Differentiating q through the correction, for any small change of
`rho` and of S (n does not depend on the positions):

    dE through q  =  vhat . d(rho)  -  vhat . dS . q

    vhat = v - u (n.v) / (n.u)

**`vhat` is the potential whose Hamiltonian is the derivative of
the reported energy.** It is the fitted potential less a multiple
of the fit of a constant, the multiple being the average of the
fitted potential. The derivation is four lines: `dq = (1 - u n^T /
(n.u)) dq0 + ((N - n.q0)/(n.u)) (1 - u n^T/(n.u)) du`, with
`dq0 = S^-1 (d(rho) - dS q0)` and `du = -S^-1 dS u`; contract with
g and collect.

The algebra was checked on random matrices with a quadratic energy
(`jobs/claude/force_plain_case/vhat_identity_check.py`): a finite
difference of the energy through the corrected fit gives
1.5786873143 and the expression above gives the same to ten
digits; the same expression with v in place of `vhat` gives 10.46.
That checks the derivation, not the engine: whether `g = S v` holds
in a real run is what note 1 measured.

Three consequences.

- **Every explicit term of the force uses `vhat`, not v.** With v
  the terms would be the derivative of an energy without the
  electron-count correction, which the engine does not report.
- **The two remedies of task F1 are the two answers to one
  question:** which potential builds the Hamiltonian that is
  solved. If it is built from `vhat`, the eigenvectors make E
  stationary and the force below is the whole derivative. If it is
  built from v, as today, the force below lacks one piece,

      Tr( dP' . (H'[vhat] - H'[v]) ),

  the response of the density matrix to the move, against the
  difference of the two Hamiltonians. That piece is not computable
  without the response. In the plain case the Hamiltonian is built
  from v, as it is today, and the piece is a known, measured
  shortfall of the total (42.14). The force code is the same under
  either remedy.
- **What building the Hamiltonian from `vhat` would change,** for
  task F1 to weigh. u is the fit of the constant function one, so
  `vhat` is close to v less a constant, the average of the fitted
  potential (-0.33 in water, -0.79 in silicon; note 1). Every
  eigenvalue would rise by about that much, while differences
  between eigenvalues would change only through the error of the
  fit of a constant. The shift can be avoided: a constant c times
  the overlap of the basis functions may be added to any
  Hamiltonian without changing an eigenvector, the energy or the
  force (it moves `Tr(P dH)` and `Tr(W dS)` by the same amount).
  So the Hamiltonian `H[vhat] + c S_basis` with c the average is
  equally exact and leaves the eigenvalues near where they are
  today. Converged energies change under either form, and every
  reference energy with them.
- **Convergence enters the same way.** The eigenvectors solve the
  Hamiltonian of the potential the iteration started from, which
  differs from v by the convergence of the run. The shortfall is
  of the same form and vanishes as the run converges.

### 42.5 The Terms

With the eigenvectors and occupations fixed, and `H'[vhat] = T' +
U' + sum_i vhat_i A_i'`:

    dE = Tr(P' dH'[vhat]) - Tr(W' dS')        (basis functions)
       - vhat . dS . q                         (term 5)
       + dE_fit at fixed q                     (term 6)
       + dE_xc  at fixed q                     (term 7)

`dH'` here is the change of the matrix with `vhat` held fixed. The
term with W' is what the change of the eigenvectors contributes
when the Hamiltonian they solve is `H'[vhat]` (note 2, section 4):
`W'` is the density matrix with each state also weighted by its own
eigenvalue.

Section 42.6 turns the first line into sums over all the basis
functions, where the derivative integrals live:

    Tr(P dT)                 term 1   kinetic energy
  - Tr(Wtilde dS_basis)      term 2   overlap, with term 8 folded in
  + Tr(P dU)                 term 3   screened nuclei
  + sum_i vhat_i Tr(P dA_i)  term 4   fitted potential

The force on atom a is minus the derivative of all seven lines with
respect to `tau_a`.

### 42.6 From the Engine's Functions to All Basis Functions

The engine's valence functions are `v' = v - sum_c c O(c,v)` (note
4). At each k-point, with `P'` and `W'` of dimension `valeDim`:

    P_vv = P'            P_cv = -O P'
    P_vc = -P' O^H       P_cc =  O P' O^H

and the same four blocks for W from W'. Then (note 4, section 4,
checked there on random matrices to ten digits):

    Tr(P' dH') - Tr(W' dS') = Tr(P dH) - Tr(W dS) - 2 Re Tr(G dO)

    G = P' (H_vc - O^H H_cc) - W' O^H (1 - S_cc)

`H_vc`, `H_cc` and `S_cc` are blocks of the Hamiltonian `H[vhat]`
and of the overlap between the original functions.

**The third term is folded into the weight of the second.** `dO` is
the core-valence block of `dS`, so define a Hermitian matrix
`Wtilde` equal to W except in its off-diagonal blocks:

    Wtilde_vc = W_vc + G        Wtilde_cv = W_cv + G^H

Then `Tr(W dS) + 2 Re Tr(G dO) = Tr(Wtilde dS)`, and the loop over
pairs of atoms needs no separate case for the core term: it
contracts the overlap derivative with `Wtilde` wherever it would
have used W.

For an atom with no core functions, and for a calculation with
none at all (`coreDim == 0`), the blocks with a core index are
empty and `P = P'`, `Wtilde = W'`.

**Free checks at each k-point,** printed in total:
`Tr(P' S')` summed over k-points is the number of valence
electrons, and `Tr(W' S')` is the sum of the occupied eigenvalues,
which the engine already prints.

### 42.7 The Density Matrices by Pair of Atoms and by Cell

The setup forms each matrix at k-point k from integrals between an
atom i in the home cell and an atom j displaced by a lattice
vector (`applyPhaseFactors`, `kPointLatticeOriginShift` of
`intgSaving.F90`):

    M_k(mu, nu) = sum over Lambda of
                  exp(i k.Lambda) I(mu at tau_i, nu at tau_j + Lambda)

where `Lambda` is the vector that `findLatticeVector` returns for
the pair plus a lattice vector of the list `cellDimsReal`. Only
pairs with `j >= i` are computed; the other half follows from the
matrix being Hermitian.

A trace `sum_k Tr(P_k M_k)` is therefore, pair by pair,

    sum over pairs i <= j of  f_ij  sum over Lambda of
        sum over mu in i, nu in j of
            D(mu, nu; Lambda) I(mu, nu; Lambda)

    D(mu, nu; Lambda) = Re sum_k exp(i k.Lambda) P_k(nu, mu)

    f_ij = 2 for i < j,   1 for i = j

`P_k` carries the weight of its k-point and the occupations, as
`makeValenceRho` forms it. D is real. The same holds with `Wtilde`
in place of P, giving a second real array `Dw`.

**What is held.** `P_k` and `Wtilde_k` over all basis functions for
every k-point: two arrays of the size of the matrices the integral
stages of the setup already hold (`valeVale`, `coreVale`,
`coreCore` for every k-point). For each pair and each `Lambda` the
blocks D and `Dw` are formed from them when the pair is reached,
at a cost of the number of k-points times the size of the block.
In the build for the zone centre every phase is one and `D = P`.

**For more than one process** each process needs `P_k` and
`Wtilde_k` whole, since any pair may be dealt to it. They are
formed on the root process in the plain case and sent to the
others before the loop. Forming them where the eigenvectors are
distributed is not part of the plain case; DESIGN 9.6 already
keeps a force-computing iteration whole on the root, and that is
left as it is here (task F10).

**The first coded version does not deal anything: every loop of
the force runs on the root process alone** (ruled 2026-12-30;
PSEUDOCODE 73.10, item 2). The reason is the order of work, which
puts correctness first: the terms are verified against finite
differences on systems of modest size, where the cost on one
process is small, before anything about the stage is distributed.
This is a stage of the work and not the design. The loop of 42.8
costs about what all the integral stages of the setup cost
together, so a large system would wait long for its force on one
process, and the dealing described in this subsection and in
ARCHITECTURE 20.6 must follow soon after the plain case passes
its tests, and before any large system is run. It needs a
PSEUDOCODE section of its own (task F26): during the cycle the
other processes wait in `solveServerLoop`, so dealing the force
needs a new task there as well as the sending of the two
matrices. The routines of PSEUDOCODE 71 and 73 already take a
range of sites or of pairs, so that dealing changes how they are
called and nothing inside them.

### 42.8 The Loop over Pairs of Atoms (Terms 1 to 4)

The loop has the shape of the two-centre stages of the setup
(`gaussOverlapKE` of `integrals.F90` is the model, read for this
section): pairs `i <= j` from `dealPairRange`; for each pair the
lattice vectors within range; for each of those the pairs of
primitive Gaussians within range, by the same tests on
`alphaDist`.

**The contraction is done on primitive Gaussians.** The setup
contracts each block of primitive integrals with the basis-function
coefficients (`currentBasisFns`) to reach a block between basis
functions. The force does the reverse once for each pair and
`Lambda`: it takes D and `Dw` to the primitive Gaussians,

    Dprim(a, lm_a; b, lm_b) = sum over mu, nu of
        c(a, mu) D(mu, nu) c(b, nu)

with the sum over the basis functions of each atom that have the
angular character `lm`, so that each block a derivative routine
returns is multiplied element by element with a block of `Dprim`
and summed to three numbers at once. This is what lets a
three-centre derivative be credited to the atom of its third
centre without storing anything (note 2, section 3).

**Derivatives and which atom they belong to.** A is the centre of
the first function (atom i), B of the second (atom j, displaced by
`Lambda`), C of the potential Gaussian or nucleus.

- Two-centre integrals (kinetic, overlap): one call gives the
  derivative with respect to B. The derivative with respect to A
  is minus that. So for a weight w, `F_j` loses `w dI/dB` and `F_i`
  gains it. A pair with `i = j` gives no force from these terms.
- Three-centre integrals: one call gives the derivative with
  respect to B; a second call with the two functions exchanged,
  transposed, gives it with respect to A; the derivative with
  respect to C is minus their sum (note 2, section 2; ruled
  2026-12-29). `F_i`, `F_j` and the force on the atom at C each
  lose w times their own derivative.

**For each pair of primitives,** with `w = f_ij Dprim` and
`ww = f_ij Dwprim`:

1. Term 1: `dkinetic2CIntg`, weight w.
2. Term 2: the overlap derivative, weight `-ww`. The routine is
   the separately named one of task F4, which returns plus the
   derivative with respect to B. (`momentum2CIntg` returns minus
   it.)
3. Terms 3 and 4 together, in one loop over the potential sites
   and their periodic images within range, by the tests of
   `nuclearPE` and `electronicPE`:
   - term 3: `dnuclear3CIntgCB` with the site's screened nucleus,
     weight w times the factor with which `nuclearPE` adds the
     integral to the nuclear matrix (the charge of the nucleus and
     its sign);
   - term 4: `delectron3CIntgCB` for each term of the site's
     potential type, weight w times `vhat` of that term.

**A potential site is credited to an atom.** The engine keeps
potential sites and atomic sites as two lists. The force assumes
that site number s of one list is the atom number s of the other,
and checks at the start that the two positions agree for every s,
stopping with a message if they do not.

**Which integrals are skipped.** Exactly those the setup skips, by
the same tests, so that the force differentiates the matrix
elements the energy was made from. Skipping more, where the
density matrix shows an integral cannot matter (note 2, section 5,
item 8), is an efficiency for later and is not in the plain case.

**The stress** will accumulate in this loop from the same
derivatives, each multiplied by the vector between its centres
(note 5, section 3). Not in the plain case.

### 42.9 The Core Blocks of the Hamiltonian (Before the Loop)

`G` of 42.6 needs `H_vc`, `H_cc` and `S_cc` at each k-point, for
`H[vhat]`. The setup forms such blocks for one operator at a time
and releases them (`ortho`), before any coefficient exists, so
they are formed again here (ruled 2026-12-29), in one pass over
the pairs of atoms of which at least one has core functions:

    H(mu, nu) = T + U + sum_i vhat_i A_i

for the pairs of functions of which at least one is a core
function, and the overlap for pairs of core functions, each
assembled over the lattice vectors with the phases of 42.7. The
model is `gaussOverlapHamPSCF`, which builds the whole Hamiltonian
in one pass from given coefficients. That routine has no section
of DESIGN or PSEUDOCODE of its own (it is mentioned only in the
scalar-relativistic sections), so there is nothing to check it
against, and it is not to be copied on trust. The pass is
specified from the two-centre and three-centre stages that this
section has read, and it carries a test of its own: with the
blocks it produces for all pairs, valence ones included, the
Hamiltonian in the orthogonalized functions must reproduce the
eigenvalues of the converged run when the fitted potential v is
used.

The pass is skipped when `coreDim == 0`.

**For more than one process** (ruled 2026-12-31; ARCHITECTURE
20.6) the pass is dealt among the processes by pairs of atoms,
as the loop of 42.8 is. The blocks of different pairs do not
overlap, so each process fills its own pairs' blocks in an array
that starts from zero and the arrays are added together on the
root process, which alone goes on to form G. Each process holds
the two arrays whole while it does so. Only the rows that belong
to a core function are ever read, so the arrays could be held as
`coreDim` by `allDim`; that saving is left for later (task F30).

**The printed summary** (ruled 2026-12-29). Over all k-points, of
the matrix `H_vc - O^H H_cc`, which is the Hamiltonian between an
orthogonalized valence function and a core function: its largest
element in magnitude, its root-mean-square element, and the core
function and atom at which the largest occurs. With them, the
size of term 8 on the atom that feels it most. Four lines.

### 42.10 The Loop over Pairs of Potential Sites (Terms 5 and 6)

**Term 5 belongs in this loop, not in 42.8.** S is built in
`neutralAndNuclearQPot` (`elecStat.f90`), in the same loop over
pairs of potential sites and lattice vectors that builds the
electrostatic operators. Its derivative is taken where it is made.
By the ruling that the derivative of a term lives beside the term
(ARCHITECTURE 20.5), this loop is a routine of the electrostatics
module, called by the force module with the coefficients it
needs.

**The energy.** The part of `E_fit` that depends on the positions,
from `sumElecStatEnergy` and `makeElecStatPot`:

    E_fit = 1/2 sum_i (q_tot + q_nuc)_i
                [ sum_j N(j,i) q_neut_j + sum_t R(t,i) q_res_t ]
          - sum_i q_i u_nuc(i)
          + (terms of one site, which do not depend on positions)

- `q_tot`, `q_nuc`, `q_neut`: `charges%total`, `%nuclear`,
  `%neutral`. `q_res`: `charges%residualByType`, one for each
  type.
- `N`: `nonLocalNeutQPot`. `u_nuc`: `nonLocalNucQPot`. `R`:
  `nonLocalResidualQ`.
- The last line of the energy as coded adds `nucPotTrace`, which
  is the trace with `U'` of 42.3 and is term 3. The line before it
  subtracts the fitted valence charge against the nuclei of other
  sites; that subtraction is part of term 6 and must not be
  dropped (note 3, section 2).

Each of N, `u_nuc` and S is a sum, over pairs of sites (s, t) and
lattice vectors, of a function of the distance d between site s
and the image of site t. With r the vector from the image of t to
s, the derivative of any such function f with respect to `tau_s`
is `f'(d) r / d`, and with respect to `tau_t` it is minus that. A
term with `s = t` gives no force. The three functions, for a
Gaussian of exponent a on site s and one of exponent b on site t,
with `m = a b / (a + b)`:

    Overlap (S):
      f  = (pi / (a + b))^(3/2) exp(-m d^2)
      f' = -2 m d f

    Neutral charge (N), C = pi^3 / (a^(3/2) b^(3/2)):
      f  = C [ erf(sqrt(m) d) - erf(sqrt(a) d) ] / d
      f' = C [ (2/sqrt(pi)) ( sqrt(m) exp(-m d^2)
                             - sqrt(a) exp(-a d^2) ) / d
               - ( erf(sqrt(m) d) - erf(sqrt(a) d) ) / d^2 ]

    Screened nucleus of site t (u_nuc), charge Z, exponent a_n,
    with nu = a + a_n, s = d^2 a a_n / nu, c = a d / sqrt(nu):
      f  = -Z pi^(3/2) exp(-s) erf(c) / (c nu)
      f' = -Z pi^(3/2) / nu * exp(-s) *
           [ -(2 d a a_n / nu) erf(c) / c
             + (a / sqrt(nu)) ( (2/sqrt(pi)) exp(-c^2) / c
                                - erf(c) / c^2 ) ]

**The weights,** for the Gaussian alpha of site s and beta of site
t, from the energy above:

- overlap (term 5): `-vhat_beta q_alpha`, where the first index of
  S is the term of t and the second the term of s, as the setup
  loop stores it;
- neutral charge: `1/2 (q_tot + q_nuc)_alpha q_neut_beta`;
- screened nucleus: `-q_alpha`.

**The loop visits the terms the setup loop adds, and no others.**
`neutralAndNuclearQPot` walks the pairs of Gaussians in an order
that lets it stop early (a staircase over the two lists of
exponents, with a test against `logElecThresh`). The force loop
uses the same walk and the same tests. The safest way to guarantee
that is one enumeration used by both, which is a change to the
setup routine and is for PSEUDOCODE to settle.

**The residual charge (R).** Read from `residualQ` of
`elecStat.f90` on 2026-12-30. The residual charge of a type is
carried by its broadest Gaussian alone, so for a Gaussian of
exponent a on site s and a site t whose type has broadest exponent
`b1`, the routine adds to `R(type of t, term of a)` a part summed
over lattice vectors and a part summed over the reciprocal
lattice. With

    C  = pi^3 / (a^(3/2) b1^(3/2))
    m  = a b1 / (a + b1)
    m0 = a a_min / (a + a_min)

where `a_min` is the smallest exponent of any potential Gaussian
in the system (`minPotAlpha`), and V the volume of the cell:

    Real space, for each image at distance d > 0:
      f  = C [ erf(sqrt(m) d) - erf(sqrt(m0) d) ] / d
      f' = C [ (2/sqrt(pi)) ( sqrt(m) exp(-m d^2)
                             - sqrt(m0) exp(-m0 d^2) ) / d
               - ( erf(sqrt(m) d) - erf(sqrt(m0) d) ) / d^2 ]

    Reciprocal space, with r = tau_s - tau_t:
      h  = (4 pi C / V) [ sum over G /= 0 of
                            exp(-G^2 / (4 m0)) cos(G . r) / G^2
                          - 1 / (4 a_min) ]
      dh/d(tau_s) = -(4 pi C / V) sum over G /= 0 of
                            exp(-G^2 / (4 m0)) G sin(G . r) / G^2

The derivative with respect to `tau_t` is minus that with respect
to `tau_s` in both parts. The image at `d = 0` and the constant
`1 / (4 a_min)` give no force. (Both depend on the cell and will
matter for the stress.)

The weight, from the energy above, is
`1/2 (q_tot + q_nuc)_alpha q_res_t`, with `q_res_t` the residual
of the type of site t.

Three things about the routine that the force loop must respect:

- **The reciprocal sum uses r itself, not the nearest image,** and
  the real-space sum uses the nearest image and the list of
  lattice vectors. The force loop does the same.
- **The loop over lattice vectors leaves at the first vector that
  fails its test, and this is a fault** (BUG-037 of
  `campaigns/debug.md`, found 2026-12-30 while writing this
  subsection). The list is ordered by the length of the lattice
  vector and the test is on the distance d, which is not in the
  same order, so images inside the cut-off are dropped. In quartz
  they are worth about 3e-4 in the energy; in water and silicon
  nothing. Which images are dropped changes as the atoms move, so
  the energy has jumps that no force can follow. The force is
  therefore designed for the repaired sum, in which a single image
  beyond the cut-off is skipped and every other is included. The
  repair is DESIGN 43, and the force loop walks the lattice
  vectors exactly as the repaired loop does.
- **`residualQ` releases the reciprocal lattice vectors when it
  finishes** (`cellDimsRecip`, `cellSizesRecip`). The force needs
  them again. DECIDED (2026-12-30): they are kept. `residualQ`
  no longer releases them; they are released with the rest of
  the lattice data at the end of the run.

### 42.11 The Exchange-Correlation Mesh (Term 7)

    E_xc = q_tot . S . M^-1 . b_tot  -  q_core . S . M^-1 . b_core

with M the overlap of the terms as the mesh sums it and b the mesh
sums of the energy for each electron against each term
(`sumTotalEnergy`; note 3, section 3). Term 7 is its derivative at
fixed coefficients, in two forms (ruled 2026-12-29): following the
mesh as it moves, and treating the mesh as exact.

Its design is DESIGN 44. Two things there reach into this
section. Both forms put further weights on the overlap derivative
of the pair loop of 42.10 (DESIGN 44.4, part A; DESIGN 44.6). And
the lists of coefficients those weights are made from are the
ones the cycle fits in every iteration, which 42.12 therefore
hands to the force with the charges (ruled 2026-12-30).

### 42.12 What the Cycle Hands to the Force, and When

**When the force is computed.** In `mainSCF`, after the loop over
iterations has left with `converged == 1`, and before the solve
that follows the loop. That last solve uses the mixed potential
and overwrites the eigenvectors and eigenvalues on file; the force
needs those of the last solve inside the loop, which are the ones
the energy and the fitted charge were made from (ARCHITECTURE
20.2). If the cycle stopped without converging, no force is
computed and the output says so.

**From `makeSCFPot`.** The charges and the output potential are
variables of `makeSCFPot`, released by its last step. A new step,
after the step that decides convergence and before the release,
copies what the force needs into one variable of a new derived
type of `O_SCFData`, and does so only on the converged iteration
of a run that asked for a force:

- `q_tot`, `q` (valence), `q_core`, `q_neut`, `q_res` by type,
  `q_nuc`;
- `vhat`, formed there from `outputPot`, n and S: solve `S u = n`
  and set `vhat = v - u (n.v)/(n.u)`;
- the average `(n.v)/(n.u)` itself, for the output;
- for term 7, three lists the cycle has fitted: the
  exchange-correlation energy for each electron at the total and
  at the core density, and the exchange-correlation potential
  (`exchCorr%energyTotal`, `%energyCore`, `%potential`). Step 9
  releases them today; their release moves to the last step so
  that this step can copy them (DESIGN 44.7, 44.12).

The variable belongs to `mainSCF`, which passes it to `makeSCFPot`
to fill and to the force stage to read. No module holds it, so a
second call in the same process starts clean (ARCHITECTURE 20.14,
item 3). This follows the shape that the division of `makeSCFPot`
gave that routine (ARCHITECTURE 19; DESIGN 36): a named type, a
step of its own, nothing added inside an existing step.

**From the solve.** `makeValenceRho` releases the occupations, the
eigenvalues and the eigenvector array when it finishes. The
eigenvectors and eigenvalues of every k-point remain on the SCF
file. The force stage reads the eigenvalues back, sets the
occupations with the routine the cycle uses (`populateStates`),
and reads the eigenvectors one k-point at a time (`readDataSCF`)
to form `P'` and `W'`, as `makeValenceRho` forms `P'`. In the plain
case the occupations are whole, so recomputing them cannot give a
different answer from the one the cycle used unless two levels at
the Fermi energy are degenerate; the stage checks that the number
of electrons and the sum of occupied eigenvalues it finds equal
the cycle's. The cycle keeps the first (`chargeDensityTrace`) and
only prints the second (as "Electron Sum", the trace of the
density matrix with the Hamiltonian the iteration solved), so the
step that hands over the charges forms both and hands them over
with the rest.

### 42.13 Finishing and Output

- The forces of the stages are added. In the plain case there is
  no averaging over symmetry operations.
- **The sum of the forces over all atoms** is formed for each
  stage and for the total, and printed. Each should vanish: moving
  every atom together changes nothing in any term.
- **Output for a person,** in the main output of the run: for each
  atom its number, element and the three components of the force
  in hartree per bohr; then the sum check; then the summary of
  42.9; then the average of the fitted potential `(n.v)/(n.u)`
  and the number of electrons the uncorrected fit missed, which
  together size the shortfall of 42.4.
- **Output for a program:** a plain file of fixed layout, one
  header line naming the units and the level of precision
  (ARCHITECTURE 20.7; in the plain case always the exact one, with
  the terms that are present), then one line for each atom. The
  unit number and name follow what `imago.py` already collects
  for the force job (`_manage_force_output`); to be settled in
  PSEUDOCODE against that routine.
- **The terms are also written separately** when the run is asked
  for them, because the tests of 42.14 compare term by term. The
  force is held in nine parts, each with a name that the output
  uses wherever it lists terms. They are not the terms of 42.5
  one for one, so the output gives names and never numbers:

      kinetic        term 1
      overlap        term 2, with term 8 folded in (42.6)
      nuclear        term 3
      potential      term 4
      fit-overlap    term 5
      electrostatic  term 6
      xc-overlap     term 7, form 1, part A (DESIGN 44.4)
      xc-mesh        term 7, form 1, parts B and C (DESIGN 44.4)
      xc-exact       term 7, form 2 (DESIGN 44.6)

  The total is the first eight. `xc-exact` is the alternative to
  `xc-overlap` and `xc-mesh` together and is printed beside the
  total, never added to it, until the two forms have been compared
  (DESIGN 44.1).

### 42.14 Tests

All on water (`16_water_100`, hydrogen 2 moved along x) unless
said otherwise, at the settings ruled 2026-12-29: a displacement
of 0.001, five points, energies converged to about 1e-10, the
default mesh named in the test. The reference numbers are held in
task F15.

1. **Density matrices:** the two traces of 42.6.
2. **Term 6:** against the slope of the electrostatic energy
   recomputed at fixed coefficients, which is -0.031559 for
   hydrogen 2 along x, so that term 6 gives +0.031559 to the
   force (note 3, section 2). The energy at fixed coefficients is
   smooth to 1e-13, so this comparison can be held to about 1e-8.
3. **Term 5:** against a finite difference of `vhat . S . q` with
   S taken from the displaced setups and the coefficients fixed.
4. **Terms 1 to 4:** against a finite difference of
   `Tr(P' T') + Tr(P' U') + vhat . rho - Tr(W' S')` with the
   matrices of the displaced setups and `P'`, `W'`, `vhat` fixed.
   This tests the loop, the conversion of 42.7 and the core term
   of 42.6 together. The scripts of
   `jobs/claude/force_matched_pair/` already rebuild the engine's
   arithmetic from a run's files and are extended for it.
5. **The core term by itself:** the identity of 42.6 on random
   matrices (ruled 2026-12-29), and item 4 repeated with oxygen
   moved, since only oxygen has a core function in water.
6. **The sum of the forces.**
7. **The total,** with term 7 from DESIGN 44: against the
   finite difference of the energy, +0.10641. It is expected to
   fall short by the piece of 42.4. Note 1 puts an upper estimate
   of 0.021 on the whole electron-count effect; how much of that
   is the piece left out, now that `vhat` supplies the explicit
   part, is what this comparison measures first, and is the
   starting evidence for task F1.

### 42.15 What This Section Takes from the Running Program

Read from the code on 2026-12-29 unless marked otherwise.

- **Eigenvectors, eigenvalues.** Written to the SCF file by each
  solve, in both builds (`secularEqn.F90`, the writes of
  `eigenValues_did` and `eigenVectors_did` in `secularEqnSCF`).
  Released from memory at the end of `makeValenceRho`, which calls
  `cleanUpSecularEqn`. In the build for many k-points
  `readDataSCF` reads the eigenvectors of one k-point back. In the
  build for the zone centre it does not: it assumes they are still
  in the solver's array, and its comment says that build never
  writes them during the cycle, which the code of `secularEqnSCF`
  contradicts. So in that build the force stage reads the
  eigenvectors from the file with a read of its own. The comment
  is to be corrected when that code is touched.
- **The array of eigenvalues** (`energyEigenValues` of
  `O_SecularEquation`) is what `populateStates` reads. The force
  stage allocates it, fills it from the file, and releases it when
  it has finished.
- **Occupations.** `populateStates`; its arrays are released by
  `cleanUpPopulation` at the end of `makeValenceRho`, so a further
  call finds nothing allocated. The routine also writes the
  highest occupied energy to the output and, in a calculation with
  an excited core electron, changes the count of electrons
  (`populateStandard`). The plain case therefore also excludes a
  calculation with an excited core electron; whether anything else
  in the routine is disturbed by a call outside the cycle is
  checked line by line when the PSEUDOCODE is written.
- **`coreValeOL`.** Allocated by the setup, every k-point.
  CORRECTED 2026-12-30, when the code was read again for
  PSEUDOCODE 73: `setupSCF` releases it when the integrals are
  done (`secondCleanUpIntegrals`). This entry first said it was
  left in memory, which was wrong.
- **Basis-function data for an atom** (`initializeAtomSite`),
  **lattice vectors** (`findLatticeVector`, `cellDimsReal`,
  `cellSizesReal`), **ranges** (`alphaDist`), **phases**
  (`phaseFactor`, `kPoints`): as the setup stages use them. The
  lattice vectors and the phases are held until `cleanUpSCF`.
  CORRECTED 2026-12-30: the ranges and the basis-function data
  are not; `setupSCF` releases them too (`cleanUpGaussRelations`,
  `cleanUpBasis`). DECIDED (2026-12-30; PSEUDOCODE 73.10, item
  1): in a run that asked for a force the setup keeps all three
  sets through the cycle, on the process that runs the stage,
  and the stage releases them (PSEUDOCODE 73.3).
- **The deal of pairs:** `dealPairRange`.
- **The derivative routines:** `gaussIntegrals.f90`, generated.
  Interfaces `(a1, a2, A, B, l1l2switch, result)` for two centres
  and `(a1, a2, a3, A, B, C, l1l2switch, result)` for three.
- **`potAlphaOverlap`, `intgConsts`.** S is read from file by
  `fitValenceCharge` in every iteration and held in
  `O_ElectroStatics`; n is in `O_Potential`.
- **`outputPot`.** Formed by step 9 of `makeSCFPot`
  (`formOutputPot`).
- **The charges.** Variables of `makeSCFPot`, type `scfCharges`.
- **Potential sites and types:** `potSites`, `potTypes`
  (positions, exponents, nuclear charge, `nucAlpha`,
  multiplicity).
- **The electrostatic operators** are not used by the force; their
  loop is repeated with derivatives (42.10).
- **The step of `mainSCF` after the loop** (the solve with the
  mixed potential): unchanged; the force stage is placed before
  it.

### 42.16 Alternatives Rejected

- **Storing derivative matrices and contracting afterwards,** as
  `forces.F90` did. Cannot credit a three-centre integral to its
  third centre; ruled out 2026-12-29 (note 2).
- **Using v in the explicit terms and treating the electron-count
  correction as a separate force term.** The derivation of 42.4
  shows the correction changes nothing but the potential's
  coefficients, so a separate term would be the same arithmetic
  done twice.
- **Forming `P'` and `W'` inside `makeValenceRho` on every
  iteration,** so that they are ready when the cycle converges.
  It costs a matrix product for each k-point in every iteration
  for the sake of the last one, and whether an iteration is the
  last is not known until after `makeSCFPot`.
- **A separate pass for the core term's overlap derivative.**
  Folding G into the weight (42.6) makes it unnecessary.
- **Contracting on basis functions, as the setup does.** It would
  need each three-centre derivative block carried to basis
  functions before it could be summed, for every third centre.
  Taking the density matrix to the primitives once for each pair
  is less work and is what makes the immediate contraction
  possible.

### 42.17 Open Points

For the programmer:

1. DECIDED (2026-12-30): the scope of 42.1. Spin polarization is
   left out of the plain case, and the plain case is built so that
   adding it is easy (42.1 says how).
2. DECIDED (2026-12-30): `vhat` (42.4) is the potential of every
   explicit term of the force. Which potential the Hamiltonian is
   built from stays with task F1 until it has been measured; test
   7 of 42.14 is the first measurement.
3. DECIDED (2026-12-30): the force stage is placed before the last
   solve of `mainSCF` and reads the eigenvectors back from file
   (42.12), in preference to keeping matrices from the cycle.
4. DECIDED (2026-12-30): the exchange-correlation term has its
   own section, DESIGN 44. It is written after the other work now
   changing `exchCorr.f90` has landed, and the mesh code is read
   then, not before.

Nothing remains to be decided before PSEUDOCODE. DESIGN 44 (the
exchange-correlation mesh term) had its four points ruled on
2026-12-30, and the shared mesh routines it needs are DESIGN 45.
