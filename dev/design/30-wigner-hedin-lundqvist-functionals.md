## 30. Wigner and Hedin-Lundqvist in the Functional Module

*Drafted 2026-12-25 for the programmer's review, on his ruling of
that day that no functional is to be coded twice (ARCHITECTURE
18.8). Coded the same day by PSEUDOCODE 55; the results of the
checks are written into 30.9. Not installed. Parent: ARCHITECTURE
18. Carries out TODO R38 for two functionals and TODO R40.*

### 30.1 The Problem

Two formulas exist twice. The engine evaluates Wigner's functional
and Hedin and Lundqvist's in four routines of `potentialUpdate.F90`;
`atomRSCF` evaluates the same two in `src/atomicBasis/atomXC.f90`.
The aim of the atomic programs is an atom and a solid held to one
functional (VISION Goal 9), and two codings can only be held
together by a test that someone remembers to read.

They do not agree today. Reading both, and evaluating both over
r_s from 0.01 to 100 on 2026-12-25:

- **Wigner.** The engine's coding has three constants rounded, and
  its energy and potential are smaller in size than the unrounded
  form by 0.08% to 0.14% (30.4).
- **Hedin-Lundqvist.** The formula is the same. The engine writes
  one third as `0.33333333` with no kind, which Fortran reads in
  single precision, and the two differ by up to 1.6 parts in ten
  million.

There is a third coding, in `atomSCF` (`exchCorrSubs.f90`), which
made every shipped atomic potential and basis with its code 1,
Wigner. Its correlation is -0.88 / (r_s + 7.8) Rydberg, which is
the unrounded form. So the engine is the one of the three that
stands apart, and moving it onto the unrounded form brings it
toward the atoms its basis sets came from, not away from them.
(`atomSCF`'s exchange was not compared; `atomSCF` is not changed.)

### 30.2 The Formulas

Hartree atomic units. rho is the density of all the electrons and
r_s = (3 / (4 pi rho))^(1/3). The exchange of both is that of the
uniform electron gas with equal spin populations, already in the
module as `exchangeUnpol` (DESIGN 29.3):

    e_x = -(3/4) (3/pi)^(1/3) rho^(1/3)        v_x = (4/3) e_x

Every potential below is the derivative of rho e with respect to
rho, which in terms of r_s is e - (r_s / 3) de/dr_s.

**Wigner** (Wigner 1934, in the form long used with this method;
the constants were not compared with the paper, TODO R46):

    e_c = -0.44 / (r_s + 7.8)
    v_c = -0.44 (4 r_s / 3 + 7.8) / (r_s + 7.8)^2

**Hedin-Lundqvist** (Hedin and Lundqvist 1971; likewise not
compared with the paper), with x = r_s / 21:

    e_c = -0.0225 [ (1 + x^3) ln(1 + 1/x) + x/2 - x^2 - 1/3 ]
    v_c = -0.0225 ln(1 + 1/x)

0.0225 Hartree is the 0.045 Rydberg of the paper and of the
engine's routine.

These are the formulas of DESIGN 28.8, which stated them for
`atomRSCF`. They are stated here because this is now the section
the one coding answers to; 28.8 is amended to point here.

**Neither has a form for unequal spin populations.** The formula of
von Barth and Hedin is the one that carries Hedin and Lundqvist's to
that case, and it is a separate functional of the engine (codes 151
and 351) that this section does not touch.

### 30.3 The Routines

Two public routines of `O_XCFunctionals`, `wigner` and
`hedinLundqvist`, each to the contract of ARCHITECTURE 18.2:

    name (totalRho, spinDiffRho, exchCorrEnergy, potUp, potDown)

- **The text is that of `atomXC.f90`,** moved and not rewritten. It
  was written to this contract from the formulas above, and it is
  the coding the tests of `atomRSCF` have run against since it was
  written. The constants (0.44 and 7.8; 0.0225 and 21) become named
  parameters of the module, as those of Ceperley-Alder are.
- **`spinDiffRho` is not used,** and `potUp` and `potDown` are
  returned equal (ARCHITECTURE 18.8). The comment of each routine
  says so in those words.
- **A density below `smallThresh`** (10^-8) returns three zeros, as
  `ceperleyAlder` does and as the engine's Hedin-Lundqvist routines
  do today. For Wigner this is a change to the engine (30.4).
- **Precision.** Every constant carries the double-precision kind,
  and one third is formed as a quotient. The note on the loss of
  digits in the bracket of Hedin and Lundqvist's energy at very low
  density goes with the routine; it is in the comment of
  `atomXC.f90` now.

### 30.4 The Size of the Change in the Engine

New less old, as a fraction of the size of the old, and in Hartree
for Wigner. The table was first made from the formulas; check 2 of
30.9 then made it from the compiled routines
(`jobs/claude/r38/old_vs_new/`, 2026-12-25), and every figure below
came out the same:

| r_s | Wigner energy | Wigner potential | Wigner energy, Hartree |
| --- | --- | --- | --- |
| 0.01 | -7.6e-4 | -7.6e-4 | -3.5e-2 |
| 0.1 | -7.7e-4 | -7.7e-4 | -3.6e-3 |
| 1 | -8.7e-4 | -8.5e-4 | -4.4e-4 |
| 2 | -9.5e-4 | -9.2e-4 | -2.6e-4 |
| 5 | -1.1e-3 | -1.1e-3 | -1.4e-4 |
| 10 | -1.2e-3 | -1.2e-3 | -8.5e-5 |
| 100 | -1.4e-3 | -1.4e-3 | -1.2e-5 |

The sign says that the unrounded form binds more. Where the three
rounded constants are:

- 0.738 for (3/4)(3/pi)^(1/3) = 0.738559 in the exchange energy;
- 0.984 for (3/pi)^(1/3) = 0.984745 in the exchange potential;
- a correlation that is 0.2% smaller in size than
  -0.44 / (r_s + 7.8).

**For Hedin-Lundqvist** the fraction lies between -1.5e-7 and
+1.6e-7 over the same range, for the energy and for the potential.

**A second change for Wigner, at very low density.** The engine's
`wignerXC` has no test on the density: it returns a potential of
-4.1e-3 Hartree at rho = 10^-8 and -8.9e-4 at 10^-10. The module's
routine returns zero below 10^-8, as every other functional of the
module does and as the engine's own Hedin-Lundqvist and (formerly)
Ceperley-Alder routines do. So the Wigner potential at points of
the mesh where the density is below 10^-8 goes from a few
thousandths of a Hartree to zero. Such points lie far from every
atom (in the empty part of a cell that holds a molecule or a
surface); there is almost no charge there to feel the potential,
and the energy they carry is below 10^-8 x 3e-3 for each unit of
volume. It is nevertheless a change, the fit of the potential sees
it, and it is one of the questions of 30.10.

**Every result computed with codes 100 or 300 is affected.** Code
100 is the default of `makeinput.py`. That includes the total
energies behind any comparison made so far, the entries of the
guidance dataspace and of the potential database harvested under
those codes, and any stored number a test compares with. Energy
differences between structures computed with one coding are
affected far less than the totals, since the change is a nearly
uniform factor; nothing is to be compared across the change. What
is to be recomputed, and when, is the programmer's to say.

### 30.5 What Changes in the Engine

- `wignerXC`, `wignerXCEnergy`, `hedinLundqvistXC` and
  `hedinLundqvistXCEnergy` are deleted from `potentialUpdate.F90`,
  with the comment above the first that names the second coding.
  Nothing is left under those names (ARCHITECTURE 18.4).
- In `makeSCFPot`, the branch for codes 100 and 300 calls `wigner`
  at the total density with a spin difference of zero, and a second
  time at the core density with zero, and packs the potential, the
  energy and the core energy into the three places they occupy
  today. The branch for codes 102 and 302 does the same with
  `hedinLundqvist`.
- Nothing else in `makeSCFPot` changes: not the loop, not the
  arrays, not the fit, not the other functionals.

### 30.6 What Changes in `atomRSCF`

- `wigner` and `hedinLundqvist` and their constants are deleted
  from `atomXC.f90`. `evaluateXC` takes them from `O_XCFunctionals`,
  as it takes `ceperleyAlder`.
- `O_AtomXC` keeps `evaluateXC`, `isKnownFunctional`,
  `isReferenceOnly`, the four names, and `voskoWilkNusair` with its
  constants. Its head comment loses the part on duplicated code.
- No number that `atomRSCF` computes changes: the routines it calls
  have the text they had.

### 30.7 What This Section Does Not Do

- It does not move von Barth-Hedin or `pbe`, retire `oldEXCORR`, or
  bring the functional of Vosko, Wilk and Nusair into the engine
  (R38, R44, R45). They are not coded twice.
- It does not put a routine that chooses by name into the module or
  change the engine's chain of tests on `xcCode` (ARCHITECTURE 18.4,
  18.8).
- It does not examine the other single-precision constants that R40
  mentions in routines that stay (`vonBarthHedin`, `oldEXCORR`,
  `pbe96`).
- It does not change `atomSCF`.
- It does not begin the division of `makeSCFPot` (R43).

### 30.8 Seam Inventory

Read in `potentialUpdate.F90` on 2026-12-25. The seam is the one of
DESIGN 29.8, which was read again against the source that day and
holds as written; what follows is what is particular to these two
branches. Every quantity is local to `makeSCFPot`.

**What the new routines consume.**

- **The total density at a point, `exchCorrRho(1,j)`,** and **the
  core density, `exchCorrRhoCore(1,j)`:** allocated before the loop
  over sites, loaded inside it for every point of the site before
  the branch on `xcCode`, set to zero where they come out negative
  (29.8). The two branches read nothing else.
- **A spin difference of zero,** written as a constant at the call.
  `exchCorrRhoSpin` is not read by either branch, today or after.
- **`smallThresh` and `pi`,** parameters of `O_Constants`, and
  **`exchangeUnpol`,** a routine of the module itself.

**What the new routines produce.** With the old routines,
`answer(1)` was the potential and `answer(2)` the energy at the
total density, received as `currentExchCorrPot(1:2)`, and the
energy at the core density was received as `currentExchCorrPot(3)`.
After:

- **potUp** of the first call goes to `currentExchCorrPot(1)`;
- **exchCorrEnergy** of the first call to `currentExchCorrPot(2)`;
- **exchCorrEnergy** of the second call, at the core density, to
  `currentExchCorrPot(3)`;
- **potDown** of the first call, and both potentials of the second,
  go to `unusedPotDown` and `unusedPotUp`, two locals of
  `makeSCFPot` that the Ceperley-Alder branches already use for
  this.

The accumulation over k = 1 to 3 into `exchCorrPot(:,k)` that
follows each pair of calls is unchanged. This is the packing of the
branch for codes 101 and 301 exactly.

**A run with spin polarization and one of these codes.** The rows
of `xc_code.dat` for 100, 102, 300 and 302 have no spin
polarization. If `spin == 2` reaches these branches all the same,
`exchCorrPot` has four columns and the branch fills three, today
and after. That is not examined here and is not changed.

**Who else calls the four old routines.** Nobody: a search of
`src/` on 2026-12-25 finds the names in `potentialUpdate.F90`, in
the comments of `atomXC.f90` and in `src/tests/test_atom_rscf.py`,
which holds a transcription of the two formulas and not a call.

**Who calls the two routines of `atomXC.f90`.** `evaluateXC` in the
same file, and `atomXCTest.f90`, which reaches them by name through
`use O_AtomXC`. Both are in `src/atomicBasis/`.

**The build.** Nothing is added. `xcFunctionals.f90` is already in
the source lists of the engine (real and complex), of
`xcFunctionalTest`, of `atomRSCF` and of `atomXCTest`, ahead of the
files that use it.

### 30.9 Checks

Each is a test that the code could fail. Checks 1, 2 and 5 are
judged by files of `src/tests/`; checks 3 and 4 are runs under
`jobs/claude/r38/`.

1. **The potential is the derivative of the energy,** for both
   functionals in the module, over r_s from 0.01 to 100, from the
   routine's own energies. This is the test `atomRSCF` has for them
   now; it moves with them.
2. **The old routines against the new, before anything is
   deleted.** A program under `jobs/claude/r38/` that holds copies
   of the four old routines beside the module, over r_s from 0.01
   to 100 and at densities of 10^-8, 10^-9 and 10^-10. The
   differences are to be those of 30.4: for Wigner 0.07% to 0.15%
   with the new the larger in size, for Hedin-Lundqvist below
   2e-7, and for Wigner below the threshold the old values against
   zero. The core-density routines are to equal the energy of the
   two-result routines exactly. A difference this section does not
   predict stops the work until it is understood. The table of 30.4
   is replaced by the one this check prints.
   *Run 2026-12-25, `jobs/claude/r38/old_vs_new/`, with copies of
   the four routines compiled beside the module. Over 400 values of
   r_s from 0.01 to 100: Wigner energy -0.076% to -0.141%, Wigner
   potential -0.076% to -0.140% (new less old, so the new is the
   larger in size); Hedin-Lundqvist energy -1.5e-7 to +1.6e-7,
   potential -1.2e-7 to +1.6e-7. Each core-density routine returns
   the energy of its two-result routine exactly. Below the
   threshold the old Wigner returns a potential of -4.1e-3, -1.9e-3
   and -8.9e-4 Hartree at the three densities, and the new returns
   zero; both codings of Hedin-Lundqvist return zero. All as
   predicted.*
3. **The engine before and after,** on one small crystal with codes
   100 and 102, run with the installed engine and then with the
   overlay. For 102 the total energy is to move by less than one
   part in a million of the exchange-correlation energy. For 100
   the exchange-correlation energy is to grow in size by 0.07% to
   0.15%, and the run is to converge in about as many cycles as
   before.
   *Run 2026-12-25, cubic KNbO3 (5 atoms, `-kpd 200`, 8 seconds a
   run), `jobs/claude/r38/knbo3_before/` and `knbo3_after/`, both
   engines built serially in `jobs/claude/r38/cmake_build` from the
   source before and after the change. In Hartree:*

   | code | | exchange-correlation | total | cycles |
   | --- | --- | --- | --- | --- |
   | 100 | before | -23.23633 | -103.49884107 | 14 |
   | 100 | after | -23.25745 | -103.51851635 | 14 |
   | 102 | before | -23.83396 | -104.04384720 | 14 |
   | 102 | after | -23.83396 | -104.04384647 | 14 |

   *For Wigner the exchange-correlation energy grew in size by
   0.091% and the total fell by 0.0197 Hartree. For
   Hedin-Lundqvist the total moved by 7.3e-7 Hartree, 3e-8 of the
   exchange-correlation energy. Both as required. The effect of
   the low-density cut-off on Wigner is inside the first figure and
   was not separated from that of the constants; this dense crystal
   has few points, if any, below the cut-off, so it says little
   about a cell with empty space in it.*
4. **`atomRSCF` is unchanged.** Silicon with `wigner` and with
   `hedin-lundqvist`, before and after: the record's energies agree
   to the last figure written, or the difference is explained.
   *Run 2026-12-25, `jobs/claude/r38/atom_before/` and
   `atom_after/`, with each of the three equations: the record and
   the potential file of all six runs are the same byte for byte.*
5. **The full test suite,** with the two tests that compare with a
   transcription of the engine's routines removed (their job ends
   with the routines; check 2 is their last run), and any stored
   number that was computed with code 100 found and reported and
   not quietly replaced.
   *Run 2026-12-25 against the overlay `jobs/claude/r38/bin`: 2021
   passed, 1 expected failure, 1 failed. The failure is
   `test_element_data.py::TestLJPairCoeffs::test_silicon_coeffs`
   (a Lennard-Jones coefficient, 0.402 where 0.03 is expected); it
   fails the same way with the installed programs and touches
   nothing of this section. No test held a stored number computed
   with code 100: none changed its result.*

### 30.10 For the Programmer's Ruling

*Items 1 and 2 RULED 2026-12-25, as proposed ("Agreed on the
cut-off and unrounded Wigner"). Item 3 is open.*

1. **The low-density threshold for Wigner in the engine** (30.4).
   Proposed: the module's routine returns zero below 10^-8 like
   every other functional in the module, and check 3 measures what
   that does. The alternative is a Wigner routine with no
   threshold, which would then be the only functional of the module
   without one.
2. **The move of the engine onto unrounded Wigner is made in this
   same step,** and not as a separate one as R40 foresaw. One
   coding cannot hold both sets of constants, and `atomRSCF` and
   `atomSCF` both have the unrounded correlation.
3. **What is recomputed** after codes 100 and 300 change (30.4) is
   not decided here.

### 30.11 Sources

- E. Wigner, "On the Interaction of Electrons in Metals", Phys.
  Rev. 46, 1002 (1934). The constants 0.44 and 7.8 are those of the
  form in use in this code and in `atomSCF`; they were not compared
  with the paper (TODO R46).
- L. Hedin and B. I. Lundqvist, "Explicit local exchange-correlation
  potentials", J. Phys. C: Solid State Phys. 4, 2064 (1971). Not
  compared with the paper either (TODO R46).
- U. von Barth and L. Hedin, "A local exchange-correlation
  potential for the spin polarized case: I", J. Phys. C: Solid
  State Phys. 5, 1629 (1972), named in 30.2 only.
- The numbers of 30.1 and 30.4 were computed on 2026-12-25 from the
  transcription of the engine's two routines in
  `src/tests/test_atom_rscf.py` and from the formulas of 30.2.
