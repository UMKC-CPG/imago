## 38. von Barth-Hedin in the Functional Module; `oldEXCORR` Retired

*Drafted 2026-12-26 for the programmer's review, on his rulings of
that day (ARCHITECTURE 18.9). Coded 2026-12-27 by PSEUDOCODE 64;
the results of the checks are in 38.10. Not installed. Parent:
ARCHITECTURE 18. Carries out TODO
R38 for one more functional and retires another. The five things
put to him in 38.11 were ruled on 2026-12-26 and 2026-12-27; the
first, which constants the functional is to have, decides what
codes 151 and 351 compute.*

### 38.1 The Problem

Three routines of `scfExchCorrPot.F90` still evaluate a functional
inside the engine, outside the module that `atomRSCF` shares
(ARCHITECTURE 18): `vonBarthHedin` (codes 151 and 351), `oldEXCORR`
(codes 152 and 352) and `pbe96` (codes 200 and 400). This section
moves the first and removes the second. The third waits (R44).

Reading `vonBarthHedin` against the paper on 2026-12-26 found three
things:

- **The formulas are those of the paper.** The energy is equations
  5.3 to 5.6 and 5.10 to 5.11 of von Barth and Hedin, and the two
  potentials are equations 6.2 and 6.3, term for term. Everything
  is formed in Rydberg and halved at the end, so there is no
  mistake of units of the kind DESIGN 29 corrected.
- **The four constants are not those of the paper** (38.3). The
  routine computes Hedin and Lundqvist's correlation for equal spin
  populations, carried to unequal ones by von Barth and Hedin's
  formula. That is a defensible functional and the paper itself
  invites it, but it is not what the name on the row of
  `xc_code.dat` would lead a reader to expect, and no comment says
  so.
- **Several constants are in single precision:** one third typed
  as `0.33333333` in three places, and the quotients `4.0/3.0` and
  `1.0/3.0` with no kind in the weight between the two states, in
  the correlation energy and in both potentials. The results carry
  about seven and a half figures (38.5).

`oldEXCORR` is, by its own comment, meant to be the same functional
in an older coding. The two give total energies 4e-5 Hartree apart
on the iron reference run (-22.273754 with 151, -22.273712 with
152, both at the limit of 50 iterations;
`jobs/claude/makescfpot_step6/runs_6f/`).

### 38.2 The Formulas

Hartree atomic units. rho is the density of all the electrons, s
the spin difference (spin up less spin down), and

    r_s  = (3 / (4 pi rho))^(1/3)
    zeta = s / rho               the spin fraction, from -1 to 1

The paper writes x for the fraction of the electrons that are spin
up; x = (1 + zeta) / 2. zeta is used here because the module's
Ceperley-Alder routine uses it (DESIGN 29.3) and because the
formulas are then exactly those of equal spin populations when
zeta is zero.

**The two states.** As in DESIGN 29.3, exchange and correlation are
each known for the gas with equal spin populations (written Unpol)
and for the gas with every electron of one spin direction (Pol).
The paper calls them paramagnetic, P, and ferromagnetic, F.

**Exchange.** That of the uniform electron gas, in the module as
`exchangeUnpol` (DESIGN 29.3):

    e_x_Unpol = -(3/4) (3/pi)^(1/3) rho^(1/3)
    v_x_Unpol = (4/3) e_x_Unpol
    e_x_Pol   = 2^(1/3) e_x_Unpol

**Correlation of each state** (paper, equations 5.10, 5.11 and
5.13), with one strength c and one radius r for each state:

    F(z)  = (1 + z^3) ln(1 + 1/z) + z/2 - z^2 - 1/3
    e_c   = -c F(r_s / r)
    v_c   = -c ln(1 + r / r_s)

v_c is the derivative of rho e_c with respect to rho. For the
state of equal spin populations this is the formula of DESIGN
30.2, Hedin and Lundqvist's.

**Between the two states** (equations 5.3 to 5.6):

    f(zeta) = [ (1 + zeta)^(4/3) + (1 - zeta)^(4/3) - 2 ]
              / (2^(4/3) - 2)
    e_xc    = e_x_Unpol + e_c_Unpol
              + f (e_x_Pol - e_x_Unpol + e_c_Pol - e_c_Unpol)

This f is equation 5.3 of the paper written in zeta, and it is
the weight `ceperleyAlder` already uses. For exchange the
weighting is exact; for correlation it is what von Barth and Hedin
found their computed energies to follow within their accuracy.

**The potentials** (equations 6.2 and 6.3). With

    gamma = (4/3) a / (1 - a),   a = 2^(-1/3)
    nu_c  = gamma (e_c_Pol - e_c_Unpol)
    tau_c = v_c_Pol - v_c_Unpol - (4/3) (e_c_Pol - e_c_Unpol)

the potential an electron of each direction feels is

    v_up   = v_x_Unpol + v_c_Unpol
             + (v_x_Unpol + nu_c) [ (1 + zeta)^(1/3) - 1 ]
             + tau_c f
    v_down = the same with (1 - zeta) in place of (1 + zeta)

This is equation 6.2 with the terms regrouped: the paper has
(v_x + nu_c)(2x)^(1/3) + v_c - nu_c + tau_c f, and 2x is 1 + zeta.
It is written this way so that at zeta = 0, where the bracket and
f are exactly zero in floating point arithmetic, the routine
returns Hedin and Lundqvist's potential and not that potential
plus and minus nu_c.

**tau_c is kept.** The paper says it is small enough to neglect
(its table 2) and then gives the simpler form 6.4 without it. The
engine's routine keeps it, and with it the potential is exactly
the derivative of rho e_xc with respect to the density of one spin
direction, which is the property check 1 tests. Without it the
potential and the energy would not belong to each other.

**Where the formula is not to be trusted.** The paper warns twice
that the weighting is inaccurate where fewer than one electron in
ten has the minority direction (x below 0.1, which is zeta above
0.8 in size). The routine evaluates the formula there all the
same, as the engine's does; its comment carries the warning.

### 38.3 The Constants

| | c Unpol | r Unpol | c Pol | r Pol |
| --- | --- | --- | --- | --- |
| the paper (5.12) | 0.0504 | 30 | 0.0254 | 75 |
| the engine today | 0.045 | 21 | 0.0225 | 52.917 |
| Janak, Moruzzi, Williams | 0.045 | 21 | 0.0357 | 26.46 |

Strengths in Rydberg, radii in Bohr. The third row is from table 2
of MacLaren and others (1991) and is given only so that it is not
mistaken for the second.

**What the engine has.** For equal spin populations, Hedin and
Lundqvist's two constants (those of code 102). For the polarized
state, half the strength and 2^(4/3) times the radius, computed in
the routine and not typed: these are the relations 5.14 of the
paper, which hold exactly for the kind of calculation von Barth
and Hedin made and which their own four constants satisfy "within
an accuracy of 1%".

**It is a use the paper describes.** After 5.14 the authors say
that their results are easily applied with a better treatment of
the gas, by putting other energies of the two states into the
weighting formula. Hedin and Lundqvist's constants are a fit to
such a treatment: Hedin and Lundqvist chose them to reproduce the
correlation energies of Singwi and others (their paper, below
equation 3.8).

**The two rows are different functionals in practice.** The energy
for each electron, in Hartree, with each row of constants:

| r_s | zeta 0, engine | zeta 0, paper | zeta 1, engine | zeta 1, paper |
| --- | --- | --- | --- | --- |
| 1 | -0.52071 | -0.53670 | -0.61846 | -0.62810 |
| 2 | -0.27745 | -0.29130 | -0.32234 | -0.33092 |
| 4 | -0.14989 | -0.16143 | -0.17081 | -0.17827 |
| 6 | -0.10487 | -0.11499 | -0.11869 | -0.12547 |

The paper's constants bind more by 0.010 to 0.016 Hartree for each
electron with equal spin populations, which is a quarter to a
third of the correlation energy. (With the paper's constants the
formulas above give the correlation energies of the paper's table
1 to about 2%; computed 2026-12-26.)

**Proposed (38.11 item 1): the engine's constants stay.** Then
codes 151 and 351 compute what they compute today, to the
precision of 38.5; code 151 with no spin difference is code 102
exactly, which is a relation a student can use and a test can
hold; and the comment of the routine says in plain words what the
constants are and whose. A functional with the paper's own
constants would be a new row of the table and a new functional by
the steps of ARCHITECTURE 18.5, if it is wanted (TODO R57).

### 38.4 The Routine

One public routine of `O_XCFunctionals`, to the contract of
ARCHITECTURE 18.2:

    vonBarthHedin (totalRho, spinDiffRho, exchCorrEnergy,
                   potUp, potDown)

- **Written from 38.2,** not carried over from the engine: the
  engine's routine has another argument list, forms everything in
  Rydberg, and holds 140 lines of an earlier coding as comments.
  The inactive text is not carried (the rule of DESIGN 33: it is an
  earlier version of the lines beside it, and `git` keeps it).
- **The constants** of the unpolarized state are the module's
  `hedinLundqvistStrength` and `hedinLundqvistRadius`, the same
  two parameters the routine `hedinLundqvist` uses, so that the
  two cannot drift apart. The polarized state's are formed from
  them by the relations of 38.3.
- **The correlation of one state** (F, e_c and v_c for a given
  strength and radius) is one private routine of the module, called
  twice here and once by `hedinLundqvist`, whose own lines for it
  are replaced by the call. The note on the loss of digits in F at
  very low density moves to that routine.
- **The spin fraction is confined to -1 to 1,** as in
  `ceperleyAlder` and as the engine's routine confines x to 0 to 1.
- **A density below `smallThresh`** (10^-8) returns three zeros,
  as every functional of the module does. The engine's routine has
  10^-25 (38.5).
- **Precision.** Every constant carries the double-precision kind,
  and one third and four thirds are formed as quotients.
- **The comment** gives the formulas, says whose constants these
  are (38.3), carries the paper's warning about a spin fraction
  above 0.8 in size, and says why tau_c is kept.

### 38.5 The Size of the Change in the Engine

**From precision.** New less old as a fraction of the old, from a
transcription of the engine's routine with its single-precision
constants and the formulas of 38.2 (computed 2026-12-26; check 2
replaces these figures with ones from the compiled routines). Over
r_s from 0.01 to 100 and spin fractions of 0, 0.3 and 0.9:

| | largest in size |
| --- | --- |
| energy | 8e-8 |
| potential, spin up | 5e-8 |
| potential, spin down | 7e-8 |

That is the size Hedin-Lundqvist moved by (DESIGN 30.4), which
changed the total energy of cubic KNbO3 by 7e-7 Hartree.

**At very low density.** The engine's routine evaluates the
functional down to a density of 10^-25; the module's returns zero
below 10^-8. At 10^-8 the potential is a few thousandths of a
Hartree, as it was for Wigner (DESIGN 30.4), and the same reasoning
applies: such points lie in the empty part of a cell, hold almost
no charge, and the fit of the potential sees the change. This
follows the ruling already made for Wigner (DESIGN 30.10 item 1)
and was ruled again for this functional (38.11 item 3). Check 8
of 38.10 measures it. Four things about low density that this
section leaves as they are, for every functional of the module,
are recorded in TODO R58: the threshold borrows a constant meant
for geometry; a lower threshold would need the energy formula
written as a series, since as coded it loses its digits below a
density of about 10^-12; the potential steps from -0.10 eV to
zero at the surface where the density is 10^-8, and what that
does to the fit and to states that reach into empty space is not
measured; and the run in empty space owed for Wigner (DESIGN
30.10 item 3) is still owed.

**Codes 152 and 352** stop being accepted.

### 38.6 What Changes in the Engine

All in `src/imago/scfExchCorrPot.F90`, in the internal routine
`evaluateFunctionalOnMesh` and after the end of `makeExchCorrPot`:

- **The branch for codes 151 and 351** calls `vonBarthHedin` of the
  module at the total density with the spin difference, and a
  second time at the core density with a spin difference of zero,
  and packs the two potentials, the energy and the core energy into
  the four places they occupy today. It becomes the branch for
  codes 150 and 350 with another name in it.
- **The branch for codes 152 and 352 is deleted.**
- **`vonBarthHedin`, `oldEXCORR`, `g1` and `g2` are deleted** from
  the file. Nothing is left under those names (ARCHITECTURE 18.4).
  The note "THE FUNCTIONALS THAT ARE KEPT IN THIS FILE" then names
  `pbe96` and `GCOR2` alone.
- **The list of codes in the comment** of
  `evaluateFunctionalOnMesh` loses 152 and 352, which it calls
  "Unknown LSDA".
- **The `use` of `O_XCFunctionals`** in `makeExchCorrPot` gains
  `vonBarthHedin`.

Nothing else in the engine changes: not the loop, not the arrays,
not the fit, not the other branches, not `potential.f90`, which
reads the table and already refuses a code that is not in it.

### 38.7 What Changes Outside the Engine

- **`src/data/xc_code.dat`** loses the rows for 152 and 352, and
  its second line, the number of rows, goes from 14 to 12.
- **`src/tests/test_xc_code_selection.py`** holds the expected
  table, with both rows; they are removed from it, and a test is
  added that 152 and 352 are refused by `makeinput.py` and by
  `imago.xc_code_spin`.
- **`docs/_reference_manual/script_cat/makeinput.md`** has a table
  of the codes that names 352. It is corrected.
- **`xcFunctionalTest` and `test_xc_functionals.py`** gain the
  checks of 38.10 for the new routine.
- **`atomRSCF` is not changed.** Its `evaluateXC` is not given the
  new name: that program has equal spin populations only, where
  this functional is Hedin and Lundqvist's, which it already
  offers.
- **The reference set** loses `12_iron_152` and has 22 runs.

### 38.8 What This Section Does Not Do

- It does not repair or move `pbe96`, or make the one call of the
  functional. The repair is taken up now, as its own design, on
  the programmer's ruling of 2026-12-27 (ARCHITECTURE 18.9; R44),
  so that step 7 of 19.6 is held up by nothing.
- It does not add a functional with the paper's own constants
  (38.3; TODO R57).
- It does not put a routine that chooses by name into the module.
- It does not ask why the iron runs with codes 150 and 151 do not
  converge in 50 iterations (R54).
- It does not compare Wigner's constants with his paper (R46).
  Hedin and Lundqvist's two were compared with theirs (38.12).

### 38.9 Seam Inventory

Read in `src/imago/scfExchCorrPot.F90`, `src/imago/potential.f90`,
`src/scripts/makeinput.py`, `src/scripts/imago.py` and
`src/xcFunctionals.f90` on 2026-12-26.

**What the new routine consumes, at the engine's call.**

- **The total density at a point, `exchCorrRho(1,j)`,** the **spin
  difference, `exchCorrRhoSpin(1,j)`,** and **the core density,
  `exchCorrRhoCore(1,j)`:** arrays of `makeExchCorrPot`, allocated
  there before the loop over sites, filled for every point of the
  site by `formMeshDensities` before `evaluateFunctionalOnMesh` is
  called, with a density that comes out negative set to zero
  (DESIGN 29.8). These are the three the branch reads today.
- **`smallThresh` and `pi`,** parameters of `O_Constants`;
  **`exchangeUnpol`** and the two Hedin-Lundqvist parameters, of
  the module itself.

**What the new routine produces.** The old routine fills
`currentExchCorrPot(1:4)`: the potential for spin up, for spin
down, the energy at the total density, the energy at the core
density. After:

- **potUp** of the first call goes to `currentExchCorrPot(1)`;
- **potDown** of the first call to `currentExchCorrPot(2)`;
- **exchCorrEnergy** of the first call to `currentExchCorrPot(3)`;
- **exchCorrEnergy** of the second call, at the core density, to
  `currentExchCorrPot(4)`;
- **both potentials of the second call** go to `unusedPotUp` and
  `unusedPotDown`, variables of `makeExchCorrPot` that the
  Ceperley-Alder branches use for this. `evaluateFunctionalOnMesh`
  is an internal routine and declares nothing but its loop index
  (DESIGN 32), so no declaration is added.

The four accumulations into `exchCorrIntegrals%potential(:,1)`,
`%potential(:,2)`, `%energyTotal(:)` and `%energyCore(:)` that
follow are unchanged.

**One difference at the core.** The old routine returns a core
energy of zero where the core density is at or below 10^-25, and
nothing at all where the total density is. The new one tests each
call's own density against 10^-8. A point where the core density
is above 10^-8 has a total density above it too, unless the fit of
the density has made the total come out below the core there; then
the old coding and the new both give the core its energy.

**Who else calls the routines that go.** Nobody. A search of
`src/` on 2026-12-26 finds `vonBarthHedin` and `oldEXCORR` in
`scfExchCorrPot.F90` alone, and `g1` and `g2` are called by
`oldEXCORR` alone.

**Who reads `xc_code.dat`, and what each does with a code that is
not in it.**

- `potential.f90` (the engine, when it reads its input): reads the
  number of rows from the second line, then that many rows; a code
  not found stops the run with "XC_CODE ... is not in the table".
- `makeinput.py` (`-xccode`): stops with a message that names the
  table.
- `imago.py` (`xc_code_spin`, before the engine is started): stops
  with a message that names the table.

So an old deck that names 152 is refused by `imago.py` before the
engine runs, and by the engine if it is started by hand.

**The second line of the table must agree with the rows.** The
engine reads exactly that many. `test_xc_code_selection.py` already
tests the agreement.

**The build.** Nothing is added. `xcFunctionals.f90` is in the
source lists of the engine (real and complex), of `xcFunctionalTest`
and of the atomic programs, ahead of the files that use it.
`src/data/CMakeLists.txt` installs `xc_code.dat` by name and is not
changed.

**Installing.** The engine and `xc_code.dat` go together: a new
table with an old engine leaves 152 refused at input, and an old
table with a new engine would let 152 through input to a chain of
tests with no branch for it, where no potential would be made.

### 38.10 Checks

Each is a test that the code could fail, except check 8, which
is a measurement. Checks 1, 3 and 4 are judged by files of
`src/tests/`; checks 2, 5, 6 and 8 are runs under
`jobs/claude/r38_vbh/`.

1. **The potentials are the derivatives of the energy.** At r_s
   from 0.01 to 100 and spin fractions from -0.95 to 0.95, the
   change of rho e_xc when a little spin-up density is added is
   potUp, and when a little spin-down density is added is potDown,
   from the routine's own energies. (The transcription of 38.5
   passes this to ten figures.)
2. **The old routines against the new, before anything is
   deleted.** A program that holds copies of `vonBarthHedin`,
   `oldEXCORR`, `g1` and `g2` beside the module, over the same
   range and at densities of 10^-8, 10^-9 and 10^-10. For
   `vonBarthHedin` the differences are to be those of 38.5: below
   1e-7 above the threshold, and the old values against zero below
   it. For `oldEXCORR` nothing is predicted: its differences from
   the new routine are printed and written into this section as
   the record of what is being retired, and looked at for anything
   that says the new routine is wrong. A difference of the first
   kind that 38.5 does not predict stops the work.
3. **No spin difference gives Hedin-Lundqvist.** `vonBarthHedin`
   with a spin difference of zero returns the energy and the
   potentials of `hedinLundqvist` to within a few units of the
   last place, and its two potentials are equal exactly.
4. **Exchanging the directions exchanges the potentials.** A spin
   difference of -s returns the energy of +s with potUp and potDown
   exchanged, exactly.
5. **The reference runs.** The 22 runs against the baseline
   `jobs/claude/makescfpot_step5/runs_5c/`. Every run with a code
   other than 151 is to be the same byte for byte, the
   Hedin-Lundqvist runs included (their routine now calls the
   private routine of 38.4, which is to change nothing).
   `11_iron_151` is to differ, and by little: energies in each
   iteration within 1e-5 Hartree of the baseline's. (That run ends
   at 50 iterations unconverged in the baseline, so it amplifies
   small differences; if it moves by more, a converged case with
   code 151 is made and compared before and after instead.)
6. **A deck with code 152 is refused,** by `makeinput.py -xccode
   152`, by `imago.py` on a deck edited to 152, and by the engine
   started by hand on that deck, each with its message.
7. **The full test suite,** and the 80-character check on every
   file touched.
8. **What the threshold costs where there is empty space.** A
   molecule of water in a box, code 151, run with the engine as
   it is (the functional evaluated down to 10^-25) and with the
   new routine (zero below 10^-8). The total energy, the highest
   occupied and lowest empty levels, and the fitted potential's
   coefficients are compared and the differences written into
   this section. Nothing is predicted; this is the measurement
   that 38.5 says has not been made, for the one functional
   where both sides exist. It is costed before it is run.

**Results, 2026-12-27,** all under `jobs/claude/r38_vbh/`, coded by
PSEUDOCODE 64.

- *Check 1:* passed, at the forty values of r_s and spin fractions
  of 0, 0.3, 0.9 and 0.95 of both signs, to 1e-7 of the potential.
  A copy of the module with tau_c left out of the potential
  (`spoiled/`) fails this test and the test against the second
  coding, and passes the rest.
- *Check 2* (`old/compare_old_new.out`), new less old as a
  fraction of the old, largest in size over 401 values of r_s from
  0.01 to 100:

  | spin fraction | routine | energy | potUp | potDown |
  | --- | --- | --- | --- | --- |
  | 0 | `vonBarthHedin` | 8.0e-8 | 5.2e-8 | 5.2e-8 |
  | 0.3 | `vonBarthHedin` | 7.7e-8 | 5.0e-8 | 5.6e-8 |
  | 0.9 | `vonBarthHedin` | 5.7e-8 | 4.6e-8 | 7.4e-8 |
  | 0 | `oldEXCORR` | 3.5e-5 | 3.5e-5 | 3.5e-5 |
  | 0.3 | `oldEXCORR` | 3.5e-5 | 3.4e-5 | 3.6e-5 |
  | 0.9 | `oldEXCORR` | 3.3e-5 | 3.2e-5 | 4.7e-5 |

  For `vonBarthHedin` these are the figures of 38.5. One thing
  38.5 did not predict: the old routine's energy at the CORE
  density differs from the new by up to 2.0e-7, more than its
  energy at the total density does. The cause was found before
  the work went on: the old routine forms r_s for the core with
  the exponent typed as `0.33333333`, eight digits and single
  precision, where for the total density it has ten digits. It is
  the same kind of difference as the rest, from typed constants,
  and twice the size. Below the threshold the old routines return
  -4.0e-3, -1.9e-3 and -8.8e-4 Hartree for potUp at densities of
  10^-8 (where the new also evaluates), 10^-9 and 10^-10, and the
  new returns zero at the last two. `oldEXCORR` is the same
  functional as `vonBarthHedin` to 3 to 5 parts in 100,000, which
  is what its constants typed to seven to ten figures would give;
  nothing in it says the new routine is wrong.
- *Check 3:* passed; energy and potential equal those of
  `hedinLundqvist` within four units of the last place, and the
  two potentials are equal exactly.
- *Check 4:* passed, exactly.
- *Check 5* (`runs_check5/`, `rerun_check5.log`): 21 runs are the
  same byte for byte in all three data files and in the main
  output, the three Hedin-Lundqvist runs among them. `11_iron_151`
  differs: over its 50 iterations the total energy is within
  3.9e-6 Hartree of the baseline's (the limit set was 1e-5).
- *Check 6:* `makeinput.py -xccode 152` stops with "code 152 is
  not in" the table and prints the table; `imago.py` on a deck
  edited to 152 stops with "XC_CODE 152 ... is not in the table"
  before the engine is started; and the engine, reached by setting
  the script's own check aside, stops with "XC_CODE 152 is not in
  the table ... Stopping." (`check6_makeinput/`, `check6_imago/`,
  `check6_engine/`).
- *Check 7:* 2,093 tests pass; one fails
  (`test_element_data.py`, `test_silicon_coeffs`), as it did
  before this work and for a reason that has nothing to do with
  it. No line of a file touched is over 80 characters.
- *Check 8* (`water_151_before/`, `water_151_after/`; the water
  molecule in a box of 8 Angstrom of the reference set, half a
  second a run, 15 iterations each): the total energy moves from
  -17.24215816 to -17.24215855 Hartree, 3.9e-7; the highest
  occupied level by 1e-8 eV; the largest change of a coefficient
  of the fitted potential is 4.4e-7, on a coefficient of 51.8.
  **This does not isolate the threshold.** A change of 8e-8 of an
  exchange-correlation energy of a few Hartree is 3e-7 to 4e-7,
  so precision alone accounts for what is seen, and whatever the
  threshold adds in this cell is no larger than that. The
  measurement that would isolate it (the new routine with its
  threshold lowered) is part of TODO R58.

### 38.11 The Programmer's Rulings

RULED 2026-12-26 (items 1, 2, 4, 5) and 2026-12-27 (item 3).

1. **The constants** (38.3): "Keep the engine's." Hedin and
   Lundqvist's, with the polarized state by the relations 5.14,
   named as that in the comment. The paper's own four would have
   changed every result with codes 151 and 351 by about 0.01
   Hartree for each electron; they are TODO R57.
2. **The name of the row** in `xc_code.dat` stays
   `von-barth-hedin`. It names the formula for unequal spin
   populations, which is theirs. Agreed.
3. **The low-density threshold** is 10^-8 for this functional, as
   for the rest of the module: "let's do option A and make a note
   about the other issues so that we can resolve them later." The
   note is TODO R58 (38.5).
4. **tau_c is kept** (38.2). Agreed.
5. **`12_iron_152` leaves the reference set,** and the row of the
   reference manual under `docs/` is corrected in this work.
   Agreed.

### 38.12 Sources

- U. von Barth and L. Hedin, "A local exchange-correlation
  potential for the spin polarized case: I", J. Phys. C: Solid
  State Phys. 5, 1629 (1972). Read 2026-12-26. Equations 5.1 to
  5.14 (the energy, the constants and the relations between them),
  6.2 and 6.3 (the potentials), table 1 (the computed correlation
  energies), and the two warnings about x below 0.1 (after 6.5,
  and the footnote to section 8).
- J. M. MacLaren, D. P. Clougherty, M. E. McHenry and M. M.
  Donovan, "Parameterised local spin density exchange-correlation
  energies and potentials for electronic structure calculations.
  I. Zero temperature formalism", Comput. Phys. Commun. 66, 383
  (1991). Read 2026-12-26. Tables 1 and 2 (the constants of the
  several parameterisations) and section 7. Its equations 24 to 26
  print the von Barth-Hedin potentials with (1 - zeta) for spin up
  and with exchange energies in nu_c and tau_c where the original
  has (2x) and correlation energies; the original was followed.
- L. Hedin and B. I. Lundqvist, "Explicit local exchange-correlation
  potentials", J. Phys. C: Solid State Phys. 4, 2064 (1971). Read
  2026-12-26. Equations 3.7 and 3.8 are the potential and the
  energy of 38.2 for one state, in Rydberg, and the text below
  3.8 gives A = 21 and C = 0.045, chosen to reproduce the
  correlation energies of Singwi and others (1970). The module's
  two Hedin-Lundqvist constants are therefore those of the paper,
  which settles that part of TODO R46.
- The numbers of 38.3 and 38.5 were computed on 2026-12-26 from a
  transcription of the engine's routine and of the formulas of
  38.2.
