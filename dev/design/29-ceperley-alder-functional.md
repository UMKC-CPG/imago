## 29. The Ceperley-Alder Functional in the Functional Module

*Drafted 2026-12-23 for the programmer's review and revised the same
day after his rulings (29.10), which added 29.12. Nothing here is
coded. Parent: ARCHITECTURE 18. Opened by TODO R42. The code is
gated on PSEUDOCODE 53.*

### 29.1 The Problem

The engine offers the local-density functional whose correlation is
the fit of Perdew and Zunger (1981) to the electron-gas energies of
Ceperley and Alder (1980). It is selected by the codes 101 and 301
(not spin polarized) and 150 and 350 (spin polarized), and it is
coded in three routines of `potentialUpdate.F90`: `ceperleyAlderXC`,
`ceperleyAlderXCEnergy` and `ceperleyAlderSP`. Reading them on
2026-12-23 found four defects.

1. **Half of the correlation is missing, in all three routines.**
   Each computes the exchange in Rydberg, adds a correlation
   computed from Perdew and Zunger's constants, and multiplies the
   sum by one half to reach Hartree. The constants are already in
   Hartree (29.2), so the correlation is halved a second time.
2. **The fully polarized gas is given the unpolarized constant, for
   r_s of 1 and above.** `ceperleyAlderSP` uses -0.1423 in the
   correlation of both; the fully polarized value is -0.0843.
3. **One term has lost a factor of r_s.** Where `ceperleyAlderSP`
   evaluates the energy at the density of the core electrons, for
   r_s below 1, it has `CP*lnrs` where every other branch of all
   three routines has `CP*rs*lnrs`.
4. **The two routines that are not spin polarized carry their
   constants, and the exponent one third, as numbers of seven
   figures.** `0.33333333` and `-0.1423` written without a kind are
   single precision in Fortran, so a double-precision result
   inherits an error near one part in ten million. TODO R40 noted
   this.

Defect 3 is the likely cause of TODO R10. The engine subtracts the
exchange-correlation energy of the core density from that of the
whole density, the core density is high (r_s well below 1, so
ln r_s is negative), and the slip therefore makes the energy of code
150 less negative than that of code 101 for the same density. R10
recorded exactly that sign, a difference of 0.0607 Hartree for cubic
KNbO3. Check 6 of 29.9 tests this.

### 29.2 Why the Constants Are in Hartree

This is the reasoning that the correction rests on. It does not
depend on having the paper open, and the programmer can check each
step by hand.

**The leading coefficient is a known exact number.** At high density
the correlation energy of the electron gas for each electron is
A ln r_s plus smaller terms, and A is known in closed form: it is
(1 - ln 2) / pi^2 Hartree, which is 0.031091, or twice that in
Rydberg, 0.062181. The engine carries A = 0.0311.

**The two ranges join only if both are in the same unit, and they
do join.** At r_s = 1 the form for low density, with -0.1423,
1.0529 and 0.3334, gives -0.059632. The form for high density, with
the constants headed by A = 0.0311, gives B + D = -0.0596. Since the
second is in Hartree by the argument above, so is the first.

**The same test exposes defect 2.** For the fully polarized gas the
form for high density gives -0.0269 - 0.0048 = -0.0317 at r_s = 1.
The form for low density gives -0.031701 with -0.0843 in the
numerator, and -0.053512 with the engine's -0.1423. Only the first
joins.

**The size is the right one.** Taken as Hartree the fit gives
-0.0451 at r_s = 2, which is -0.0902 Rydberg; the correlation energy
of the unpolarized gas at that density is known to be close to
-0.090 Rydberg.

*What this argument is not.* The constants were not compared with
the text of Perdew and Zunger's paper, and the value quoted in the
last step is given as remembered. Check 5 of 29.9 is that
comparison and it is the programmer's.

### 29.3 The Formulas

Everything is in Hartree atomic units. rho is the density of all the
electrons at the point, s is the spin difference (spin up less spin
down), and

    r_s  = (3 / (4 pi rho))^(1/3)
    zeta = s / rho          (-1 <= zeta <= 1)

Two states of the gas are fitted: unpolarized (zeta = 0) and fully
polarized (zeta = 1 or -1). The engine's old routines call these
paramagnetic, with the letter P, and ferromagnetic, with the letter
F. Perdew and Zunger call them U and P, so the letter P means
opposite things in the two. This section and the code use the words
`Unpol` and `Pol` and neither letter.

**Exchange,** for each electron and as a potential:

    e_x_Unpol = -(3/4) (3/pi)^(1/3) rho^(1/3)  =  -0.458165 / r_s
    e_x_Pol   = 2^(1/3) e_x_Unpol
    v_x_Unpol = (4/3) e_x_Unpol
    v_x_Pol   = (4/3) e_x_Pol

**Correlation,** for each of the two states with its own constants:

    r_s >= 1:
      e_c = g / (1 + b1 sqrt(r_s) + b2 r_s)
      v_c = e_c (1 + (7/6) b1 sqrt(r_s) + (4/3) b2 r_s)
                / (1 + b1 sqrt(r_s) + b2 r_s)

    r_s < 1:
      e_c = A ln(r_s) + B + C r_s ln(r_s) + D r_s
      v_c = A ln(r_s) + (B - A/3) + (2/3) C r_s ln(r_s)
            + (2 D - C) r_s / 3

| Constant | `Unpol` | `Pol` |
| --- | --- | --- |
| g | -0.1423 | -0.0843 |
| b1 | 1.0529 | 1.3981 |
| b2 | 0.3334 | 0.2611 |
| A | 0.0311 | 0.01555 |
| B | -0.0480 | -0.0269 |
| C | 0.0020 | 0.0007 |
| D | -0.0116 | -0.0048 |

In each state v = d(rho e)/d(rho). All but one of these constants
are the ones in the engine today; the exception is g of `Pol`
(defect 2).

**Between the two states,** with e = e_x + e_c and v = v_x + v_c
for each:

    f(zeta)  = [ (1 + zeta)^(4/3) + (1 - zeta)^(4/3) - 2 ]
               / (2^(4/3) - 2)
    f'(zeta) = (4/3) [ (1 + zeta)^(1/3) - (1 - zeta)^(1/3) ]
               / (2^(4/3) - 2)

    e_xc   = e_Unpol + f (e_Pol - e_Unpol)
    v_up   = v_Unpol + f (v_Pol - v_Unpol)
             + (e_Pol - e_Unpol) ( 1 - zeta) f'
    v_down = v_Unpol + f (v_Pol - v_Unpol)
             + (e_Pol - e_Unpol) (-1 - zeta) f'

For exchange this weighting is exact. For correlation it is the
approximation Perdew and Zunger adopt. At zeta = 0, f and f' are
both zero and the unpolarized results are returned unchanged, with
the two potentials equal. `ceperleyAlderSP` has this structure today
and it is kept.

### 29.4 The Routine

One routine, `ceperleyAlder`, in `O_XCFunctionals`, to the contract
of ARCHITECTURE 18.2:

    in:   rho (total density), s (spin difference)
    out:  e_xc (energy for each electron), v_up, v_down

**A density below `smallThresh`** (10^-8, from `O_Constants`)
returns zero for all three, as the old routines do.

**zeta is confined to the range -1 to 1** before it is used. The
engine already limits the spin difference to the size of the total
density (29.8), so this changes no result; it is there because one
unit of rounding beyond the range would put a negative number under
a fractional power.

**r_s = 1 exactly takes the form for low density,** as today. The
two forms differ there by 3 x 10^-5 Hartree in the energy and in the
potential for the unpolarized gas, and by about 10^-6 for the fully
polarized gas, because the published constants are rounded to four
figures. That step is a property of the functional as published and
is left alone.

**Precision.** Every constant carries the double-precision kind and
the fractions (1/3, 4/3, 7/6, 2/3) are formed by division, not
written as decimals. The pure numbers of the exchange are computed
from pi.

**The correlation of one state is one inner routine,** called twice
with the two columns of the table. The slip of defect 3 was possible
because the same formula was typed out in five places.

### 29.5 What Changes in the Engine

- `ceperleyAlderXC`, `ceperleyAlderXCEnergy` and `ceperleyAlderSP`
  are deleted from `potentialUpdate.F90`. Nothing is left under
  those names (ARCHITECTURE 18.4).
- In `makeSCFPot`, the branch for codes 101 and 301 calls
  `ceperleyAlder` at the total density with a spin difference of
  zero, and a second time at the core density with zero, and packs
  the potential, the energy and the core energy into the three
  places they occupy today.
- The branch for codes 150 and 350 calls it at the total density
  with the spin difference, and a second time at the core density
  with zero, and packs the two potentials, the energy and the core
  energy into the four places they occupy today.
- Nothing else in `makeSCFPot` changes: not the loop, not the
  arrays, not the fit, not the other functionals.

Codes 101 and 150 now run the same arithmetic. For a density with no
spin difference they can differ only through what `makeSCFPot` does
around the call.

### 29.6 The Size of the Change

The old energy for each electron is e_x + e_c / 2 where it should be
e_x + e_c. The shortfall, as a share of the whole:

| r_s | e_x | e_c | old result too small by |
| --- | --- | --- | --- |
| 0.1 | -4.58165 | -0.12123 | 1.3% |
| 0.5 | -0.91633 | -0.07605 | 3.8% |
| 1 | -0.45817 | -0.05963 | 5.8% |
| 2 | -0.22908 | -0.04509 | 8.2% |
| 5 | -0.09163 | -0.02834 | 11.8% |

The potential is changed in the same proportion, so eigenvalues,
densities and everything derived from them move, and not only the
total energy.

**Every result computed with codes 101, 301, 150 or 350 is affected
and is to be recomputed if it is to be relied on.** The default code
of `makeinput.py` is 100 (Wigner). A search of `src/`, `.imago/` and
`dev/campaigns/` on 2026-12-23 found no default, no shipped data
file and no recorded result that names one of the four codes; the
one known use is the pair of runs behind R10. Entries of the
guidance dataspace harvested under one of these codes, if there are
any, describe the old functional; the search did not look inside the
dataspace, and that is the programmer's to say.

### 29.7 What This Section Does Not Do

- It does not touch Wigner (R40), Hedin-Lundqvist, von Barth-Hedin
  or `pbe`. They stay in `potentialUpdate.F90`.
- It does not give the engine the relativistic correction to
  exchange. The routine of 29.12 is put in the module for
  `atomRSCF`; the engine does not call it (ARCHITECTURE 17.6).
- It does not change `atomSCF`, whose own Ceperley-Alder coding is
  wrong in other ways (R41) and is used by no shipped atom.
- It does not begin the division of `makeSCFPot` (ARCHITECTURE
  18.4).

### 29.8 Seam Inventory

Read in `potentialUpdate.F90` on 2026-12-23. Every quantity is local
to `makeSCFPot` unless it says otherwise.

**What the new routine consumes.**

- **The total density at a point, `exchCorrRho(1,j)`.** It is the
  sum over the potential's Gaussians of `exchRhoOp(:,j,1)` times
  `generalRho(:,1)`, set to zero if it comes out negative. The array
  is allocated once, before the loop over sites, as
  `(numOpValues, maxNumRayPoints)`. It is loaded inside the loop
  over sites, for every point of the site, before the branch on
  `xcCode`.
- **The core density, `exchCorrRhoCore(1,j)`.** The same with
  `generalRho(:,3)`; allocated and loaded at the same places.
- **The spin difference, `exchCorrRhoSpin(1,j)`.** The same with
  `generalRho(:,8)` when `spin == 2`, and zero otherwise. Allocated
  before the loop with one row or four; loaded at the same place.
- **`smallThresh` and `pi`.** Parameters of `O_Constants`.

`exchRhoOp` is read from the HDF5 file once for each site at the top
of the loop over sites; `generalRho` is filled earlier in
`makeSCFPot`. Neither is touched here.

**A limit the caller already applies.** Where the spin difference
exceeds the total density in size, `makeSCFPot` replaces it by one
tenth of the total density with the sign of the difference. So zeta
reaches the functional within -1 to 1. Why one tenth and not the
whole was not examined and is not changed.

**What the new routine produces.**

- **v_up** goes to `currentExchCorrPot(1)` and is added, weighted
  by `radialWeight(j)` and `exchRhoOp(:,j,1)`, into
  `exchCorrPot(:,1)`: the potential of spin up, or of both
  directions when `spin == 1`.
- **v_down** goes to `currentExchCorrPot(2)` and on to
  `exchCorrPot(:,2)` when `spin == 2`. It is not used when
  `spin == 1`.
- **e_xc at the total density** goes to
  `currentExchCorrPot(1+spin)`, on to `exchCorrPot(:,1+spin)`, and
  from there into `exchCorrEnergy`.
- **e_xc at the core density** goes to
  `currentExchCorrPot(2+spin)`, on to `exchCorrPot(:,2+spin)`, and
  is subtracted in `exchCorrEnergy`.

`currentExchCorrPot` has four elements and is a plain local array.
`exchCorrPot` is `(potDim, 2+spin)`, so the packing above fills it
exactly in both cases, as the old routines did. After the loop over
sites the columns are the right-hand sides of one linear solve
(`solveDPOSVX`), and the Darwin correction then reads columns 1 to
`spin`. None of that is changed, and none of it cares which
functional filled the columns.

**The two calls differ in one way that is kept.** The branch for
150 and 350 writes `exchRhoOp(:,j,1)` where the other branches write
`exchRhoOp(:potDim,j,1)`. The first dimension of `exchRhoOp` is
`potDim`, so the two are the same.

**Who else calls the three old routines.** Nobody: a search of
`src/` finds them only in `potentialUpdate.F90`. `atomSCF` has a
routine named `ceperleyAlder` in `exchCorrSubs.f90`; it is a
different program, is not linked with the engine, and does not
compile `xcFunctionals.f90`, so the names do not meet.

**The build.** `xcFunctionals.f90` joins the source lists that
already name `../../kinds.f90` and `../../constants.f90` for the
engine (`src/imago/real/CMakeLists.txt` and its counterpart under
`complex/`) and it is compiled before `potentialUpdate.F90`. The
test program joins `src/imago/auxiliary/CMakeLists.txt` as
`darwinTest` did, with a module directory of its own for the reason
that file explains. PSEUDOCODE 53 names the lines.

### 29.9 Checks

Each is a test that the code could fail. Checks 1 to 4 are run by a
test program that links the module alone and are judged by a file of
`src/tests/`. Checks 6 and 7 are engine runs under
`jobs/claude/r42/`.

1. **The potential is the derivative of the energy.** For r_s from
   0.01 to 100 and zeta of 0, 0.3, -0.3, 0.9 and -0.9: v_up against
   the change of rho e_xc when a little spin-up density is added,
   and the same for v_down. The derivative is taken numerically from
   the routine's own energies, so this check uses no second coding
   of any formula. It is skipped within a small distance of r_s = 1,
   where the functional has its step.
2. **The two ranges join** at r_s = 1, for zeta = 0 and for
   zeta = 1: energy and potentials just below against just above, to
   within 10^-4 Hartree. This is the check that fails with -0.1423
   in the polarized gas, where the step is 0.02. *Corrected
   2026-12-23 when the test first ran:* one of the six quantities
   is allowed 3 x 10^-4. At zeta = 1 the spin-down potential holds
   the term -2 f'(1) (e_Pol - e_Unpol) with 2 f'(1) = 6.46, so it
   carries the step of the unpolarized energy (3.2 x 10^-5, 29.4)
   multiplied by 6.46, which is 2.1 x 10^-4; 1.99 x 10^-4 was
   measured. That is the published rounding again, not a defect.
3. **The symmetries.** Changing the sign of the spin difference
   exchanges v_up and v_down and leaves the energy; at zero spin
   difference the two potentials are equal.
4. **Against the formulas of 29.3 coded a second time** in the test
   file, at zeta of 0 and of 1, where no weighting between the
   states enters. This catches a slip of the hand in either coding
   and nothing deeper.
5. **Against the paper.** The constants of the table in 29.3
   against Perdew and Zunger's own table, and the energies of the
   routine against the values of Ceperley and Alder that the paper
   lists. The programmer's, with the paper open. It adds a test
   only when those numbers are in hand; none is to be written from
   memory.
6. **TODO R10.** Cubic KNbO3 with codes 101 and 150, the deck of
   R10 copied into `jobs/claude/r42/`. The two exchange-correlation
   energies must agree to the precision the engine prints. If they
   do not, defect 3 was not the whole of R10 and R10 stays open.

   **Result, 2026-12-24: they agree.** Runs in
   `jobs/claude/r42/knbo3_after/` (`nr101`, `nr150`), with the
   corrected engine from the overlay `jobs/claude/r42/bin`,
   `makeinput.py -xccode N -kpd 200`, 14 iterations each. The
   exchange-correlation energy is -23.75168 Hartree with both
   codes, to all seven figures printed; the total energies are
   -103.95624750 and -103.95624751. Before the correction the two
   differed by 0.0607 Hartree. One thing is NOT explained: code
   150 still reports a magnetic moment that is not zero (-0.00092;
   -0.00203 before), and its gap differs from that of code 101 in
   the fifth figure (0.03817299 against 0.03819601). It is not an
   effect of the functional's energy, and it was there before.
7. **The size of the change in a solid.** The same crystal with
   code 101 before and after the correction: total energy, its
   exchange-correlation part, and the gap, set down in the record of
   the work. There is no pass mark. It is the number a user of the
   old code needs.

   **Result, 2026-12-24,** cubic KNbO3 (five atoms), code 101, in
   Hartree; "before" is the engine installed 2026-12-08
   (`jobs/claude/r42/knbo3_before/nr101`), "after" the corrected
   one (`jobs/claude/r42/knbo3_after/nr101`):

   ```
                              before          after         change
   total energy          -102.83830926  -103.95624750   -1.11793824
   exchange-correlation   -22.59701      -23.75168      -1.15467
   gap                      0.03793161     0.03819601   +0.00026440
   ```

   The total energy falls by 1.12 Hartree for the cell, because
   the correlation energy is no longer halved. The gap rises by
   0.26 thousandths of a Hartree (7 meV). An absolute total energy
   of the old code cannot be compared with one of the new; the
   size of the change in energy DIFFERENCES between structures
   has not been measured.
8. **The old routines against the new, point by point**
   (ARCHITECTURE 18.5, step 2). Done once, with a copy of the three
   old routines in a program under `jobs/claude/r42/` that is not
   kept in the repository. Expected, and to be confirmed: for zero
   spin difference the new energy less the old is e_c / 2 and
   nothing else beyond the seventh figure; for a spin difference and
   r_s of 1 or more there is in addition the effect of defect 2; the
   core energy of the old polarized routine differs below r_s = 1 by
   the term of defect 3.

   **Result, 2026-12-23: confirmed; no difference was found that
   29.1 does not name.** The program is in
   `jobs/claude/r42/old_vs_new/` (`oldRoutines.f90` holds lines
   3264 to 3397 and 3800 to 3979 of `potentialUpdate.F90` at commit
   `2c81e18`, unchanged; `judge.py` makes the comparison). It was
   run at 41 values of r_s from 0.01 to 100, each with a spin
   difference of 0, 0.3, 0.7 and 1 times the density, and a core
   density of 0.6 times the density. The comparison is against the
   formulas of 29.3 written once more in `judge.py`, with each
   defect of 29.1 able to be put in separately. Largest differences
   found, each as a fraction of the size of the quantity:

   | compared | largest difference |
   |---|---|
   | new routine, formulas of 29.3 | 2e-14 |
   | old `ceperleyAlderXC`, formulas with defect 1 | 1.9e-7 |
   | old `ceperleyAlderXCEnergy`, formulas with defect 1 | 1.5e-7 |
   | old `ceperleyAlderSP`, formulas with defects 1 and 2 | 5.6e-8 |
   | its core energy, formulas with defects 1 and 3 | 5.1e-8 |
   | its core energy, defect 1 only, r_s below 1 | 5.5e-4 |

   The differences near 1e-7 are the seventh-figure effect expected:
   the old routines take the cube root with the exponent 0.33333333.
   The last row is defect 3 seen directly: without it in the
   formulas the old core energy is not reproduced below r_s = 1,
   and above r_s = 1, where the defect is absent, the same
   comparison agrees to 4e-8. For zero spin difference the new
   energy less the old equals e_c / 2 to 5e-7 of e_c / 2 at r_s of 1
   or more and to 8e-5 of it below; the second number is the same
   seventh-figure effect on the whole energy, set against a
   difference that is a small part of the energy at high density.

9. **The correction to exchange** (29.12). At r_s = 100 both
   factors differ from 1 by less than 10^-7. At every density tested
   both lie between -1/2 and 1 and each is smaller at the higher
   density. At r_s = 0.01 they are 0.36934 and 0.20846 for
   c = 137.035999084, numbers computed for this section on
   2026-12-23 from the formulas of 29.12 and good only for catching
   a later change. The two ways of computing the factors agree where
   they meet. And what the routine adds to the potential is the
   derivative of rho times what it adds to the energy, by the
   numerical derivative of check 1.

### 29.10 For the Programmer's Ruling

1. **Does `atomRSCF` compile this module for Ceperley-Alder?**
   (ARCHITECTURE 18.6.) If so, DESIGN 28.8 and ARCHITECTURE 17.6
   change: two functionals coded a second time and not three, and
   check 6 of DESIGN 28.14 compares two. *RULED 2026-12-23: yes.
   Both sections are changed, and PSEUDOCODE 54.5 with them.*
2. **Is the engine to refuse or warn, for a while, when one of the
   four codes is used with files made before the correction?**
   Nothing is designed here. A calculation restarted from a
   potential converged under the old functional simply converges
   again to the new one. *The programmer, 2026-12-23: the
   correction is made now. Read here as: no warning is built. To be
   reopened only on his word.*
3. **The name.** `O_XCFunctionals` and `xcFunctionals.f90`. The
   engine already has `O_ExchangeCorrelation` in `exchCorr.f90`,
   which builds the mesh and holds no functional. *RULED
   2026-12-23: the name stands.*
4. **The relativistic correction to exchange in the module now.**
   *RULED 2026-12-23: yes.* It is 29.12. **Its form is not the one
   the ruling was given on,** and ARCHITECTURE 18.2 says why: a
   routine of its own in place of a switch in every functional's
   argument list. *RULED 2026-12-23: the routine of its own is
   accepted.*
5. **Functionals of the gradient.** *RULED 2026-12-23:* the contract
   states the three numbers such a functional takes in
   (ARCHITECTURE 18.2); nothing is coded until `pbe` moves.
6. **`oldEXCORR`** is to be retired and not moved (the programmer,
   2026-12-23), when R38 reaches it.

### 29.11 Sources

Perdew and Zunger 1981 for the fit and for the weighting between the
two states; Ceperley and Alder 1980 for the energies fitted. Full
entries are in `references.md`. The exact high-density coefficient
used in 29.2 is the result of Gell-Mann and Brueckner (1957), given
here as remembered and not checked against a bibliographic record.

The formulas of 29.3 are those of the engine's `ceperleyAlderSP`,
corrected in the two places that 29.2 argues for. They were not
copied from the paper, which was not consulted, and no source code
of any other program was consulted.

The correction of 29.12 is that of MacDonald and Vosko (1979), in
the form DESIGN 28.8 gives, which is the form `atomSCF` applies. It
was not compared with the paper.

### 29.12 The Relativistic Correction to Exchange

Added 2026-12-23 on the programmer's ruling (29.10 item 4). It is in
the module so that there is one coding of it. `atomRSCF` is its only
caller; the engine does not use it.

**What it is.** The exchange of 29.3 is that of electrons moving
slowly. Where the density is very high, close to a heavy nucleus,
the electrons at the top of the local distribution move at a good
fraction of the speed of light, and their exchange is weaker.
MacDonald and Vosko's correction multiplies the exchange energy and
the exchange potential of the unpolarized gas each by a factor that
depends on the density alone. With c the speed of light:

    beta = (3 pi^2 rho)^(1/3) / c        (0.0140 / r_s for the true c)
    eta  = sqrt(1 + beta^2)
    xi   = ln(beta + eta)

    energy factor     =  1 - (3/2) [ (beta eta - xi) / beta^2 ]^2
    potential factor  = -1/2 + (3/2) xi / (beta eta)

beta is the speed of the fastest electrons of the gas, in units of
c, as it would be without relativity. Both factors are 1 at low
density. They fall as the density rises, pass through zero, and
approach -1/2 at densities far above any found in an atom:

| r_s | beta | energy factor | potential factor |
| --- | --- | --- | --- |
| 100 | 0.00014 | 0.99999999 | 0.99999998 |
| 1 | 0.0140 | 0.999869 | 0.999804 |
| 0.01 | 1.40 | 0.369 | 0.208 |
| 0.001 | 14.0 | -0.457 | -0.475 |

**The routine,** `exchangeRelCorrection`:

    in:   rho (total density), c (speed of light)
    out:  what the correction adds to the energy for each electron,
          and what it adds to the potential

    added energy    = e_x_Unpol (energy factor - 1)
    added potential = v_x_Unpol (potential factor - 1)

with e_x_Unpol and v_x_Unpol of 29.3. A caller adds the two results
to the energy and to the potential that a functional returned. A
density below `smallThresh` returns two zeros.

**Why it can be added from outside** is in ARCHITECTURE 18.2: every
functional of the density alone has this same exchange.

**It is defined for no spin difference.** The routine takes the
total density and has no argument for a spin difference. A program
with one has no relativistic correction to exchange from this
module, and none is designed.

**Small beta.** The energy factor as written divides a difference
of nearly equal numbers by beta^2. Below beta = 10^-4 the routine
uses the first terms of the expansion instead,

    energy factor     =  1 - (2/3) beta^2
    potential factor  =  1 - beta^2

which differ from the exact factors there by less than 10^-16. The
full expressions, in double precision, are themselves in error by
about 6 x 10^-13 at that beta, from the same difference of nearly
equal numbers, and by less above it. So the two ways of computing
meet to about 10^-12 and are tested to 10^-11.
The pair is consistent as an energy and its potential: beta^2 goes
as rho^(2/3), and the derivative of rho^(4/3) (1 - (2/3) k rho^(2/3))
is (4/3) rho^(1/3) (1 - k rho^(2/3)). The expansion and the limit of
10^-4 are those PSEUDOCODE 54.5 worked out for `atomRSCF`, checked
here numerically.

**The speed of light is an argument** and not the module's own
constant, so that `atomRSCF` passes the value it solves its equation
with, including when `LIGHT_SPEED_FACTOR` changes it (DESIGN 28.12).

**Seam.** There is none with the engine. On the side of `atomRSCF`
the seam is DESIGN 28.16 and PSEUDOCODE 54.5, where `evaluateXC`
calls this routine and adds its two results.
