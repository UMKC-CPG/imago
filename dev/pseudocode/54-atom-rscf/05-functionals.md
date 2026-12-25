### 54.5 The functionals (`atomXC.f90`)

*Amended by PSEUDOCODE 55 (2026-12-25, not yet coded): `wigner` and
`hedinLundqvist` leave this module for `O_XCFunctionals`, and with
them everything below about a second coding and about a comment in
`potentialUpdate.F90`. What stays here is `evaluateXC` and the
reference functional. Where this section and 55.4 differ, 55.4
holds.*

Module `O_AtomXC`. It uses `O_Kinds`; `pi` and `smallThresh` from
`O_Constants`; and `ceperleyAlder`, `exchangeUnpol` and
`exchangeRelCorrection` from `O_XCFunctionals` (PSEUDOCODE 53.2). It
uses nothing of the program's data: every routine is a function of
its arguments.

**What is coded here and what is not** (DESIGN 28.8; ARCHITECTURE
18.6). Ceperley-Alder, the exchange of the unpolarized gas and the
relativistic correction to exchange have one coding, in
`O_XCFunctionals`, and this module calls it. Wigner and
Hedin-Lundqvist are coded here a second time, each until it moves
into that module (TODO R38). The reference functional of Vosko, Wilk
and Nusair is coded here and nowhere else.

**The head comment** says that the engine holds its own coding of
`wigner` and `hedin-lundqvist` in `src/imago/potentialUpdate.F90`
(`wignerXC`, `wignerXCEnergy`, `hedinLundqvistXC`,
`hedinLundqvistXCEnergy`), that each pair is to become one routine
of `src/xcFunctionals.f90` (ARCHITECTURE 18.5; TODO R38), that until
then `src/tests/test_atom_rscf.py` compares them, and that the
Wigner constants differ on purpose until TODO R40 is done. The
comment added to `potentialUpdate.F90`, above `wignerXC`, says the
same in the other direction in four lines. That file is being
changed by the work of PSEUDOCODE 53; this comment is added after
that work is committed, not during it.

**Each of the three functionals coded here keeps the contract of
ARCHITECTURE 18.2:**

    name (totalRho, spinDiffRho, exchCorrEnergy, potUp, potDown)

with the note in its comment that this coding is valid for
spinDiffRho = 0 only and returns potUp = potDown. Below a density of
`smallThresh` all three results are zero, as in PSEUDOCODE 53.2.
Each begins:

    exchangeUnpol (totalRho, exchEnergy, exchPot)  # of the module
    densityParam = (3 / (4 pi totalRho))^(1/3)     # r_s

    wigner:
       corrEnergy = -0.44 / (densityParam + 7.8)
       corrPot    = -0.44 (4 densityParam / 3 + 7.8)
                    / (densityParam + 7.8)^2

    hedinLundqvist:      x = densityParam / 21
       corrPot    = -0.0225 ln(1 + 1/x)
       corrEnergy = -0.0225 [ (1 + x^3) ln(1 + 1/x)
                              + x/2 - x^2 - 1/3 ]
       # The bracket is a difference of large numbers when x is
       #   large, and atomSCF changes to an expansion in 1/x above
       #   x = 500. No such branch is coded here (corrected
       #   2026-12-23 while coding): a density of smallThresh is
       #   r_s = 288, x = 13.7, where the bracket has lost about
       #   four of its sixteen digits and no more. The comment of
       #   the routine says so, and gives the expansion,
       #   (3/4)/x - (3/10)/x^2 + (1/6)/x^3, for whoever lowers
       #   the threshold.

    voskoWilkNusair:     x = sqrt(densityParam)
       the formula and constants of DESIGN 28.8, with
       dEdx = A [ 2/x - (2x + b)/X - 4b / (Q^2 + (2x + b)^2)
                  - (b x0 / X(x0)) ( 2/(x - x0) - (2x + b)/X
                     - 4 (b + 2 x0) / (Q^2 + (2x + b)^2) ) ]
       corrPot = corrEnergy - (x / 6) dEdx

    each then:  exchCorrEnergy = exchEnergy + corrEnergy
                potUp = potDown = exchPot + corrPot

Constants are double-precision parameters of the module, with the
source named beside each group (DESIGN 28.19).

**`ceperley-alder`** is `ceperleyAlder` of `O_XCFunctionals`.
RULED 2026-12-23 (DESIGN 29.10 item 1). Nothing is coded for it
here.

**The relativistic correction to exchange** is
`exchangeRelCorrection` of `O_XCFunctionals` (DESIGN 29.12;
PSEUDOCODE 53.2), which returns what the correction adds to the
energy and to the potential. Nothing is coded for it here. It is
the same addition whichever of the four functionals is in use,
because all four have the same exchange.

**The one routine the program calls:**

    evaluateXC (functionalName, useExchangeRel, lightSpeed,
                totalRho, exchCorrEnergy, exchCorrPot)
       choose by name:
          "ceperley-alder"     ceperleyAlder     (the module's)
          "wigner"             wigner
          "hedin-lundqvist"    hedinLundqvist
          "vosko-wilk-nusair"  voskoWilkNusair
       call it with spinDiffRho = 0
       exchCorrPot = potUp
       if useExchangeRel:
          exchangeRelCorrection (totalRho, lightSpeed,
                                 addedEnergy, addedPot)
          exchCorrEnergy += addedEnergy
          exchCorrPot    += addedPot

The choice by name lives here only until `O_XCFunctionals` has a
routine that chooses (ARCHITECTURE 18.5), which then replaces it.

    isReferenceOnly (functionalName)
       true for "vosko-wilk-nusair"

    isKnownFunctional (functionalName)
       true for the four names above

The four names are character parameters of the module. `evaluateXC`
keeps the rule that a functional writes no message: given a name
that is not one of the four it returns two zeros, and it is the
caller's business to have asked `isKnownFunctional` first, as the
input check of 54.4 and the test program of 54.14 do (added
2026-12-23 while coding).

