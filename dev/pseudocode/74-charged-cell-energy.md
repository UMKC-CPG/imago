## 74. The Electrostatic Energy of a Cell with Net Charge
## (DESIGN 46)

### 74.1 What this codes

One addition to `sumElecStatEnergy` of the module `O_SCFEnergy`
(`src/imago/scfEnergy.F90`): after the sum of the electrostatic
energy and before the correction from `nucPotTrace`, the routine
adds half of the net electrons of the cell times the average
potential of the neutral objects (DESIGN 46.4), and prints both
numbers. The printed lines are the report that ARCHITECTURE 21.5
asks of every run: its net charge, zero included, and the zero of
its levels. No other routine is edited and no argument list
changes.

The routine was read line by line on 2026-12-30, with
`divideCharge` (`scfChargeFit.F90`), `makeElecStatPot`
(`scfElecStatPot.F90`) and the two setup routines of
`elecStat.f90` that make the operators. This section was written
from them. PSEUDOCODE 63.4 gives the argument list of the routine
and stands, with the two additions to its `use` list that 74.2
names. Names are the ones the code uses; names marked NEW do not
exist yet.

### 74.2 Seam Inventory

Every quantity the new lines read, and the one they change.

| Quantity | Module | Allocated by | Set by | When |
| --- | --- | --- | --- | --- |
| `charges%neutral(potDim)` | argument (`scfCharges`) | `fitValenceCharge`, step 1 | `divideCharge`, step 2 | every iteration, before step 4 |
| `charges%residualByTerm(potDim)` | argument | `fitValenceCharge` | `divideCharge` | the same |
| `intgConsts(potDim)` | `O_Potential` | `initPotStructures` | the same, once | before the cycle |
| `potAlphas(potDim)` | `O_Potential` | `initPotStructures` | the same, once | before the cycle |
| `potDim` | `O_Potential` | scalar | input | before the cycle |
| `realCellVolume` | `O_Lattice` | scalar | `getRecipCellVectors` | before the cycle |
| `pi` | `O_Constants` | parameter | | |
| `energies%elecStat` | argument (`scfEnergies`) | scalar | this routine | step 4 |

Consequences.

- **`charges%neutral` is already in the routine's argument.** The
  routine receives the whole of `charges`; PSEUDOCODE 63.4 lists
  the members it reads, and `neutral` joins that list.
- **`intgConsts` holds the multiplicity of the type**, so a sum
  over the terms of the potential is a sum over every site of the
  cell. `residualByTerm` is zero except in the first term of each
  type, so the sum of `intgConsts * residualByTerm` is the net
  electrons of the cell.
- **Only the process that runs `makeSCFPot` runs this routine**,
  and every quantity above is in its memory. Nothing is read from
  a file and nothing is sent.
- **Nothing downstream reads the new term by itself.** It becomes
  part of `energies%elecStat`, which `sumTotalEnergy` adds into
  the total and `writeIterationRecords` prints.
- **The force on the atoms is not affected.** The term depends on
  the fitted coefficients and on the volume of the cell, and on no
  atomic position, so the explicit derivative of PSEUDOCODE 71
  gains nothing. A stress would gain a term through V; stress is
  not yet specified.
- **The potential is not affected**, so the self-consistent cycle
  takes the same path as before and converges to the same density.

### 74.3 The Change

`use` list: add `O_Potential, only: intgConsts, potAlphas`,
`O_Lattice, only: realCellVolume` and `O_Constants, only: pi`.
Every array below has `potDim` elements and each sum runs over the
whole of it, so `potDim` itself is not named.

New locals, all NEW:

    netElectrons       real   electrons less protons in the cell
    meanNeutralPot     real   Phi0 of DESIGN 46.2
    netChargeEnergy    real   the term added to the energy

After the statement that sets `energies%elecStat` from the six
pieces, and before `elecStatEnergyDiff` is first set:

    netElectrons = sum over k = 1..potDim of
          intgConsts(k) * charges%residualByTerm(k)

    meanNeutralPot = -(pi / realCellVolume) * sum over k of
          intgConsts(k) * charges%neutral(k) / potAlphas(k)

    netChargeEnergy = 0.5 * netElectrons * meanNeutralPot

    energies%elecStat = energies%elecStat + netChargeEnergy

    write to unit 20, on three lines:
       'Net electrons of the cell:'               netElectrons
       'Mean potential of the neutral sites:'     meanNeutralPot
       'Net-charge term of the electrostatic energy:'
                                                  netChargeEnergy

There is no test of the size of `netElectrons` (DESIGN 46.4). The
statements that follow (the correction from `nucPotTrace` and its
printed line) are unchanged, and `elecStatEnergyDiff` still
reports only that correction because it is first set after the new
lines.

The comment block of the routine gains a paragraph that says what
the term is and why a neutral cell does not have it, in the manner
of the existing "Additional IMPORTANT reminder".

### 74.4 Acceptance

Run under `jobs/claude/charged_cell/`, with a serial engine built
from the committed source and this one file. The runs before the
change are `jobs/claude/charged_cell/runs/`; `offset_terms.py`
there computes `Phi0` from the files of a run.

1. **Neutral runs do not move.** The 21 serial reference runs
   write the same three data files as before the change, byte for
   byte. In each, `netElectrons` is zero to rounding (below 1e-13).
   Because it is rounding and not zero, the lines of the main
   output that print an energy to 17 digits may differ in the last
   two; apart from those and the three new lines the main output
   is the same.
2. **The potential does not move.** Each charged run (silicon of 8
   atoms and helium at four box sizes, with one electron added or
   removed) writes the same potential file as before, and the same
   iteration file in every column but the total energy.
3. **The energy moves by the term and nothing else.** For each of
   those runs, new energy less old energy equals the printed
   `netChargeEnergy` to the printed digits, and the printed
   `meanNeutralPot` equals the `mean_neutral` that
   `offset_terms.py` computes from the old run (-0.449901 and
   -0.451238 for the 8-atom silicon cell with an electron removed
   and added).
4. **The energies agree with the levels as far as DESIGN 46.6
   allows.** The energy to add or remove an electron, less the
   mean of the level in the two charge states:

   | Cell | Change | Before | Expected after |
   | --- | --- | --- | --- |
   | 8 atoms | removed | 0.24215 | 0.01720 |
   | 8 atoms | added | 0.19408 | -0.03154 |

5. **Helium varies with the box as predicted.** After the 1/L term
   of a point charge is removed, the energy of He+ varies as 1/V
   with a coefficient near +5.2, where it was -1.1.
6. **The whole Python suite passes**; no script is changed.

---
