## 46. The Electrostatic Energy of a Cell with Net Charge

Serves VISION Goal 11 (the energy and the levels of a cell with
net charge are a stated, consistent pair) and is step 1 of
ARCHITECTURE 21.9; it makes the choice that ARCHITECTURE 21.3
requires, which the programmer ruled on 2026-12-30 (21.11, item
1). It repairs
BUG-040 of `campaigns/debug.md`. The routine is
`sumElecStatEnergy` of `src/imago/scfEnergy.F90`, in the step
modules of ARCHITECTURE 19. The derivation and its checks against
runs are in `notes/charged-cell-energy-2026-12-30.md`; this
section states the result and the choice made. Energies in
Hartree, lengths in bohr. Charge counts electrons, as in the
engine: an electronic charge is positive, a nucleus is negative,
and a potential is the potential energy of an electron.

**What this section covers of Goal 11, and what it leaves.** It
fixes which interactions the reported energy counts and where the
zero of the levels lies, and it makes every run print its net
charge and that zero (ARCHITECTURE 21.5, first item). It does not
state the charge in the input, test the spin, or deal with the
correction of the electron count (46.6), which still stands
between the reported energy and a usable energy of a charged
defect. Those are steps 3 to 5 of ARCHITECTURE 21.9.

### 46.1 The Parts of the Charge

`divideCharge` splits the fitted electrons of each site into a
neutral part, which balances the nucleus of the site, and a
residual, carried by the broadest Gaussian of the site. Write

    nu     the neutral objects: for every site, its neutral
           electrons and its nucleus as a point charge
    r      the residuals: for every site, one Gaussian
    dN     the net electrons of the cell, the sum of the residuals
    V      the volume of the cell

In a neutral cell `dN = 0`. The neutral objects are summed in real
space and the residuals by the Ewald method, whose omitted term of
zero wave vector stands for a uniform background that holds `-dN`
electrons.

### 46.2 The Average Potential of the Neutral Objects

A Gaussian `exp(-a r^2)` that holds n electrons, together with a
point charge of -n at its centre, has a potential whose integral
over all space is `-(pi/a) n`. The potential of all the neutral
objects, averaged over the cell, is therefore

    Phi0 = -(pi/V) * sum over the terms k of the potential of
                     intgConsts(k) * neutral(k) / potAlphas(k)

with `neutral` the coefficients of the neutral charge and
`intgConsts(k)` the electrons that a unit coefficient of term k
holds on all the sites of its type. The nuclei need no term of
their own: they are the point charges of the pairs. `Phi0` is
negative, and in a solid it does not depend on the size of the
cell (-0.445 in silicon).

### 46.3 The Defect

`sumElecStatEnergy` counts the interaction between the residuals
and the neutral objects as one half from each side: the residuals
in the real-space potential of the neutral objects, and the
neutral objects in the Ewald potential of the residuals. The Ewald
potential is that of the residuals and the background together, so
the second half is smaller than the first by `dN * Phi0`: the
background meeting the average potential of the neutral objects.

Two energies are consistently defined:

    E_B   electrons, nuclei and background, every interaction
          counted once;
    E_A   the same without the interaction of the background
          with the neutral objects:   E_A = E_B + dN * Phi0.

The routine forms `E_B + (1/2) dN Phi0`, which is neither. The
Hamiltonian holds the real-space potential of the neutral objects
with its average, so the energy to add an electron departs from the
level it enters by `-(1/2) Phi0`: 0.22 in silicon, in a cell of any
size.

### 46.4 The Choice: Report E_A

The routine adds `(1/2) dN Phi0` to the electrostatic energy.

- The energy of a neutral cell does not change, because `dN = 0`.
- The levels are not touched. Their zero stays the one set by the
  neutral sites, which is the same in a cell with a defect and in
  the perfect crystal.
- The energy to add an electron then equals the level it enters,
  apart from `dN` times the change of `Phi0` with that electron,
  which falls as 1/V, and apart from 46.6.

**Rejected: report E_B** (subtract `(1/2) dN Phi0`). `E_B` is the
energy of a physical system, and it pairs exactly with levels
measured from the average potential, the convention of a
plane-wave code. To use it, either every printed level moves by
`-Phi0` (+12 eV in silicon, in neutral cells too, and every
reference output with it), or the user subtracts `Phi0` by hand
whenever two charge states are compared. `E_B` is not lost: the
routine prints `dN` and `Phi0`, and `E_B = E_A - dN * Phi0`.

**Rejected: make E_A an exact pair** by adding to the Hamiltonian
the potential that the 1/V term of 46.4 corresponds to. It would
change the potential of the self-consistent cycle for the sake of
a term that vanishes with the size of the cell.

**Rejected: apply the term only above a threshold of |dN|.** One
path for every cell is simpler to read, and in a neutral cell the
term is the rounding of `dN` (about 1e-14) times 0.2, far below
the last printed digit of the energy.

### 46.5 The Constant of the Ewald Sum Is Left As It Is

`residualQ` subtracts `pi/(V mu)` for each source Gaussian, with mu
the reference exponent of the sum, where a potential of zero
average needs `pi/V * (1/mu - 1/b)`, b being the exponent of the
source. The energy of a charged cell therefore holds

    (1/2) dN * shift,    shift = -(pi/V) * sum over sites of
                                 (residual electrons) / b

The same constant is in the potential of the Hamiltonian, so the
energy and the levels agree about it. It falls as 1/V and belongs
with the corrections for the finite size of the cell. Changing it
would change a stored operator of the setup for no gain in
consistency.

### 46.6 What This Does Not Repair

`fitValenceCharge` corrects the fitted charge to hold the right
number of electrons, and that step puts into the derivative of the
energy a term the Hamiltonian lacks
(`notes/forces-energy-hamiltonian-pair-2026-12-27.md`, and section
5 of the charged-cell note). For a difference between two charge
states it is worth 0.02 to 0.03 in silicon and depends on the
state. The force work has the decision about it open. Until it is
dealt with, the energy this section defines is consistent in its
bookkeeping and still not accurate enough for a defect level.

### 46.7 Acceptance

Stated in PSEUDOCODE 74.4. In short: neutral runs unchanged; the
potential of every run unchanged, so that the energy of a charged
run moves by exactly `(1/2) dN Phi0`; the energy to add or remove
an electron in silicon within 0.035 of the level, where it was
0.19 to 0.24, the remainder being the term of 46.6; helium's
energy varying with the size of the box as the note predicts for
`E_A`.
