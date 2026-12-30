## 21. Cells with Net Charge

**Status: drafted 2026-12-30 together with VISION Goal 11, which
it serves; the programmer accepted the goal and ruled on the three
points of 21.11 the same day.** The first piece of DESIGN below it is
section 46, with PSEUDOCODE 74; nothing is coded. The derivation
behind both, and the runs that test it, are in
`notes/charged-cell-energy-2026-12-30.md`. The tasks are in
`todo/charged-cells.md` (tag Q).

A cell has net charge when its electrons do not balance its
nuclei. This section says which parts of a run the charge passes
through, which of them must change, and where the work that
combines several runs belongs.

### 21.1 What the Subsystem Is

Not a stage and not a module. The charge is a property of the run
that is fixed where the input is made and then meets parts of the
engine that already exist. Each of those parts does the right
thing for a charged cell today or needs one bounded change. No
part needs to be duplicated for charged cells, and none is to be:
a neutral cell is the charged cell whose charge is zero, and it
takes the same path through the same statements.

### 21.2 The Path of the Charge Through a Run

| Part | Where | Today | For Goal 11 |
| --- | --- | --- | --- |
| Statement of the charge | `makeinput.py` | none; the electron count is the sum over the atoms | an option that states the net charge (21.11, item 2) |
| Electron count | `NUM_ELECTRONS` of `imago.dat`, read by `input.f90` | a whole number, compared with nothing | unchanged; the engine also learns the charge it was asked for |
| Filling of the states | `populate.F90` | fills `NUM_ELECTRONS` electrons | unchanged |
| Fit of the valence charge | `fitValenceCharge` (`scfChargeFit.F90`) | corrected to hold `NUM_ELECTRONS` | unchanged here; its correction is the limit of 21.6 |
| Division of the charge | `divideCharge` (`scfChargeFit.F90`) | neutral part and residual for each site; the residuals add up to the net charge | unchanged |
| Background | `residualQ` (`elecStat.f90`) | implied: the reciprocal sum omits the term of zero wave vector | unchanged; stated in the output |
| Electrostatic energy | `sumElecStatEnergy` (`scfEnergy.F90`) | consistent only for zero net charge (BUG-040) | DESIGN 46 |
| Report | main output (unit 20) | nothing about the charge | net charge and zero of the levels, every run (21.5) |
| Spin | `imago.dat`, `populate.F90` | no test | a charged run without spin polarization says so (21.5) |
| Several runs into one result | none | by hand | Python layers (21.7) |

Two things follow from the table. The lattice sums are not
touched: the helium check of the note shows that they already give
the energy of a charge in its background. And the engine needs no
new input beyond what records the charge that was asked for: the
electron count already carries it.

### 21.3 The Energy and the Zero of the Levels

One definition of the energy of a charged cell is chosen and one
zero for the levels, such that the energy to add an electron
equals the level it enters. DESIGN 46 makes the choice (46.4) and
records what was rejected. Whatever is chosen there holds
everywhere: the total energy, the energies of each spin direction,
any energy a later stage derives, and the force (Goal 10), which
is the derivative of this energy and of no other.

The choice is made once, in the routine that sums the
electrostatic energy. No other routine applies a correction for
the charge, and no script adds one afterwards: a number that needs
a correction outside the engine is not the reported energy.

### 21.4 Where the Code Lives

- **Engine.** In the step modules of `makeSCFPot` (section 19):
  the energy in `O_SCFEnergy`. The report of the charge is made
  where the charges of the iteration are known, in the same
  module. No new module.
- **Input.** In `makeinput.py`, where the electron count is
  computed and written, and in `input.f90`, where it is read.
- **Python layers.** Under the flight layer of section 9; see
  21.7.

### 21.5 What a Run Reports, Refuses and Warns Of

- **Every run reports its net charge**, zero included, and the
  average potential of its neutral sites, which fixes the zero of
  its levels (DESIGN 46.2). A charge that nobody intended is then
  visible in the first lines a reader looks at.
- **A run whose electron count disagrees with the charge it was
  asked for stops.** This is the test that a hand-edited input
  fails. It becomes possible when the input records the charge
  (21.11, item 2).
- **A run with an odd number of electrons and no spin polarization
  warns**, in the output and at the end of the run, and continues:
  the unpolarized energy is still wanted for comparisons.
- **A charged run says that its energy differences are limited by
  the correction of the electron count**, and prints the electrons
  that the uncorrected fit missed, until 21.6 is resolved.

### 21.6 The Limit Shared with the Force

The fitted charge is corrected to hold the right number of
electrons, and the Hamiltonian does not contain the term that
matches the correction. Section 20.4 names the same fact as the
obstacle to an exact force; task F1 of `todo/forces-and-stress.md`
holds the two remedies and the ruling that both be explored. For
charged cells the fact has two consequences, both measured in the
note: a difference between charge states is wrong by an amount
that depends on the state (0.02 to 0.03 Ha in silicon), and the
energy of a charged molecule varies with the size of its box more
steeply than it should.

The remedy is one decision for both goals. It is taken in the
force work, with this section's test (21.8, the level against the
difference of two energies) added to the evidence that decides it.
Nothing in this section changes the potential of the
self-consistent cycle.

### 21.7 The Python Layers

The engine computes one cell in one charge state. Everything that
involves more than one run is outside it:

- the energy of a defect from the energies of the cell with the
  defect, the perfect crystal and the reservoirs of atoms and
  electrons;
- the level at which a defect changes its charge;
- corrections for the finite size of the cell, from the quantities
  each run reports;
- series of cells of growing size.

These belong with the flights of section 9, whose runner already
launches and harvests sets of related runs. No design exists for
them yet, and none is needed for the first work of this goal.

### 21.8 Tests

- **The standing test of Goal 11:** the difference of the energies
  of two charge states against the level, in cells of two sizes,
  for an electron removed from the valence band and one added to
  the conduction band. Silicon in cells of 8 and 64 atoms is the
  first case (`jobs/claude/charged_cell/`).
- **A control with a nearly exact fit:** helium and its ion in
  boxes of four sizes, where the energy must follow the law of a
  point charge in a uniform background.
- **Neutral runs do not move:** the reference set gives the same
  energies as before any change made for this goal.

### 21.9 The Order of Work

1. The bookkeeping of the energy: DESIGN 46, PSEUDOCODE 74.
2. The report of the charge and of the zero of the levels in every
   run (part of the same PSEUDOCODE section).
3. The statement of the charge in `makeinput.py`, its record in
   the input, and the stop on disagreement.
4. The warning for an odd number of electrons without spin, and a
   spin-polarized repeat of the standing test.
5. The correction of the electron count, with the force work.
6. The quantities for finite-size corrections, and the Python
   layers of 21.7.

Each step has its own DESIGN and PSEUDOCODE before it is coded.

### 21.10 What This Section Does Not Cover

- The rates, cross sections and optical thresholds that deep level
  transient spectroscopy reports beyond the level itself. VISION
  Goal 11 leaves them to goals of their own.
- How well the band gap is described, which bounds every level
  measured from a band edge.
- A core hole. The runs that excite a core electron change the
  occupation of the states by their own rule in `populate.F90`
  and are not charged cells in the sense of this section.
- Charged cells that are not periodic in every direction (a slab,
  a wire), where a uniform background is the wrong completion.
- The stress of a charged cell.

### 21.11 The Programmer's Rulings

All three were ruled on 2026-12-30.

1. **Which energy is reported** (DESIGN 46.4). RULED: the one that
   pairs with the levels as they are printed today, so that no
   neutral run and no printed level changes. The alternative pairs
   exactly with levels measured from the average potential and
   would move every printed level.
2. **How the charge is stated.** RULED: an option of
   `makeinput.py` that takes the net charge in units of the proton
   charge (`+1` means one electron removed), changes the electron
   count accordingly, and records the charge in `imago.dat` beside
   it, so that the engine can stop when the two disagree.
3. **Odd electrons without spin: warn or refuse.** RULED, for now:
   warn and continue (21.5). The ruling is open to revision once
   spin-polarized charged runs have been made (step 4 of 21.9).
