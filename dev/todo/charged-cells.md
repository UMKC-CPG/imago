# Cells with Net Charge

Tasks of the campaign that carries VISION Goal 11 (a cell with net
charge as a calculation in its own right, whose energy and levels
are a stated, consistent pair) from VISION down to code. Tag: Q.
The programmer accepted the goal on 2026-12-30 (entry V6 of
`vision.md`).

The chain so far: ARCHITECTURE 21; DESIGN 46 with PSEUDOCODE 74
(the bookkeeping of the electrostatic energy, which repairs
BUG-040); DESIGN 47 with PSEUDOCODE 75 (the statement of the
charge in `makeinput.py` and the engine's check of it). The
derivation and the runs behind them are recorded in
`dev/notes/charged-cell-energy-2026-12-30.md` and
`jobs/claude/charged_cell/`.

Nothing is coded until the governing PSEUDOCODE section exists.

## Open

- [x] Q1. Rulings on ARCHITECTURE 21.11: which energy is reported
  (DESIGN 46.4), how the charge is stated in the input, and
  whether an odd number of electrons without spin polarization
  warns or is refused. RULED 2026-12-30: all three as proposed,
  the third "for now". The rulings are recorded in 21.11.
- [ ] Q2. Code PSEUDOCODE 74 (`sumElecStatEnergy` of
  `src/imago/scfEnergy.F90`) and run its acceptance (74.4).
  Closes BUG-040. Coded 2026-12-30 and all six items met with the
  serial engine (the ledger entry holds the numbers); awaits the
  programmer's acceptance, a test with the engine built for
  several processes, and installation.
- [ ] Q3. DESIGN and PSEUDOCODE for the statement of the charge:
  the option of `makeinput.py`, the record in `imago.dat`, and the
  stop when the electron count disagrees with it (ARCHITECTURE
  21.9, step 3; 21.11, item 2). Written 2026-12-30 as DESIGN 47
  and PSEUDOCODE 75. RULED the same day: the tag `NET_CHARGE` is
  required (DESIGN 47.4), so every deck made earlier stops until
  the two lines are added to it. Coded 2026-12-30; the call of
  `checkNetCharge` in `getImplicitInfo` of `imago.F90` was added
  on 2026-12-31. All eight items of PSEUDOCODE 75.5 are met on a
  serial engine built from the source of commit c77f59f with the
  files of this work laid over it
  (`jobs/claude/charged_cell/runs_charge_option/`,
  `accept_charge_option_2.log`). Repeated 2026-12-31 with a serial
  and an MPI engine (two processes) built from commit 6856d36: the
  21 reference decks and the 9 charged decks give the total
  energies of the earlier runs to all eight printed decimals on
  both engines, and the edited deck and the deck without the tag
  stop on both (`accept_head_serial.log`, `accept_head_mpi.log`,
  `runs_head/`, `runs_head_mpi/` in that directory). Still to do:
  the install, at which every kept deck needs the tag
  (`jobs/claude/charged_cell/net_charge_tag.py add <deck>`).
- [ ] Q4. DESIGN and PSEUDOCODE for the warning on an odd number
  of electrons without spin polarization, and a spin-polarized
  repeat of the standing test (ARCHITECTURE 21.9, step 4).
- [ ] Q5. The correction of the electron count (ARCHITECTURE
  21.6). Decided in the force work, task F1 of
  `forces-and-stress.md`; this entry exists so that the standing
  test of ARCHITECTURE 21.8 is run on whichever remedy is chosen,
  and so that the water runs of the note are repeated to see
  whether the slope against 1/L returns to that of a point charge.
- [ ] Q6. Measure how much of a localized defect state the
  uncorrected fit misses, and whether a fuller set of fitting
  Gaussians reduces it (section 9 of the note). No run has been
  made.
- [ ] Q7. The quantities a run must report for finite-size
  corrections, and the Python layers that combine several runs
  (ARCHITECTURE 21.7; step 6 of 21.9). Not designed.
- [ ] Q8. Silicon cells of 216 atoms with one electron added and
  one removed. Held by the programmer until the derivation was
  done (2026-12-30); the note judges them worth their cost only
  after Q2 and Q5.
