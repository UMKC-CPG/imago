## ATOMIC BASIS DEVELOPMENT

The work of making a stable basis for every element (VISION
Principle 17, ARCHITECTURE 16). It begins with one-component
basis functions; the relativistic layers are not its subject. The
tasks that build the programs themselves were opened earlier under
the relativistic campaign and keep their numbers there: R14 (the
Grasp2K driver), R15 (the survey of charges), R16 (the parser and
the fitter) and R17 (where a finished basis is stored), all in
`relativistic-corrections.md`.

The entries below are the tests and judgments that decide how the
basis is made. They are to be planned together as one programme of
development and are not to be run one at a time as isolated
checks (the programmer, 2026-12-01).

Where the discussion stood on 2026-12-01, for the reader who
arrives here first:

- Compression of the numerical orbital before fitting is accepted,
  provided the amount follows from a physical argument that holds
  for the elements in general.
- The smallest exponent may come to follow from the size of the
  element instead of being 0.12 for all of them. Not decided.
- The fit is to be judged by the energy error of the fitted
  orbital as well as by the fit error itself.
- The charge of the ion for each unoccupied orbital is open.
- Tables of every surveyed orbital of C, Si and Fe at charges 0 to
  3, before and after a provisional cutoff, are in
  `jobs/claude/grasp_basis/charge_tables/tables.txt`. They show
  that a fit under 0.12 succeeds only for a mean radius of about 3
  Bohr or less whatever the element, that no charge up to 3 brings
  the second added shell under that, and that the charge still
  matters after a cutoff has been applied.

### The test programme

Agreed 2026-12-03. The plan lives here; ARCHITECTURE 16 receives
the conclusions as each stage delivers them. Every stage uses the
basis made from Grasp2K by the parser and fitter of R16 and no
other. The present basis of `makeBDB.py` and `contract` is not
used as a vehicle for any test, so that only one way of making a
basis is probed and changed at a time. The potential functions
stay as they are throughout (AB9 follows afterwards), so that two
compared runs differ in one thing only.

**Stage 0. Instruments.** Nothing is measured.

- R16 designed and coded (DESIGN 19, PSEUDOCODE 45) with the open
  quantities as inputs and nothing fixed in the program: the
  compression, the charge of the ion, the smallest exponent, the
  tolerance of the fit. Only their values wait on the stages
  below.
- A trial basis made by R16 reaches a calculation. This is the
  part of R17 the programme cannot do without. **Done 2026-12-04**
  (DESIGN 20, PSEUDOCODE 46): `makeinput.py -basisdb` accepts a
  fitted basis database, one directory per element holding the
  fitter's files, and copies the basis instead of running
  `contract`; no option was added. Unit tests in
  `src/tests/test_makeinput_fitted_basis.py`. Live check in
  `jobs/claude/grasp_basis/route_check/`: silicon through
  `-basisdb ../fitted_db` (`si_basisdb/`) gives inputs identical
  byte for byte to those of the hand-placed experiment
  (`si_fitted/`) and the same iterations (total energy -7.71417509
  Hartree in 5); the contraction route (`si_contract_regress/`)
  writes the same `imago.dat` as before the change. The release of
  a basis and the change of the default of `-basisdb` stay with
  R17 (DESIGN 20.8).
- The engine reports the conditioning of the overlap matrix at
  each k-point (AB13).
- The tags and the program that runs a basis over a selection of
  reference systems (AB10); the structures (AB11).

**Stage 1. The stability and cost map (AB3).** The smallest
exponent varied above and below 0.12, from about 0.20 down to
0.08 and no lower to begin with (ruled 2026-12-06; about 0.20,
0.16, 0.12, 0.10, 0.08, the values settled when the stage is
prepared). The limit is one of cost: on silicon in
`jobs/claude/basis_tests/si_two_bases` a basis fitted down to
0.02 took 57 times as long as one fitted down to 0.10 and
lowered the energy by 0.8 mHa. A smaller value is tried only
where this range leaves a question open: the energy still
changing at 0.08, or an element whose fit fails there. This is
with the compression and the charge held at one provisional
choice. On Level 1, including the three volumes of each elemental
solid, and with potassium and caesium brought forward for this
stage alone: their elemental metals and one compound of each with
a small anchor atom (systems to be chosen), because they tell a
limit on the exponent apart from a limit on the exponent times
the square of the neighbour distance. Measured: the smallest
eigenvalue of the overlap matrix, the integrals kept, the time,
the total energy, and whether the SCF converges. Delivers: where
the calculation fails and what the boundary follows.

**Stage 2. The tolerance of the fit (AB7).** Atoms only. A table
of fit error against the energy error of the fitted orbital, for
core, valence and unoccupied orbitals. Needs only R16, so it can
run beside Stage 1.

**Stage 3. Compression and charge (AB5, AB6, AB2).** A small grid
of compression against charge, inside what Stage 1 allows; the
anchors first, then Si and Fe. Measured: the total energy, the
conditioning, and the occupied energies settling from the minimal
to the full to the extended basis. Delivers: the tightest
compression whose cost in total energy stays under a limit that
is stated before the runs are made.

**Stage 4. Confirmation.** Level 2 with the chosen rule before
any element is called stable; then the comparison with
photoemission (AB8) with the basis fixed.

- [x] AB1. Choose the reference set of solids on which every test
  below is run: several kinds of bonding, small atoms and large
  ones. A judgment by the programmer. ARCHITECTURE 16.6 item 5.
  DECIDED 2026-12-02, now ARCHITECTURE 16.7: a calibration set
  and a validation set; three levels, Level 1 of 20 atoms or
  fewer; H, C, N and O settled first as anchors, so the first
  wave is H, C, N, O, Si, Fe; one library of structures shared
  with the initial-potential database. The systems of the first
  wave are listed there. Later waves are chosen as they come.
- [ ] AB2. Convergence with the size of the basis. On the reference
  set, with the minimal, full and extended bases: the occupied
  energies, the lowest conduction bands and the total energy.
  What must be seen is each quantity settling as the basis grows.
  The same comparison ranks two bases of equal size, the lower
  total energy being the better. VISION Principle 17.
- [ ] AB3. The smallest exponent. On the reference set, with the
  smallest exponent varied: the cost (integrals kept, time), the
  smallest eigenvalue of the overlap matrix, and the total energy.
  Decides whether the smallest exponent is one value or follows
  from the size of the element. ARCHITECTURE 16.6 item 5.
  The programmer's expectation (2026-12-02), not yet tested:
  exponents below 0.12 cannot be used in a solid, because the
  functions of neighbouring atoms become nearly linearly
  dependent. The test must therefore go below 0.12 and map where
  the overlap matrix fails, not only confirm that 0.12 is safe.
  To be examined in it: whether the limit is on the exponent
  itself or on the exponent times the square of the distance to
  the neighbour, which is what the overlap of two Gaussians on
  neighbouring atoms depends on. The two differ most for a large
  atom (AB4). The test needs a measure of the conditioning of
  the overlap matrix at each k-point (AB13). Stage 1 of the
  programme above.
  FIRST ROUND RUN 2026-12-06 in `jobs/claude/stage1/` (workspace
  `round1/`, table `round1/results.txt`): smallest exponent 0.20,
  0.16, 0.12, 0.10, 0.08 on ten first-tier systems of H, C, N, O
  and Si (diamond and silicon at three volumes, 3C-SiC,
  alpha-quartz, graphene, H2, N2, CH4, H2O, NH3); extended basis,
  default compression, added orbitals from the charge-2 ion.
  Seventy runs, seven minutes on one core, all converged.
  (a) Nothing fails anywhere in the range. (b) The conditioning
  estimate does not respond to the smallest exponent: diamond
  1.37e-4, 1.38e-4, 1.37e-4, 1.36e-4, 1.36e-4, and likewise
  every other system; it responds to volume (silicon 3.8e-5 at
  0.95, 8.0e-5 at 1.05). The expectation that exponents below
  0.12 make the overlap matrix fail is NOT borne out with these
  compressed orbitals. (c) The time of the integrals rises
  steeply: diamond 2.2 s at 0.20 to 21.3 s at 0.08, quartz 3.0 s
  to 22.3 s. (d) The total energy does not move steadily with
  the exponent; it scatters by 1 to 3 mHa for the two-atom cells
  and 11 mHa for quartz (nine atoms). The fits themselves differ
  by that much: each exponent gets a different number of terms
  and a different spacing from the fitter's search, and the
  energy errors of single orbitals run from 0.1 to 4 mHa. So
  this round measures the scatter of the fit, not the effect of
  the exponent on the energy; Stage 2 (AB7) bears on Stage 1
  more than was planned. Iron was left out: its fit fails at
  0.20, 0.16 and 0.08.
  SECOND ROUND RUN 2026-12-06 (workspace `round2/`, plan
  `plan_tight.toml`, bases `tight_<exponent>/`): the same seventy
  runs with every fit tolerance divided by ten, so that single
  orbitals are fitted to 0.03 to 0.17 mHa. All converged, seven
  minutes. The scatter of the total energy over the five
  exponents fell tenfold with the tolerance: diamond 0.19 mHa
  (was 2.1), silicon 0.08 (1.5), 3C-SiC 0.10 (0.9), quartz 1.1
  (11.1), graphene 0.13 (2.6), N2 0.28 (2.7), H2O 0.17 (1.7),
  CH4 0.12 (0.9). What remains is still not ordered by the
  exponent and is the size of the fit errors themselves.
  CONCLUSION OF THE TWO ROUNDS, for these compressed orbitals:
  between 0.20 and 0.08 the smallest exponent changes neither
  the conditioning nor, beyond about 0.1 mHa for each atom, the
  total energy; it changes the cost tenfold (diamond 2.2 s of
  integrals at 0.20, 22 s at 0.08). The tolerance of the fit is
  what the energy answered to. One limit on the large side:
  silicon's 5s cannot be fitted to the tight tolerance at 0.16,
  nor its 5s and 5p at 0.20, though the energy of the crystal
  did not notice (0.02 mHa). NOT TESTED: the same with the
  compression turned off, where the expectation of a failure
  below 0.12 was formed.
  THIRD ROUND RUN 2026-12-06 (workspace `round3/`, plan
  `plan_nocomp.toml`, bases `nocomp_<exponent>/`): the same
  seventy runs with the compression OFF and the tight tolerance
  kept. (The compression of rounds 1 and 2 was the fitter's
  default: every valence orbital times exp(-(r/r_cut)^4), r_cut
  twice the largest mean radius of the neutral atom's valence
  orbitals -- 3.0 Bohr for H, 3.5 C, 2.9 N, 2.5 O, 5.6 Si.) NONE
  of the twenty-five fits meets its tolerance, at thirty terms:
  the orbitals of the charge-2 ions reach 6 to 9 Bohr, hydrogen's
  13.5, and the 4p of C, N and O is fitted to 435-569 mHa at
  0.20 and still 5-14 mHa at 0.08. All were run with
  `--allow-failed-fit`. This is where the basis FAILS, and it
  fails at the LARGE end, not the small one: of seventy runs 13
  stopped in the secular equation (nine of them at 0.20), 15
  more "converged" to an absurd energy (CH4 -3775 Ha, diamond
  -71 Ha, graphene -3855 Ha), and one did not converge; the
  sound-looking results are nearly all at 0.10 and 0.08. Silicon
  alone is sound at all five. Two findings beyond the basis:
  (a) the conditioning estimate does NOT flag the bad runs --
  CH4 at 0.10 reports rcond 3.1e-4, better than a sound diamond
  run, with the kinetic energy sane and the ELECTROSTATIC energy
  -3770 Ha; where the breakdown enters is not yet found; (b) the
  engine reports "converged" on these, so an absurd energy
  passes for a result. Where the uncompressed runs are sound the
  conditioning is about 3e-6 for diamond against 1.4e-4
  compressed, and the energy 7 mHa lower.
  FIT SURVEY 2026-12-06 (`jobs/claude/stage1/fit_survey/`, fits
  only, no engine): C, O and Si; added orbitals from the 1+, 2+
  and 3+ ion; cutoff at 2, 3 and 4 times the valence radius and
  none; the five smallest exponents; default tolerance. (a) A
  fit succeeds when the mean radius of the most diffuse orbital,
  after compression, times the square root of the smallest
  exponent is below about 1.7; above it no number of terms
  helps. (b) The cutoff at 2 moves the occupied valence orbital
  energies by 33 (C), 59 (O) and 12 (Si) mHa; at 3 by 7, 11 and
  2; at 4 by 2, 3 and 1. (c) With the number of terms FIXED the
  error falls steadily (carbon, cutoff 3, smallest 0.12: 5.5 mHa
  at 12 terms, 1.4 at 16, 0.4 at 20, 0.02 at 24); the scatter of
  round 1 came from the search stopping at the first list that
  passes. (d) The charge of the ion sets the radius before
  compression (carbon 9.6, 7.0, 5.6 Bohr) and matters little
  after a cutoff at 2 or 3.
  UNEXPLAINED, in both rounds: NH3 is 15.6 mHa higher at 0.20
  and 0.16 than at 0.12, 0.10 and 0.08, where no other system
  shows a step. The inputs of the 0.16 and 0.12 runs differ only
  in the basis, and the difference is there at the FIRST
  iteration, before any self-consistency, and in one term: the
  exchange-correlation energy (-4.6065 against -4.6706 Hartree)
  with the kinetic and electrostatic terms agreeing to about a
  mHa. That points at how the engine evaluates the
  exchange-correlation energy and not at the basis; to be
  examined before the molecules are relied on.
  NH3 STEP TRACED 2026-12-06 (`jobs/claude/stage1/direct/`,
  `results_moved.txt`): it is the engine, not the basis. With
  the molecule moved 2 Angstrom away from the middle of its box
  the 0.16 basis gives -11.56006 Hartree, in line with -11.55996
  at 0.12; the values at 0.20 and 0.16 with the molecule in the
  middle (-11.5445) are the wrong ones. The seam: `exchCorr.f90`
  ends each ray of an atom's sampling mesh where it meets a
  neighbouring atom. It first moves each atom, singly, to its
  nearest lattice point, and then looks for neighbours through
  the list of lattice points of `lattice.f90`. An atom in the
  middle of the box is rounded upward, so the atoms of one
  molecule are sent to different corners: N to (1,1,1), the
  hydrogens to (1,1,0), (0,1,0) and (0,0,0). The third hydrogen
  finds the nitrogen only through the lattice point (1,1,1), and
  that point is NOT IN THE LIST at 0.20 and 0.16. The list keeps
  the points inside a sphere (1.54 and 1.62 cell edges there;
  (1,1,1) is 1.73 away), and then rescues a cell outside it if
  another corner of the cell is inside -- but `cellBorderCheck`
  tries only the corners in the positive directions, so the
  seven other corner cells are rescued and (1,1,1) alone is not.
  At 0.12 the sphere is 1.74 cell edges and holds all eight. (An
  emulation of the list gives the engine's own counts, 56 and
  64, and reports exactly this one lost neighbour; the limit of
  64 entries in `exchCorr.f90` plays no part.) Water's atoms go
  to corners no two of which differ by (1,1,1), so it is not
  touched. The integral and electrostatic routines are built
  differently: they take the nearest-image separation of each
  PAIR and add the list to that, and the sphere was sized for
  exactly that use, so the lopsided extra cells are surplus
  there and nothing is missing. At risk are large cells (cubic
  edge above about 13.4 Angstrom at 0.20): molecules in boxes,
  slabs with vacuum. It needs a task of its own in the engine
  chain. Water and methane give the same energy moved or not.
  The absurd energies of round 3 are a DIFFERENT fault: methane
  with the uncompressed 0.10 basis is -3776 Hartree in the
  middle and -31914 moved.
  ABSURD ENERGIES TRACED 2026-12-06 (`jobs/claude/absurd_energy/`;
  traced on H2, reproduced only for methane): two things
  multiplied. The uncompressed fits are sums of terms that nearly
  cancel -- one part in 7e14 for the hydrogen 2s at 0.10, with
  exponents spaced by a ratio of 1.06 and coefficients of
  millions -- and the engine's Boys function is good to eight
  digits for small arguments (BUG-034). The nuclear element of
  that orbital came out -0.409 where it is -0.0076. The worst
  cancellation of each basis file is in `cancellation_table.txt`:
  1e4 to 1e6 for the compressed bases of round 2 (silicon 1e8 at
  0.16 and 2e10 at 0.20), 1e11 to 1e17 for the uncompressed ones.
  The engine's part is AB21; the fitter's part is AB22.
  BASELINE WITH THE SHIPPED BASIS 2026-12-06 (same directory,
  `results_old.txt`; same settings, full basis): diamond
  -11.44849, silicon -7.76524, 3C-SiC -9.64263, quartz
  -108.50510, graphene -11.51217, H2 -1.07256, N2 -19.80552,
  CH4 -8.00312, H2O -17.13973, NH3 -11.68073 Hartree. The
  fitted bases of round 2 are HIGHER than this everywhere: by
  22 mHa for diamond, 52 silicon, 26 3C-SiC, 211 quartz, 45
  graphene, 14 H2, 61 N2, 58 CH4, 161 H2O, 121 NH3. The cutoff
  at twice the valence radius costs far more energy than the
  smallest exponent or the fit tolerance can recover.
- [x] AB4. A large atom (potassium or caesium) and oxygen run with
  the driver of R14, to learn whether an occupied valence orbital
  can itself be fitted under 0.12. Bears on AB3.
  RUN 2026-12-02 with default options and `--charges 0 1 2 3`:
  oxygen in `jobs/claude/grasp_basis/anchors/` (with AB12),
  potassium and caesium in `jobs/claude/grasp_basis/large_atom/`
  (62 of 66 runs converged). The answer is no: the neutral K 4s
  (mean radius 5.22 Bohr) fits with error 0.27 and the neutral
  Cs 6s (6.08 Bohr) with 0.38, against 0.05 for Fe 4s and 0.03
  for Si 3p. Tables for all seven elements are in
  `jobs/claude/grasp_basis/charge_tables/tables.txt`.
  OPEN, found on the way:
  (a) for K and Cs the driver builds charges 1 to 3 by removing
  3p or 5p electrons, since the rule counts that shell as
  outside the core. Whether an ion with a hole in that shell is
  a sensible source of basis orbitals is part of AB6;
  (b) K `q0_3d` and `q0_4p` stop inside `rmcdhf` ("Error in
  SUBROUTINE IMPROV, Convergence not obtained") from both first
  guesses; Cs `q0_7s` and `q1_8s` do not converge (orbital
  inconsistency 0.5), like Fe `q0_6s`;
  (c) Cs `q0_8s` is reported converged but has 9 sign changes
  where an 8s orbital has 7. Not examined.
- [ ] AB5. The compression rule: the physical length it refers to
  and the one number, the same for every element, that scales it.
  Set from AB2 and AB3 as the tightest compression whose cost in
  total energy stays under a stated limit. ARCHITECTURE 16.6
  item 5; feeds the design of R16.
  WHAT "COMPRESSION" SHOULD MEAN IS ITSELF OPEN (2026-12-16;
  measurements under AB22). The present cutoff throws away 80%
  to 98% of the higher added orbitals and scales the remnant up
  severalfold, and its edge is where the fits ripple. The
  programmer's remark: compression should change the region
  near the nucleus negligibly. Three directions were named.
  (1) Take each added orbital from a more highly charged ion, so
  that it is compact as Grasp2K gives it and little or nothing
  is cut; BEING EXAMINED FIRST, at his word
  (`jobs/claude/ab22/charge/`; this is also AB6).
  SET ASIDE, TO RETURN TO:
  (2) a cutoff factor that is exactly 1 out to a chosen radius
  and falls as a Gaussian beyond it, which a Gaussian basis can
  follow without ripples; it mends the edge but still discards
  most of a diffuse orbital;
  (3) a cutoff radius tied to each orbital's own size in place
  of one radius for the element, so that each loses a similar
  modest share; the higher orbitals then stay diffuse, which is
  what compression exists to prevent.
  Also set aside under AB22 the same day, behind this: a
  smallest allowed ratio between neighbouring exponents (an
  amendment to DESIGN 19.7 / 19.10, not written), since the
  floor that can be met depends on the compression.
- [ ] AB6. The charge of the ion for each unoccupied orbital.
  A judgment by the programmer on the tables named above and on
  what AB2 shows. ARCHITECTURE 16.6 item 1; continues R15.
- [ ] AB7. The tolerance of the fit stated as an energy error of
  the fitted orbital in its own atom, with a table relating that
  error to the fit error for core, valence and unoccupied
  orbitals. Feeds the design of R16.
- [ ] AB8. Occupied energies against photoemission measurements,
  with the basis held fixed: a report on what the method can and
  cannot do, never a means of adjusting the basis. Spin-orbit
  splittings of core levels serve R6 as well.
- [ ] AB9. The potential functions. Their smallest exponents in
  `src/data/elements.dat` were set by hand, element by element,
  and run from 0.08 to 0.3. Bring them under VISION Principle 17
  by a stated procedure. Later than the orbital basis; needs its
  own ARCHITECTURE section.
- [x] AB10. The tags of a reference system in the curation
  manifest (set, level, elements served, kind of bonding), and
  which program runs the basis tests on a selection of them. An
  amendment to DESIGN 5.7, then ARCHITECTURE 8.5 checked against
  it. ARCHITECTURE 16.6 item 6.
  DESIGN 22 and PSEUDOCODE 48; DESIGN 5.7 rule 12. Ruled
  2026-12-05 and 2026-12-06: the tags are one table,
  `[reference_solid.basis_development]`, with the keys `role`,
  `cost_tier`, `tests_basis_of` and `chemical_setting`, at manifest
  schema version 3 (version 2 is still read); the program is
  `basis_gen.py` (first named `basis_tests.py`; renamed
  2026-12-06 because it serves the making of a basis and not
  only the testing of one), a client of kaleidoscope that takes
  a plan.
  CODED 2026-12-06: the tags (`curation_manifest.py`); two
  libraries cut from the producer (`reference_structures.py`,
  `reference_runs.py`); a time limit and a verboseness for one run
  (`imago.py -timelimit`, `-verboseness`, status `TIMED_OUT`); a
  warning for a failed fit (`makeinput.py`); the runner. Test
  suite: 1701 pass.
  CHECKED live in `jobs/claude/basis_tests/` on silicon, two
  atoms, with the engine of AB13 in an overlay bin (`bin/`), one
  core, dispatched `local` inside a batch job:
  1. `si_two_bases`: bases fitted down to exponent 0.02
  (`jobs/claude/overlap_cond/fitted_0.02`) and 0.10
  (`fitted_0.10`), volumes 0.95, 1.0 and 1.05. Six rows, all
  converged. A run made by hand of the 0.10 basis at the stated
  volume (`hand_s0p10`) has the same input files byte for byte,
  the same energy (-7.71268368) and the same `rcond`
  (5.5398E-05).
  2. The same plan again: "6 to reuse, 0 to run", the same table.
  3. `si_limit2`: with a limit of 30 s the 0.10 run finishes (3 s)
  and the 0.02 run (about 165 s) is `timed_out`, its row naming
  the stage (Electronic Potential Integrals) and no engine
  process left. With a limit of 20 minutes: "1 to reuse, 1 to
  run", and the row is filled with the energy of check 1
  (-7.71348886). (`si_limit` is a first attempt whose limit was
  longer than the run; it shows nothing.)
  SEEN, for Stage 1: the 0.02 basis costs 60 times the 0.10 basis
  (179 s against 3 s, all of it in the integrals) and changes the
  energy by 0.8 mHa and `rcond` in the fourth figure. The
  valence dimension is 26 for both: the basis functions are the
  fitted orbitals, so the smallest exponent changes how each is
  built and not how many there are.
  NOT TRIED: a time limit under `mpirun` or `srun`; a dispatch to
  kaleidoscope's cluster shapes (PSEUDOCODE 48.12).
- [ ] AB11. The structures of the first wave brought into the
  library: database numbers for the crystals, structure files for
  the molecules, the layer, the slab and the nanotube. Atom counts
  and space groups in ARCHITECTURE 16.7 confirmed against each.
  THE SIXTEEN CRYSTALS ARE IN (2026-12-06):
  `src/data/curation/reference_systems.toml`, installed into
  `share/curation/`, made with `cod_fish.py pin` (through the
  mirror, PSEUDOCODE 11.8) and `expand_manifest.py`; each atom
  count confirmed after conversion in
  `jobs/claude/first_wave/pin/convert`. Quartz needed the
  converter repaired (PSEUDOCODE 11.9). THE TEN HAND-BUILT
  STRUCTURES ARE IN (2026-12-06), in
  `src/data/curation/hand_built/`: H2, N2, O2, CH4, H2O, NH3,
  benzene, SiH4, each in a cubic 15 Angstrom box at the geometry
  the programmer approved; graphene; and an unreconstructed
  Si(100) slab of twelve layers. Each was read back by the
  skeleton reader and its bond lengths checked
  (`jobs/claude/first_wave/hand_check`). O2 is tagged magnetic
  and held for AB15. Twenty-six systems: fifteen in tier 1,
  eleven in tier 2. OPEN: the carbon nanotube, postponed by the
  programmer; the k-point density and SCF threshold in the
  manifest's `[defaults]` (60 and 1e-6), accepted by the
  programmer on 2026-12-06 as a starting point and to be
  loosened if the runs prove slow -- the aim is many quick
  rounds of adjust and retry, not one careful pass; whether
  Gaussian integration
  with that density is what a molecule in a box should be run
  with, which no run has yet tried; and an install, without
  which `share/curation/` does not hold the manifest.
- [x] AB12. Nitrogen run with the driver of R14 at charges 0 to
  3, as carbon was (oxygen is in AB4). The anchors need it.
  RUN 2026-12-02 in `jobs/claude/grasp_basis/anchors/` with
  oxygen: 42 of 42 runs converged. Nitrogen and oxygen follow
  carbon: the 3s and 3p fit under 0.12 from charge 2 (errors
  0.008 to 0.024), the 4s and 4p at no charge up to 3.
- [x] AB13. The engine reports the conditioning of the overlap
  matrix at each k-point. Today it reports only the error code of
  the solver when the solution fails outright (`solveZHEGV` in
  `interfaces.F90` and its real counterpart); nothing says how
  near a calculation is to that. An engine change: DESIGN and
  PSEUDOCODE first, with the seam inventory, and the ELPA path
  and the valence-only dimension (the overlap after the core is
  orthogonalized out) both covered. Stage 0.
  DESIGN 21 and PSEUDOCODE 47. Ruled 2026-12-05: LAPACK's
  estimate of the reciprocal condition number, printed under the
  `detail` category of `IMAGO_VERBOSENESS`, and one warning line
  in any run below a provisional limit of 1.0e-8.
  CODED 2026-12-05 and checked in `jobs/claude/overlap_cond/`
  with engines built there (`build_serial`, `build_mpi`), on
  silicon, two atoms, valence dimension 26, tests numbered as
  DESIGN 21.7:
  1, 2. `src/tests/test_overlap_rcond.py`, 33 tests, pass.
  3. `si_new`, `si_detail`: the report appears once, only with
  `detail`; the iteration file is identical to the production
  engine's (`si_old`). Worst `rcond` 9.9e-5 at k-point 2.
  4. `si_mpi_detail`, eight k-points dealt among four ranks: the
  same numbers as serial.
  5. `si_gamma_serial`, `si_gamma_mpi`: the collective ELPA solve
  on four ranks reports 6.3059e-4, as the serial run does;
  `si_gamma_mpi_normal` prints nothing.
  6. `si_detail` with `-sybd`: the band path reports its own 296
  k-points. A stage that runs the self-consistent solve again at
  iteration 1 reports again each time.
  7. The stored overlap of `si_detail` read with numpy: norm and
  exact reciprocal condition number agree with the engine to all
  five printed digits at all eight k-points, and the smallest
  eigenvalue lies within the bounds of DESIGN 21.2.
  8. NOT DONE: no run has yet fallen below the limit, so the
  warning has not been seen to print in a run. Silicon squeezed
  to a lattice constant of 1.5 Angstrom reached 2.1e-8
  (`si_warn_d_1.5`); two attempts to go lower (`si_warn_1.3`, and
  `si_fit_0.005` with a fitted basis down to exponent 0.005)
  were stopped unfinished for their cost. Stage 1 (AB3) will
  cross the limit as a matter of course; confirm the warning
  there.
- [ ] AB14. The exact smallest and largest eigenvalue of the
  overlap matrix at each k-point, as an option beside the estimate
  of AB13. AB3 is worded for the smallest eigenvalue and other
  codes quote it; the estimate bounds it only within a factor of
  the square root of the valence dimension. It costs a second
  eigenproblem and a second full matrix for each k-point (DESIGN
  21.8), so it must be asked for. Not designed: how it is asked
  for, and whether the collective ELPA path can supply it. Wanted
  if Stage 1 finds the estimate too coarse, or for comparison
  with another code.
- [ ] AB15. A run setting for spin in the curation manifest, so
  that ferromagnetic bcc iron can be run as ARCHITECTURE 16.7
  lists it. The first version of the basis test runner leaves
  iron out and serves H, C, N, O and Si (DESIGN 22.9 item 8). Not
  designed; how `makeinput.py` and the producer treat spin today
  has not been read thoroughly.
- [ ] AB16. The engine reports the number of integrals kept by
  the cutoff, the measure of cost AB3 asks for. Until then the
  runner records the time of the integral stages in its place
  (DESIGN 22.9 item 9). An engine change with its own DESIGN and
  PSEUDOCODE.
- [ ] AB18. A writer in `structure_control.py` that writes a
  skeleton back with its space group and cell choice kept, so
  that `basis_gen.py` can make its volume-scaled copies through
  the library and stop finding the lattice line itself
  (PSEUDOCODE 48.7, where the remnant is described and checked
  against the real reader). Also met there: the skeleton reader
  takes a keyword found inside the title block, so a title line
  whose first word is `cell` stops the reading. To be repaired
  in the one reader, if at all.
- [ ] AB19. `cif2skl.py` accepts a wrong structure when a
  special-position coordinate is printed more than 1e-3 off
  (a third as `0.33`): ASE and the skeleton reader both keep
  the atom twice, agree, and quartz converts to twelve atoms
  with nothing said (PSEUDOCODE 11.9). Give the check an
  independent count -- the CIF's formula with its number of
  formula units, or the multiplicity column -- and refuse a
  disagreement. Affects the potential database's producer as
  much as the basis work. Until then, confirm the atom count
  of every converted structure by eye, as was done for the
  first wave.
- [x] AB20. Repair the neighbour search of the
  exchange-correlation mesh (BUG-033 of
  `dev/campaigns/debug.md`): DESIGN 23, PSEUDOCODE 49. Found by
  AB3. Coded, committed (`b1a20cd`) and installed 2026-12-06; all
  five checks of PSEUDOCODE 49.5 pass in `jobs/claude/xc_ray/`
  (the ledger entry lists them). Energies of molecules from
  rounds 1 to 3 with a smallest exponent of 0.20 or 0.16 were
  computed before the repair; only ammonia is known to change.
- [ ] AB17. When AB10 closes, list what the basis test runner had
  to copy or imitate from `build_initial_potentials.py`, and
  decide from that list whether the producer is to be turned
  round into a general program with the potential database as one
  use of it (DESIGN 22.9 item 11). An ARCHITECTURE question.
- [x] AB21. Repair the Boys function of the nuclear potential
  integrals (BUG-034, and with it BUG-014, of
  `dev/campaigns/debug.md`): DESIGN 24, PSEUDOCODE 50. Found by
  AB3. The routine is written by the generator
  `osrecurintg.py`, so the repair is made there and
  `gaussIntegrals.f90` is regenerated whole. Ruled 2026-12-06:
  a table written by the generator. Agreed, coded, regenerated
  and checked 2026-12-08 (DESIGN 24.12): the absurd energies
  are gone and nothing moves with the shipped basis. Committed
  (`a1b2cbc`) and both engine flavors reinstalled the same day;
  the installed engines pass the tests and repeat the energies.
  Left open beside it: BUG-036 (the generator's own test
  program cannot run). The update of the engine does not
  replace files in `.imago/`: the programmer copied the new
  `osrecurintgrc.py` there by hand, after which the installed
  generator runs. Measurements in
  `jobs/claude/boys_fix/`.
- [ ] AB22. A limit in the fitter on how far the terms of a
  fitted orbital may cancel, and on what the eight digits of a
  coefficient in the basis file can carry; today a fit whose
  terms cancel to one part in 1e14 is written and used. Found
  with AB21 (the tables of `jobs/claude/absurd_energy/`). An
  amendment to DESIGN 19 and PSEUDOCODE 45; not designed. (That
  the engine reports a run with an occupied level at -43
  Hartree as converged was first listed here; it is the
  engine's matter and is now D25 of `design.md`.)
  FIRST LOOK 2026-12-08 (`jobs/claude/ab22/`, `survey.txt`,
  `survey_shipped.txt`, `probe_*.txt`). The cancellation factor
  of an orbital is the sum of the magnitudes of the terms of its
  norm over the norm. The basis Imago ships: 1 to 9 for occupied
  orbitals, at most 1e3 for unoccupied ones, with a ratio of 2
  between neighbouring exponents. The compressed fits of Stage
  1: 6e4 to 2e10 with ratios of 1.09 to 1.19; the uncompressed
  ones up to 5e17. The cause is the spacing: the same
  compressed orbitals refitted with evenly spaced lists give
  about 1e2 at a ratio of 2, and there the fits fail (silicon
  5s 318 mHa and a wrong number of sign changes). Neither the
  cutoff on small singular values (`rcond`, 1e-12 to 1e-4) nor
  a gentler compression (power 2 or 3) changes this.
  RECORDED 2026-12-08 (`1b865e7`): the fitter writes the factor
  of every orbital to the fit record and prints it (DESIGN 19.9
  measure 7). THE PROGRAMMER'S RULINGS that day: record it and
  decide nothing by it yet; if anything is done about
  cancellation, the first step is a limit on the spacing by
  construction; no penalty on the size of the coefficients;
  every orbital, added ones included, stays a fit of a Grasp2K
  function (an atom solved in the Gaussian set was considered
  for the added orbitals and set aside, since it would need a
  relativistic solver to give four-component functions).
  ONE CLASS AT A TIME, RUN 2026-12-08, read 2026-12-16
  (`jobs/claude/ab22/classes/`, `analysis.txt`; job 20120813,
  252 runs, all converged). The ten systems of Stage 1 at
  smallest exponents 0.20, 0.16, 0.12 and 0.10, compressed, with
  the limits of one class of orbital loosened from the tight
  values of round 2 to the defaults while the other two stay
  tight. Energy above the all-tight basis, mean over the four
  exponents, in mHa, for core / valence / added loosened and
  for all three at the defaults: diamond 0.3 / 0.5 / 0.0 and
  2.2; silicon 0.8 / 0.0 / 0.2 and 0.7; 3C-SiC 0.6 / 0.2 / 0.4
  and 1.7; quartz 1.1 / 3.3 / 2.7 and 10.8; graphene 0.2 / 0.5
  / 0.0 and 2.4; N2 -0.2 / 0.2 / -0.1 and 1.9; CH4 0.1 / 0.2 /
  0.1 and 1.0; H2O 0.1 / 0.6 / 0.0 and 1.3; H2 nothing. Added
  orbitals at fit error 0.05 with no energy limit: quartz 14.3,
  3C-SiC 2.2, the rest under 1. Energy differences between
  volumes (diamond, silicon) move by 0.05 mHa or less. For
  scale, the all-tight fitted basis is 21 to 203 mHa ABOVE the
  shipped basis on these systems.
  What it shows: (a) loosening the added orbitals to the
  default limits costs next to nothing; (b) no one class
  carries the loss of the all-default basis; (c) LOOSENING DOES
  NOT WIDEN THE SPACING -- the smallest ratio stays near 1.1 in
  every set and the worst factor for silicon falls only from
  2e10 to 5e8. The close spacing comes from how the search
  builds its lists, so a limit has to be imposed by
  construction.
  Beside it: the 0.12 runs of rounds 1 and 2 repeated on the
  engine with the Boys function repaired agree with the old
  ones to 4e-7 Hartree. NOT EXPLAINED: ammonia at 0.20 and 0.16
  in rounds 1 and 2 is 15 mHa above every run of this test
  (-11.5445 against -11.5601); ammonia is left out of the
  figures above.
  A SMALLEST ALLOWED RATIO, TRIED 2026-12-16
  (`jobs/claude/ab22/spacing/`, `spacing_probe.py`, `probe_*.txt`;
  fits only, smallest exponent 0.12, core and valence at the
  tight limits, added at the defaults). The fitter's own search
  with one rule added: a trial list whose closest pair of
  exponents has a ratio below the floor is not tried. Every one
  of H, C, N, O and Si passes up to a floor of 1.30, with 22 to
  28 exponents and a worst factor of 8e3 to 5e4 (without the
  rule: 3e4 to 4e5, silicon 1e10). At 1.35 oxygen fails (its
  1s, 0.4 mHa against 0.1, at the limit of thirty terms); at
  1.40 nitrogen and silicon too; at 1.45 and above no allowed
  list for H, C, N or O is free of a wrong number of sign
  changes. At a floor of 1.5 those fits are otherwise good
  (hydrogen: fit errors under 0.007, energy errors under 0.6
  mHa) and the extra sign changes are ripples of 0.1% to 4% of
  the largest value, lying beyond the cutoff radius (hydrogen:
  cutoff 3.0 Bohr, ripples at 4.7 and 5.5). So a floor that
  would bring the factor to the 1e2-1e3 of the shipped basis
  (ratio 1.75 to 2) is out of reach while the orbitals are
  compressed as they are.
  WHAT THE CUTOFF DOES TO EACH ORBITAL, MEASURED 2026-12-16
  (`jobs/claude/ab22/compression_effect.py`). The cutoff factor
  is near 1 at the nucleus, but the orbital is then scaled up
  to unit norm, everywhere. Occupied valence orbitals lose 0 to
  6% of their norm and are scaled by 1.05 to 1.13. Added
  orbitals lose most of themselves: silicon 4s 23%, 4p 41%, 4d
  71%, 5s 84%, 5p 83%; carbon 3s 49%, 4s 86%; hydrogen (added
  orbitals from the neutral atom) 2s 93%, 3s 98%, 2p 81%, 3p
  95%; and what remains is scaled by 1.5 to 7.6. After it the
  higher orbital is the SMALLER one: silicon 5s has a mean
  radius of 3.02 Bohr against 3.54 for 4s; hydrogen 2s 1.13
  against 1.21 for 1s. The programmer's remark of that day:
  compression should leave the region near the nucleus
  negligibly changed. The form of the compression is task AB5.
  ADDED ORBITALS FROM THE CHARGE-3 ION, AND ONE ADDED SHELL IN
  PLACE OF TWO, TRIED 2026-12-16 (`jobs/claude/ab22/charge/`;
  `<variant>/<element>/probe.txt` for the extended basis,
  `fb_<variant>/...` for the full basis; fits only, C, N, O and
  Si from the runs that exist, smallest exponent 0.12, same
  limits as the ratio test above; hydrogen has no ion that
  holds an electron). Extended basis (two added shells): charge
  3 with the present cutoff behaves as charge 2 does; with the
  cutoff at three times the valence radius C, N and O pass
  only with close spacing and silicon not at all; with no
  compression nothing passes (factor 5e11 to 9e13); at a
  smallest ratio of 1.5 or 2 NOTHING passes in any variant, and
  every failure is in the SECOND added shell (4s, 4p; silicon
  5s, 5p), which even at charge 3 is 5.5 to 7.3 Bohr in mean
  radius. Full basis (the first added shell only -- which is
  all that the crystal runs of Stage 1 and of this task used):
  with no limit on the spacing the worst factor is 8e2 to 6e3
  for the Stage 1 definition, against 2e4 to 7e4 with two
  shells; charge 3 with the cutoff at three times the valence
  radius passes for C, N and O at a smallest ratio of 1.5 (17
  to 21 exponents, factor 30 to 70; nitrogen's list has ratio
  1.91); at a ratio of 2 nothing passes, by small margins for
  C, N and O (first-shell added orbitals at 0.026 to 0.037
  against 0.02). Silicon is the hard one: at 1.5 with the
  present cutoff it fails only on 3s and 3p against the TIGHT
  valence limit (fit error 0.001 and 0.003 against 0.001); with
  the wider cutoff its 4s and 4p fail (0.04 to 0.06).
  What it shows: the second added shell is what forced the
  close spacing; with one shell, a higher charge and a wider
  cutoff the factors of the shipped basis are within reach for
  C, N and O. Not yet run in a crystal.
  THE REACH OF THE BASIS, AND FITS ROUGH AT A DISTANCE,
  2026-12-16 (`jobs/claude/ab22/tail/`, `weighted/`). One
  function r^(l+1) exp(-a r^2) of the smallest exponent 0.12
  peaks at 2.0 Bohr (s), 2.9 (p), 3.5 (d); nothing in the basis
  peaks farther out without differences of functions. Outermost
  peaks as Grasp2K gives the orbitals: occupied ones inside
  that reach; the first added shell at charge 3 at 2.4 to 4.4
  Bohr; the second at 5.1 to 8.0; hydrogen's (neutral atom
  only) 4.2 to 13. THE SHIPPED BASIS, measured the same day
  (`survey.py` on Al from `jobs/max/ti2alc`, Si, C, H): ratio 2,
  factors 1 to 4 for occupied orbitals, 3 to 200 for the first
  added shell, 10 to 900 for the second; its added functions
  peak at 3.6 to 4.8 Bohr, and its second shell has a SMALLER
  mean radius than its first (Al 5s 2.4 against 4s 3.3). The
  programmer's rulings: cancellation is not ruled out, the
  shipped basis uses it; be more accepting of a rough fit at a
  distance so that the exponents need not be close; and the
  higher function being the more compact one is a defect of
  the physics that was accepted before and should be avoided
  if it can be.
  A candidate tail rule (`gaussian_tail.py`, nothing fitted):
  leave the orbital alone out to where its own decay becomes
  slower than that of the most diffuse Gaussian and continue it
  as that Gaussian. For occupied orbitals the join is at 4.0 to
  5.1 Bohr and the orbital is rescaled by 1.000 to 1.021
  (present cutoff: 1.05 to 1.13). It has no join for an orbital
  whose outer peak is beyond the reach.
  Distance-weighted fits (`weighted_fit.py`, `weighted_fit.txt`):
  orbitals NOT compressed, added ones from charge 3, one evenly
  spaced list from 0.12 to 1e5 at ratio 2.05, the fitter's
  routine given the weight 1 / (1 + (r / r_w)^8). Plain fit /
  r_w = 4 Bohr, energy error of the fit in mHa: occupied C 2s
  0.1 / 0.1, 2p 1.0 / 0.6; O under 0.1; H 1s 1.0 / 0.6; Si 3s
  2.9 / 1.0, 3p 17 / 6. First added shell: O 3s, 3p 0.3 / 0.2;
  C 3s 11 / 4, 3p 4 / 2; Si 3d 0.2, 4s 189 / 59, 4p 163 / 50
  (4p has the right sign changes only with the weight).
  Factors 1 to 20 (Si 4s 3e2). Second shell and hydrogen's
  added orbitals: hundreds to thousands of mHa and wrong sign
  changes, weight or no weight. So with one added shell from
  charge 3, C and O fit at the spacing of the shipped basis
  with NO compression and less cancellation than it has; the
  weight helps two- to fourfold but does not rescue an orbital
  whose outer lobe is beyond about twice the reach.
  FITS JUDGED BY ENERGY AND NODES, AND THE FIRST CRYSTAL RUNS
  OF AN UNCOMPRESSED BASIS, 2026-12-17
  (`jobs/claude/ab22/energy_nodes/`, `make_bases.py`,
  `make_bases.out`; runs in `runs/`, job 20194553). The fitter
  as it stands: no compression, one added shell from charge 3,
  an evenly spaced list from 0.12, the largest exponent tried
  at nine values for each element, limits on the energy error
  only (core 0.1, valence 1, added 5 mHa) and on the sign
  changes. At a ratio of 2.0: O and N pass (19 exponents,
  largest 3e4, factors up to 7); C fails on its 3s alone (9.9
  mHa) and passes at 1.6; Si fails at every ratio (4s and 4p 88
  to 161 mHa, 3p 14 to 16), so spacing is not what silicon
  lacks. The largest exponent matters to the 1s only: silicon
  8.95 mHa at 1e4, 0.13 at 1e5; carbon 0.13 and 0.00.
  Crystal runs, total energy against the shipped basis (and the
  compressed tight basis of Stage 1 at 0.12): diamond +16.0 mHa
  at ratio 2.0, +17.1 at 1.6 (compressed +20.9); graphene -27.1
  and -25.2 (compressed +43.6); N2 -137.2 and -137.5
  (compressed +60.0). Diamond relative to its middle volume:
  +3.30 / -0.21 mHa at 0.95 / 1.05 (shipped +2.67 / +0.46).
  READ WITH CARE: the engine's iteration record gives the
  number of electrons the fitted density fails to hold
  (`electronDiff`, potentialUpdate.F90). For diamond it is
  0.0014 of 8 with every basis, so that comparison is sound:
  removing the compression recovers 5 of the 21 mHa and no
  more. For graphene it is 0.18 (shipped 0.12) and for N2 0.28
  of 10 (shipped 0.12, compressed 0.24), so those totals are
  not comparable between bases and the large negative numbers
  are not evidence of a better basis. NOT EXPLAINED: what the
  remaining 16 mHa of diamond is.
  DIAMOND'S 16 mHa TRACED BY SWAPPING ORBITALS, 2026-12-17
  (`jobs/claude/ab22/swap/`, `make_swaps.py`; runs in `runs/`,
  job 20195560). Carbon's Grasp2K orbitals fitted on the
  SHIPPED list of exponents (twenty, 0.12 to 5e4), so that
  single functions can be exchanged with the shipped ones in
  one file. Diamond, total energy against the shipped basis in
  mHa: every function fitted +16.5; the 1s alone taken from the
  shipped basis +3.0; 1s, 2s and 2p shipped with the fitted 3s
  and 3p -2.2; 1s, 2s, 2p fitted with the shipped 3s and 3p
  +22.5; a file assembled wholly from shipped functions 0.0 (it
  repeats -11.44849, so the assembly is sound). So 13.5 of the
  16.5 mHa is the 1s CORE function, about 5 more the occupied
  2s and 2p, and the fitted added shell is the better of the
  two by 2 to 6 mHa. The 1s moves the energy differences
  between volumes by 0.2 mHa only; it is nearly a constant for
  each atom. The density is held equally well in all five
  (0.0013 to 0.0014 electrons missing). NOT ESTABLISHED: why.
  The fit of the 1s is good to 0.01 mHa in its own atom, so it
  is the orbital and not the fit. A likely reason, not tested:
  Grasp2K solves the atom by the Dirac-Fock method and the
  engine and the shipped basis use the local density
  approximation, so the Grasp2K core is not the core the
  engine's own equations would give.
  THE SAME SWAP FOR SILICON, 2026-12-20 (`make_swaps_si.py`,
  runs in `swap/runs_si/`, job 20221733; shipped list of
  twenty-one exponents, 0.12 to 2e5). Silicon crystal, total
  energy against the shipped basis in mHa: every function
  fitted +43.4; the 1s alone shipped +44.3; 1s, 2s and 2p
  shipped -15.0; those and the 3s, 3p shipped -8.2; 1s to 3p
  fitted with the shipped 4s, 4p, 3d +78.0; a file assembled
  wholly from shipped functions 0.0. So the core carries 58
  mHa, more than the whole gap, and it is the 2s and 2p that do
  it: the 1s changes nothing (0.9 mHa, the other way). In both
  elements it is the OUTERMOST core shell. With the shipped
  core, the fitted occupied and added functions give an energy
  15 mHa BELOW the shipped basis, although on this widely
  spaced list the fitted 3p, 4s and 4p miss their own limits
  badly (17, 196 and 165 mHa; the 4p with wrong sign changes).
  The core's effect is less of a constant than in carbon: it
  changes the energy difference between volumes 0.95 and 1.05
  by 1.6 mHa. The electrons the fitted density fails to hold
  are 0.09 to 0.10 in every one of the six, the shipped basis
  included, and the core swap does not change that number
  (0.0890 to 0.0889), so the 58 mHa is a comparison at equal
  quality of the density. The explanation above is still not
  tested directly; what would test it is a core from the local
  density approximation fitted the same way.
  THAT TEST, 2026-12-20 (`jobs/claude/ab22/ldacore/`,
  `lda_core.py`, `lda_core.txt`; runs in `runs/`, job
  20222072). The potential of the local-density atom behind
  the shipped basis (`share/atomicBDB/si/numericalPot.dat`,
  read only) was solved for 1s to 3p by a script of the task's
  own; its orbital energies repeat those atomSCF printed to
  2e-7 Hartree. RESULT: THE EXPLANATION HOLDS. (a) The shipped
  1s, 2s, 2p ARE the local-density orbitals (one minus the
  overlap below 1e-8). (b) The Grasp2K core is more compact:
  mean radius 1s 0.1111 against 0.1120 Bohr, 2s 0.561 against
  0.573, 2p 0.535 against 0.540. (c) In the local-density
  potential a Grasp2K core orbital lies above the true one by
  9.1 (1s), 3.7 (2s) and 1.0 (2p) mHa for each electron, which
  is 63 mHa for the ten core electrons of two atoms; the
  crystal gave 58. (d) The local-density core orbitals fitted
  by the fitter's own routine on the same list, with the
  Grasp2K fits for all the rest, give the crystal -15.1 mHa
  against the shipped basis, the same as the shipped core
  (-15.0). So the gap is the difference between a Dirac-Fock
  and a local-density core and nothing else. Two notes. The
  1s swapped ALONE changed nothing although it carries the
  largest share in (c): a 1s and a 2s of different origin are
  not orthogonal to one another, so swaps of single core
  functions are not clean and only the whole core's number is
  to be trusted (this applies to carbon's 1s too, which is its
  whole core and therefore sound). And the shipped 3s and 3p
  are NOT the free atom's local-density orbitals (3p mean
  radius 2.63 against 2.82 Bohr). OPEN, for the programmer and
  above this task: where the core is to come from.
  A RULE THAT ADJUSTS THE GRASP2K ORBITALS (the programmer's
  suggestion, 2026-12-20), first probe: `ldacore/scale_probe.py`,
  `scale_probe.txt`. The simplest rule, a uniform stretch
  sqrt(s) P(s r) with the best s for each orbital of C, O, Si:
  s runs from 0.965 to 1.004 with no evident pattern; it
  removes two thirds to four fifths of the cost of the 1s and
  of silicon's 2s, and makes the 2p orbitals and the occupied
  valence orbitals slightly WORSE in energy. Silicon's core
  cost falls from 32 to 14 mHa for each atom. A uniform
  stretch is therefore not the rule; the difference between
  the two kinds of orbital changes with radius.
  LETTING THE ENGINE SOLVE FOR THE CORE (makeinput `-nocore`),
  2026-12-20: `jobs/claude/ab22/nocore/runs/`, job 20224750,
  six runs, all converged. Silicon crystal with the core
  functions kept in the equations: shipped basis -576.04733,
  all-Grasp2K fitted basis -576.01521 Hartree, the fitted one
  32.1 mHa ABOVE. With the core held fixed it was 43.4 above,
  and with a local-density core 15 below; so the engine
  recovers about 11 of the 58 mHa by itself. One contracted
  function for each core orbital does not give the core the
  freedom to change its shape. `-nocore` as it stands is
  therefore not a way round the question of the core's source.
  (Electrons the fitted density fails to hold, under
  `-nocore`: 0.050 shipped, 0.029 fitted.)
