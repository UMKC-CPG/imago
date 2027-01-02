## 49. The Near-Edge Spectrum: Two States, One Basis

**Status: written 2027-01-01, from a reading of the code as it
stood on that day and from the failed and bypassed runs in
`jobs/claude/xanes/`; revised the same day on where the second
set of file handles lives and on `update_pacs` (49.6, 49.8).
49.1 to 49.9 are coded (PSEUDOCODE 80.1 to 80.7); 49.10 was
added afterwards and is coded too (PSEUDOCODE 80.8).**

This section defines how Imago computes an X-ray absorption
near-edge spectrum (XANES; the same calculation gives the
electron energy-loss near-edge spectrum, ELNES). The job is
called PACS in the code, for photo-absorption cross section.

### 49.1 What Is Computed

An X-ray photon lifts one core electron of one atom, the
**target atom**, into an empty state. The spectrum is the rate
of that event as a function of the photon energy. Three
ingredients decide it.

**The initial state is a core orbital of the crystal before
the photon arrives.** It is an eigenstate of the ground state.

**The final states are the empty states of the crystal with the
core hole present.** Once the electron has left the core, the
other electrons feel one unit less of screening near the target
atom and rearrange. The empty states are pulled down and
reshaped near that atom. A spectrum made from ground-state
empty states misses this and is wrong near the edge, where it
matters most. So a second self-consistent calculation is made
in which the core orbital of the target atom holds one electron
less and the lowest empty state holds one more. It is called
the **core-hole state** below.

**The strength of each transition is the momentum matrix
element between the two:**

```
M(f, i, k) = < psi_f(core-hole state, k) | p | psi_i(ground state, k) >

strength(f, i, k) = |M(f, i, k)|^2 * (1 - occupation of f)
```

The initial and the final state come from two different
calculations. That is the whole of the method, and it is why
two sets of wave function coefficients are needed: the occupied
core state of the ground state, and the unoccupied states of
the core-hole state.

**The energy of the edge is a difference of total energies, not
of orbital energies.** An orbital energy is not the energy
needed to remove the electron; the rearrangement of the other
electrons changes it by many electron volts for a core level.
The difference between the total energy of the core-hole state
and that of the ground state includes the rearrangement. So the
spectrum is computed on the scale of orbital energy differences
and then moved rigidly, so that its lowest transition sits at
the total-energy difference:

```
edgeEnergy  = E_total(core-hole state) - E_total(ground state)
orbitalDiff = minimum over k of
                 E(lowest final state, k) - E(highest initial state, k)
energy of a transition = E_f - E_i + (edgeEnergy - orbitalDiff)
```

### 49.2 Both States in One Directory and One Basis

`makeinput.py -xanes` writes one directory of input for each
target atom. In it the target atom is a type of its own, and
**its core orbitals are kept in the basis** and are not removed
by orthogonalization as the core orbitals of every other atom
are. They have to be: the core-hole state needs the core orbital
as a state whose occupation can be lowered, and the matrix
element needs it as a state with coefficients.

Both calculations are made in that directory, from the same
`imago.dat` and `structure.dat`. Three things follow, and the
method depends on each.

- **The two sets of coefficients refer to the same basis
  functions in the same order.** A column of one can stand
  beside a column of the other.
- **One momentum matrix serves both.** The momentum matrix
  between the basis functions depends on the functions and on
  the positions of the atoms, not on the potential. The one
  computed in the core-hole run is the one the ground state
  would have computed.
- **The two total energies are on the same footing.** The total
  energy that Imago prints leaves out what the removed core
  orbitals contribute. The difference of two totals is
  meaningful only if the same orbitals were removed in both. A
  ground-state total from the ordinary directory of the crystal,
  where the target atom's core is removed too, must not be used.

**The ground state of a near-edge calculation is therefore not
the ground state of the ordinary run of the same crystal.** It
is the same physical state computed in the near-edge directory.

### 49.3 What the Code Did on 2027-01-01

Recorded because it is what PSEUDOCODE 80 attaches to, and
because it explains the failure that started this work.

- `imago.py -pacs 1s` made one call of the engine: the
  self-consistent cycle of the core-hole state, its post-SCF
  wave functions, and the transition stage. It never computed
  the ground state in the near-edge directory.
- The function `update_pacs` of `imago.py`, which writes the
  total-energy difference into `PACS_INPUT_DATA`, was defined
  and never called. The value stayed at `-1`.
- `computeTransitions` (`optc.F90`) read the coefficients of one
  calculation only. The code that read a second set was
  commented out and named datasets that no longer exist.
- The same routine asked the reader for matrix code 3 under the
  comment "PACS MME". Codes 3 to 5 of `readDataSCF` and
  `readDataPSCF` are the k-point overlap matrices of the
  polarization calculation, read into an array that only
  `mtop.F90` allocates. The run ended in a segmentation fault at
  the first k-point. The momentum matrix that the transition
  routines use in the near-edge case is the ordinary one,
  `valeValeMM`, which is matrix code 2.

Correcting the matrix code alone would let a run finish. It
would not give the method of 49.1: the initial state would be
the core orbital of the core-hole state, and the spectrum would
sit near zero energy.

### 49.4 The Calculation as Four Steps

One request, `imago.py -pacs <edge>` in a near-edge directory,
runs four engine calls in this order. `<edge>` is `1s`, `2p` and
so on.

| Step | State | What runs | What it leaves |
| --- | --- | --- | --- |
| 1 | ground | self-consistent cycle, SCF basis | converged potential; total energy |
| 2 | core hole | self-consistent cycle, SCF basis | converged potential; total energy |
| 3 | ground | post-SCF wave functions, post-SCF basis | coefficients and energies at each post-SCF k-point |
| 4 | core hole | post-SCF wave functions, momentum matrix, transitions | the spectrum |

Between steps 2 and 3 the driver computes `edgeEnergy` from the
two total energies and writes it into `imago.dat` (49.6).

**Why four calls and not one.** The engine reads `edgeEnergy`
from its input at the start of a call, and the number does not
exist until both self-consistent cycles are done. So the cycle
of the core-hole state cannot be in the same call as the
transition stage. Given that, each call is given one job: a
self-consistent cycle, or a post-SCF pass that starts from a
potential already converged (`-scf no`, an existing mode).

**Why the post-SCF passes are separate from the cycles.** The
cycles run in the SCF basis (the full basis by default) and the
post-SCF passes in the post-SCF basis (the extended basis by
default), because the empty states well above the edge need the
larger basis and the cycle does not. That is the existing
division of every post-SCF job, kept.

**A step that is already done is not repeated.** Steps 1 and 2
are skipped when the converged potential of that state and
basis is in the directory and the last line of its iteration
file is marked converged. Steps 3 and 4 are always started: the
engine itself skips a k-point whose wave functions are already
in the HDF5 file. A user who has run the ground state by hand
in the near-edge directory therefore loses nothing.

**Several edges in one directory share the ground state.** The
submission file that `makeinput.py` writes for a near-edge
directory issues one request for each edge of the target atom
(`-pacs 1s`, `-pacs 2s`, `-pacs 2p` for silicon). Steps 1 and 3
belong to the ground state and not to an edge, so the second
and later requests find them done: step 1 is skipped, and step
3 is started and finds every k-point finished.

**A finished step is recognised by what it left, not by what it
was made from.** This is a stated limit. If the ground state or
the core-hole state is converged again with other settings (a
different mesh for the cycle, another functional, a changed
structure), the post-SCF files in the scratch directory still
mark every k-point finished, and steps 3 and 4 reuse wave
functions of the earlier potential without a word. Every
post-SCF job of Imago has this property; the near-edge method
leans on it twice in one request. The remedy is to remove the
scratch directory of the run before repeating it. The `runtime`
file of the directory shows which steps a request ran.

**What a calling program receives** from the one request is
stated with the callable interface, in DESIGN 6.1.3.

**Step 3 is a post-SCF pass with no property.** The engine
already performs one when it is given a job number with no
property attached. It is given a job number of its own, 200,
and a line in the log, so that the run says what it is doing.

### 49.5 Where the Ground State Enters the Transition Stage

The transition routines hold, for one k-point and one spin, a
matrix of coefficients with one column for each state, and they
take both states of a pair from it. The matrix is read from the
HDF5 file of the run, which in step 4 is that of the core-hole
state. **After each such read, the columns of the initial
states are overwritten with the same columns of the ground
state's file.** The matrix then holds exactly the two sets that
49.1 asks for, and no transition routine changes.

The initial states are the states numbered `firstInitStatePACS`
to `lastInitStatePACS` (from `PACS_INPUT_DATA`: state 1 for a
1s edge, since the target atom's 1s orbital is the lowest state
of the whole calculation at every k-point). The numbering is
the same in both files because of 49.2.

**The energies of the initial states are taken from the ground
state as well.** For one initial state the choice does not
matter: the rigid move of 49.1 cancels any constant. For an
edge with several initial states (the three 2p states) the
spacing between them does not cancel, and the spacing that
belongs to the method is that of the ground state.

**The ground-state file is checked before it is used.** It must
exist; it must hold wave functions for a post-SCF mesh of the
same three counts and the same number of k-points; its matrices
must have the same number of basis functions and states; every
k-point of it must be marked finished; and `PACS_INPUT_DATA`
must name initial states for the edge. Any failure stops the run
with a message that says which check failed and that the ground
state is computed by running `imago.py -pacs` in this directory.
A silent fall-back to the
core-hole state's own columns would produce a plausible
spectrum by a different method, which is the fault being
repaired.

**What the check of the k-points does not see.** A post-SCF
file records its mesh by the three counts along the axes and
nothing more. Two meshes with the same counts and the same
number of points but a different shift, or a different list
after reduction by symmetry, pass the check, and the two sets
of wave functions would then be combined at k-points that are
not the same. Within one request this cannot arise: steps 3 and
4 read the same k-point file. It can arise only when that file
is changed between two requests in one directory and the
scratch is kept. A comparison of the k-points themselves needs
them stored in the post-SCF file, and is task O18.

**Nothing needs to be done about phases or degeneracy.** Each
eigenvector carries an arbitrary phase, and degenerate states
(the three 2p states) may come out as any unitary mixture. The
spectrum sums `|M|^2` over all the initial states of the edge,
and that sum does not change under either freedom.

### 49.6 The Edge Energy

```
edgeEnergy (eV) = | E_total(core-hole) - E_total(ground) | * 27.21138386
```

Both totals are read from the iteration files of the two
self-consistent cycles (`gs_iter-<basis>.dat` and
`<edge>_iter-<basis>.dat`): the total-energy column of the last
line, which must be marked converged. These files are written
by every run that performs a cycle and carry eight decimals of
a hartree.

The function that does this is `update_pacs` of `imago.py`,
which exists and had no caller (49.3). It is kept, called
between steps 2 and 3, and corrected in three respects. It
took each total from an output file found by the name of the
job that ran the cycle; those files exist only when the cycle
was a job of its own, so the iteration file is read instead. It
did not ask whether the cycle had converged. And it ended the
process on a fault and left the working directory changed,
neither of which a program that calls `imago.py` as a library
can accept (DESIGN 6.1.2).

The value replaces the `-1` in the line of `PACS_INPUT_DATA`
that belongs to the edge. **A value other than `-1` is left
alone**: it is how a user places the edge at a chosen energy.
The consequence is that a value computed once stays if the
calculation is later repeated with a different basis or mesh in
the same directory; the driver says in the run log whether it
wrote the value or kept one it found.

### 49.7 What This Section Does Not Cover

- **The point operations of a near-edge cell.** The near-edge
  typing lowers the symmetry of the cell, and the k-point files
  that `makeinput.py` writes still carry the operations of the
  perfect crystal, so the engine stops in `buildAtomPerm`
  (DESIGN 2.3). That fault is separate and its repair is not
  yet decided. Until it is, a near-edge run needs k-point files
  whose operations the typed cell has. The measurements bearing
  on the decision are in `jobs/claude/xanes/`.
- **`-scfpacs`.** The job that computes the spectrum inside the
  self-consistent call, in one basis, has the same two faults
  and no place for the ground state. It is refused, by the
  driver and by the engine, with a message naming `-pacs`.
  Giving it the two-state method is later work if it is wanted.
- **The tetrahedron integration.** The core-hole state is
  already refused under it (DESIGN 1.6). Unchanged.
- **The treatment of the excited electron.** It is placed in
  the lowest empty state, as before.

### 49.8 What Was Considered and Not Done

- **Correcting the matrix code and nothing else.** Rejected in
  49.3: it completes a different calculation.
- **One engine call that does everything.** It would need the
  engine to hold two self-consistent states at once. The four
  calls reuse what exists.
- **Computing step 3 as a density-of-states job**, which exists
  and leaves the same wave functions. It would leave density of
  states files in the directory that nobody asked for, in the
  extended basis. A pass with no property is what is meant.
- **A second full matrix of ground-state coefficients** passed
  to the transition routines. Every routine that forms a pair
  would need a second argument. Overwriting the few columns
  leaves them untouched, and is what the earlier code did.
- **Taking the ground state from the ordinary directory of the
  crystal.** Excluded by 49.2: another basis and another
  footing for the total energy.
- **Letting the engine's existing file handles always mean the
  ground state, with a second set for the core-hole state.**
  It reads naturally, and it is how a program that only
  combined two finished files would be arranged. In Imago the
  call that forms the transitions also computes the core-hole
  state's wave functions and momentum matrix and writes them
  through the existing handles, as does every other job on a
  core-hole state (its density of states, for one), where no
  ground state is involved at all. The existing handles mean
  "the state this call computes" and have to keep that meaning.
  The second set is therefore the ground state's, opened read
  only. Its names carry both the state and the job
  (`groundPACSEigVecPSCF_did`): an ordinary ground-state run
  uses the first set and never opens the second, and a name
  that said only "ground" would suggest otherwise.
- **A new module in a new file for the second set.** It would
  have kept the read-only file apart, at the price of a second
  place that knows how the file and its datasets are named.
  The second set sits beside the first in the existing post-SCF
  HDF5 modules, and the naming is moved into routines that both
  sets call.

### 49.9 What Shows It Is Right

- A near-edge run of the eight-atom silicon cell and of the
  nine-atom quartz cell ends normally and writes the spectrum.
- The spectrum begins at `edgeEnergy`, which equals the
  difference of the two printed totals.
- The ground-state file is really read: a run in which that
  file is replaced by a copy of the core-hole state's file
  gives a spectrum that differs from the proper one.
- Each refusal of 49.5 and 49.7 is reached and says what it
  should.
- An ordinary optical run gives the same files as before,
  number for number.

### 49.10 The Energy Window Is Applied to the Moved Energies

**Status: written 2027-01-01, after the rest of this section was
coded, for BUG-044. Coded the same day (PSEUDOCODE 80.8).**

**What the window is.** The input asks for the spectrum over a
range of photon energy. It begins at `edgeEnergy` rounded down
to a multiple of the slack (5 eV by default), and it is as wide
as the window (50 eV by default). A transition above the top of
that range is not wanted, and the transition stage leaves it
out so as not to compute it.

**What was wrong.** 49.1 gives the energy of a transition in
the finished spectrum as

```
E_f - E_i + (edgeEnergy - orbitalDiff)
```

where `orbitalDiff` is the smallest `E_f - E_i` there is. The
second term is one number, the same for every transition: it
moves the whole set rigidly so that the lowest transition sits
at `edgeEnergy`. Call it the move. The transition stage decided
which transitions to leave out by comparing the plain
`E_f - E_i` with the top of the window, and added the move
afterwards. The comparison was therefore made on one energy
scale against a limit stated on another, and was wrong by the
size of the move.

- When the move is upward, transitions above the window, by as
  much as the move, are kept. They lie outside the range that
  is printed, so nothing wrong is shown; the work on them is
  wasted. Every run of this method so far is of this kind (the
  move is +87 eV at the silicon 1s edge).
- When the move is downward, transitions that belong in the top
  of the window are left out, and the spectrum ends early
  without a word. When the move is downward by more than the
  window, nothing is left at all. That case was met once, in a
  control run whose initial state was the core-hole state's own
  orbital (BUG-044).

**The rule.** A transition is left out when its energy in the
finished spectrum, `E_f - E_i` plus the move, is above the top
of the window. One function makes that test, and every place
that counts or stores transitions calls it, because the count
sizes the arrays that the later pass fills and the two must
agree on every transition.

**What has to be known first.** The move depends on
`orbitalDiff`, a minimum over all the k-points, and the test is
needed at the first k-point. So the transition stage makes two
passes where it made one. The first finds, at every k-point,
which states are initial and which are final, and from them
`orbitalDiff`. The second counts the transitions. Nothing is
read for either: the energies of all the states at all the
k-points are in memory before the stage begins.

**One move for both spins.** In a spin-polarized calculation
`orbitalDiff` was found anew for each spin and held in one
variable, so that by the time the transitions were moved the
variable held the second spin's value and both spins were moved
by it. That was an accident of the order of two loops. It is
defined here: `orbitalDiff` is the smallest `E_f - E_i` over
all the k-points and both spins, and there is one move. The
reason is that `edgeEnergy` is one number for the whole
crystal, the cost of the lowest excitation there is; the lowest
transition of either spin is placed at it, and the other spin
keeps its distance from it, which is the exchange splitting
that the calculation found. A calculation without spin
polarization is unchanged by this.

**What changes in a spectrum.** Where the move is upward, the
transitions between the top of the window and the move above it
are no longer computed. Each printed point is a sum of
broadened lines, and the points within a few widths of the top
of the window used to receive the tails of those lines. They no
longer do, so the last electron volt or so of the printed range
is a little lower than before. An ordinary optical spectrum has
always ended in this way at its own upper limit. The rest of
the spectrum is the same, number for number.

**What this does not cover.** The tetrahedron path has its own
form of the test (`selectBandedPairs`). A core-hole calculation
cannot reach it (49.7), and for every other kind of optical
calculation the move is zero, so it is left as it is. The
sigma(E) calculation has no move and is not touched.

**What shows it is right.**

- Ordinary optical spectra are the same files as before, byte
  for byte: for them the move is zero and the two passes do
  what the one did.
- A near-edge spectrum whose states run out below the top of
  the window (silicon, both edges) is the same file as before.
- A near-edge spectrum with transitions above the window
  (oxygen in quartz) is the same except near the top of the
  range, and the number of transitions computed falls.
- The control run that gave nothing (the ground state's file
  replaced by the core-hole state's, window 50 eV) gives a
  spectrum, and it is the one that the same control gave with
  the window widened by hand, over the range they share.
