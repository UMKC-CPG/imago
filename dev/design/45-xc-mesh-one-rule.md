## 45. The Exchange-Correlation Mesh: One Rule for the Rays and
## for the Points of a Ray

**Status: written 2026-12-30 on the programmer's ruling of the same
day (DESIGN 44.14, point 2, and the instruction to repair BUG-038
now).** PSEUDOCODE 69 codes it. Coded the same day; its four
tests pass (45.5).

Parent: ARCHITECTURE 20 (forces and stress). This section serves
DESIGN 44.8, which needs the mesh laid out again after the setup
has finished, and it repairs BUG-038 of `campaigns/debug.md`. It
changes how the setup lays out the mesh and must not change the
mesh: every number the setup writes stays the same to the last
bit.

DESIGN 23 and PSEUDOCODE 49 govern which periodic images bound a
ray (`gatherRayBounds`). That routine is not changed here.

### 45.1 What Is Wrong Today

Read in `src/imago/exchCorr.f90` and `src/imago/imago.F90` on
2026-12-30.

The mesh is laid out by two routines of `O_ExchangeCorrelation`,
called one after the other by `setupSCF`:

- `getECMeshParameters` finds the length of every ray of every
  site and counts the points, so that the setup file can be given
  its dimensions (`maxNumRayPoints`). It keeps the ray lengths,
  and each site's position taken back into the cell, in two
  arrays of the module (`siteSampleMaxRadius`, `potLatticeSep`).
- `makeECMeshAndOverlap` reads those two arrays, places the
  points, sums the Gaussians on them, writes the setup file, and
  releases the two arrays in its last lines.

Three defects follow from that arrangement.

- **The rule for the points of a ray is written twice,** once to
  count and once to place, as two loops that must agree line for
  line. Each carries a remark from its author that its three
  tests are hard to follow. The force (DESIGN 44) would need a
  third copy.
- **The two arrays are left allocated on two paths** (BUG-038).
  `setupSCF` calls the first routine on every process and the
  second on the root process only, so a worker fills the arrays
  and never releases them; and when the setup file already holds
  the mesh, the second routine returns before its release.
- **A worker's search is unused work.** The one number the first
  routine leaves for others, `maxNumRayPoints`, is read by
  `initHDF5_SCF`, which only the root calls.

Nothing is wrong in any result. A second setup in the same
process would stop at the allocation of an array that is already
allocated (ARCHITECTURE 20.14, item 3, asks that this be
possible), and a deck that asks for the mesh to be printed
(`PRINT_XC_MESH`) has every process of a parallel run write to
unit 200.

### 45.2 The Change

**Two rules, each written once,** as routines of
`O_ExchangeCorrelation`:

- **The rays of a site** (`findRayLengths`): for one site, the
  length of each of its rays and the dividing plane that ends
  each (none, for a ray that reaches the largest radius). It
  calls `gatherRayBounds` and then takes, for each direction, the
  nearest crossing, exactly as the loop of `getECMeshParameters`
  does now (PSEUDOCODE 49.3).
- **The points of a ray** (`layOutRay`): from the length of a
  ray and the three numbers of its site that the rule uses (the
  smallest radius, half the covalent radius, the weight factor of
  the radial spacing), the number of points and, if asked, the
  radius and the weight of each.

**No array of the module carries anything from one routine to the
other.** Each of the two setup routines asks for the rays of a
site when it reaches that site. `siteSampleMaxRadius` and
`potLatticeSep` cease to exist, and with them the question of who
releases them. The search for the rays is then made twice on the
root, once by each routine. It is a small part of the work of
either: for each site it visits the planes and the directions,
while the second routine goes on to visit every point of every
ray against every site, image and exponent.

**`getECMeshParameters` is called by the root process alone.**
`setupSCF` moves the call inside the test of `mpiRank == 0` that
already holds `initHDF5_SCF` and `makeECMeshAndOverlap`. A worker
then does no search, allocates nothing, and writes nothing to
unit 200.

The force will call the same two routines for each site (DESIGN
44.7, step 3). What it needs beyond them, the site and the
fraction of each dividing plane, is an addition to
`gatherRayBounds` that belongs to the PSEUDOCODE of the force and
is not made here.

### 45.3 The Numbers Must Not Change

The weights and the positions of the points go into the setup
file and from there into every energy. A weight that differed in
its last bit would change the last digits of every reference run,
and the test of this section (45.5) would no longer be able to
tell a harmless change from a fault.

So `layOutRay` does the arithmetic of the present placing loop,
in the same order:

- the radius of each point is reached by multiplying the ray's
  length by the radial spacing once for each step, as now, and
  not by raising the spacing to a power;
- each weight is formed by the present expression, factor for
  factor;
- the closing point is returned at the radius at which it is
  placed (0.75 of the last radius times the root of the spacing),
  and its weight is formed from the radius before the 0.75, as
  now.

The routine returns radii and weights, not fractions of the
length. The force forms the fractions it needs by dividing
(DESIGN 44.3), which affects no stored number.

### 45.4 What This Section Takes from the Running Program

- **The directions** (`angSampleVectors`, `numSampleVectors`):
  set by `makeSampleVectors` before the setup; released by
  `cleanUpSCF`.
- **The mesh settings** (`rSampleIn`, `rSampleOut`,
  `rSampleSpace`, `angSampleWeights`, `printXCMesh`): read from
  the deck by `readExchCorrMeshParameters`.
- **`gatherRayBounds`:** takes the two work arrays of the planes
  from its caller and makes them longer when they are full. Each
  setup routine now owns such a pair for the length of its loop
  over sites, as `getECMeshParameters` does today.
- **`maxNumRayPoints`:** set by `getECMeshParameters`; read by
  `initHDF5_SCF` (root) and, as the size of its arrays, by
  `makeECMeshAndOverlap` (root). `makeExchCorrPot` sets it again
  from the dimensions of the setup file before using it. No
  worker reads it.
- **`numRayPoints`** of the module: a running count in both setup
  routines and the count that `makeECMeshAndOverlap` writes for
  each site. Unchanged.
- **The position of a site taken back into the cell:** was
  `potLatticeSep(:,i)`, formed by `findLatticeVector` on the
  site's position. `makeECMeshAndOverlap` now forms it for the
  site in hand, by the same call.
- **Unit 200** (`PRINT_XC_MESH`): written by
  `getECMeshParameters` only. The order and the form of what is
  written do not change; in a parallel run it is now written by
  the root alone.
- **The time stamps** 5 and 7 and the progress marks on unit 20:
  unchanged. On a worker unit 20 is the null device, so the marks
  it loses were never seen.
- **Other callers.** `getECMeshParameters` and
  `makeECMeshAndOverlap` are called from `setupSCF` and nowhere
  else.

### 45.5 Tests

1. **The 24 reference runs** (22 reference runs and the two
   helium runs, three of them on two processes), against the
   baselines made from commit `825c3a2`
   (`jobs/claude/one_call/runs_baseline`): the iteration, energy
   and potential files of every run the same byte for byte.
2. **The setup file's mesh** of one run, before and after: the
   number of points, the weights, the Gaussian values and the
   mesh overlap identical (`h5diff` reports no difference).
3. **The printed mesh:** one run with `PRINT_XC_MESH` set, before
   and after: unit 200 identical.
4. **A restart:** a run repeated in its own directory, so that
   the setup file already holds the mesh, completes, and writes
   the same files as the same repeat made with the engine before
   the change.

**Results, 2026-12-30** (`jobs/claude/xc_mesh_one_rule/`; the
engines built from commit `7f1f6c0` plus this change, in a clean
copy of the source):

1. All 24 runs the same byte for byte in their iteration, energy
   and potential files, and the same in their main output apart
   from the lines that differ between any two runs
   (`rerun_onerule.log`).
2. `h5diff` of the exchange-correlation group reports no
   difference for `16_water_100`, `07_knbo3_100`,
   `15c_quartz_400` (a functional of the gradient, four values
   for each Gaussian at each point), `13_iron_350` and
   `18_knbo3_300_mpi2`.
3. `15d_quartz_300` with the mesh printed: unit 200 identical,
   38,375 lines (`runs_print/`).
4. `07_knbo3_100` run twice in place with each engine. The second
   run reports that the exchange-correlation group already exists
   and skips it, and converges in one iteration to -103.51851973;
   its three data files are the same byte for byte for the two
   engines (`runs_restart/`, `runs_restart_before/`).

What these runs do not show: that a worker process no longer
searches or allocates. That follows from the call having moved
inside the test of `mpiRank == 0`, and the three runs on two
processes confirm only that nothing a worker needs was lost.

### 45.6 Alternatives Rejected

- **Keeping the two arrays and adding the missing releases.** It
  repairs the leak and leaves the rule written twice, the arrays
  without an owner, and the force without a way to lay the mesh
  out again.
- **Keeping the ray lengths in the module for the force.** They
  would have to outlive the setup for the sake of a stage most
  runs do not have, and the force also needs which plane ended
  each ray, which was never kept.
- **Returning fractions of the ray's length and weights for a
  unit length,** which is what the force wants. The setup would
  then multiply them out, and its numbers would change in their
  last bits (45.3).
- **Storing the count of points in the setup file and reading it
  on a restart,** so that the root need not search then either.
  The search is cheap, and the file's dimensions are needed
  before the file is opened.
