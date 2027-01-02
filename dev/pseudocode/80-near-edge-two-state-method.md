## 80. The Near-Edge Spectrum: Two States, One Basis
## (DESIGN 49)

**Status: written 2027-01-01, revised the same day on two points
(the second set of file handles lives in the existing post-SCF
HDF5 modules; `update_pacs` is kept and corrected). Implements
DESIGN 49. Not coded. To be checked with `/refine` before any
code is written.**

### 80.1 What This Codes

A near-edge spectrum takes its initial states from the ground
state and its final states from the core-hole state, both
computed in the near-edge directory of one target atom (DESIGN
49.1, 49.2). Three things are coded.

- **The driver** (`imago.py`) turns one request, `-pacs <edge>`,
  into four engine calls, and calls `update_pacs` to write the
  edge energy into `imago.dat` between the second and the third
  (80.3).
- **The engine's job numbers** gain a post-SCF pass with no
  property, and lose the in-SCF near-edge job (80.4).
- **The transition stage** reads the ordinary momentum matrix,
  and takes the coefficients and the energies of the initial
  states from the ground state's post-SCF file (80.5, 80.6).

The point operations of a near-edge cell are not part of this
section (DESIGN 49.7).

### 80.2 Seam Inventory

Read from the code on 2027-01-01 (commit `74a5d74`).

**The driver, `src/scripts/imago.py`.**

| Quantity | Where it comes from | Who sets it | When |
| --- | --- | --- | --- |
| `settings` (`ScriptSettings`) | command line or options mapping | `reconcile` | before `run_prepared` |
| `settings.job_id`, `job_name` | `JOB_DEFS[job]`; `pacs` is `(205, "pscf+pacs", "fb", "eb")` | `reconcile` | same |
| `settings.edge`, `qn_n`, `qn_l` | the value given to the job flag; `EDGE_MAP[edge]` | `reconcile` | same |
| `settings.basis_scf`, `basis_pscf`, `basis_code_scf`, `basis_code_pscf` | `-scf`, `-pscf`, else the job's defaults; codes from `BASIS_CODE_MAP`, 0 for `no` | `reconcile` | same |
| engine command line | `basis_code_scf basis_code_pscf qn_n qn_l job_id serial_flag` | `_run_core` | once in each call of `_run_core` |
| `imago.dat` of the run directory | copied from `inputs/` if absent; copied to `fort.5` | `manage_input` | in each call of `_run_core` |
| starting potential, `fort.8` | first found of: same edge and basis, same edge another basis, ground state same basis, ground state another basis, `scfV.dat` | `get_pot_coeffs` | in each call of `_run_core` |
| `<edge>_scfV-<b>.dat`, `<edge>_iter-<b>.dat` | `fort.8`, `fort.7` of a call that ran a cycle; `<b>` is the SCF basis for a job below 200 and the post-SCF basis for a job of 200 or more | `manage_output` | end of each such call |
| last line of the iteration file | column 5 total energy (hartree), column 14 the engine's verdict (1 converged) | the engine; read by `_last_data_row` | any time after the call |
| the runtime log, `runtime` | opened for appending by `init_io (proj_home, fn)` | `_run_core`, which also closes it | within each call of `_run_core` |
| `<edge>_pscf-<b>.hdf5` | in the scratch directory of the run, where the engine runs; kept between calls | the engine (`initHDF5_PSCF`) | each post-SCF call |
| `<edge>_pacs-<b>.plot` | `fort.50` (and `fort.51` with spin) | `_manage_pacs_output` | end of the transition call |

What follows from it.

- **`_run_core` is one engine call**, with its own lock, its own
  staging of input and its own collection of output. The four
  steps are four calls of `_run_core` with four settings
  objects. Nothing inside `_run_core` changes except one
  refusal (80.3).
- **A call with SCF basis `no` runs no cycle** and takes its
  potential from `get_pot_coeffs`, whose second choice (same
  edge, another basis) finds the potential that the cycle of
  the same state left. Steps 3 and 4 rely on it.
- **A cycle run as a job of its own (job 0) tags its files with
  the SCF basis.** A post-SCF job that also runs a cycle tags
  the cycle's files with the post-SCF basis. Steps 1 and 2 are
  job 0, so their files are `gs_iter-fb.dat` and
  `1s_iter-fb.dat` for the default bases, and 80.3 names them
  without ambiguity.
- **`update_pacs` exists and is called from nowhere.** It reads
  the two totals from `gs_scf<b>.out` and `<edge>_scf<b>.out`
  (the last line holding "TOTAL ENERGY" in each), replaces a
  `-1` on the matching line of `PACS_INPUT_DATA`, and moves the
  new file over `imago.dat`. It does not test convergence, it
  leaves by `sys.exit`, and it changes the working directory
  and does not restore it when it leaves that way. 80.3 calls
  it and corrects those three things.
- **No runtime log is open between two calls of `_run_core`.**
  The caller of `update_pacs` opens one with `init_io` and
  closes it.

**The engine.**

| Quantity | Where it comes from | Who allocates or opens it | When |
| --- | --- | --- | --- |
| `doOPTC_PSCF`, `doOPTC_SCF` | `readJobID`: 2 for jobs 205 and 105 | — | command line parsing |
| `doPSCF` | 1 when the post-SCF basis code is not 0 | `parseCommandLine` | same |
| `excitedQN_n`, `excitedQN_l` | command line; 0 0 is the ground state | — | same |
| `firstInitStatePACS`, `lastInitStatePACS`, `totalEnergyDiffPACS` | the line of `PACS_INPUT_DATA` whose quantum numbers match the command line; 0, 0, 0 when none matches | `readPACSControl` (`input.f90`) | input parsing |
| the HDF5 library | `h5open_f` in `initHDF5_PSCF`; `h5close_f` in `closeHDF5_PSCF` | `O_PSCFHDF5` | around the whole post-SCF pass |
| `pscf_fid`, `kPoint_gid` | the file of the state this call computes, opened to read and write: `<edge>_pscf-<mb,fb,eb>.hdf5`, edge `gs` when `excitedQN_n == 0`; the name is built inside `initHDF5_PSCF` | `O_PSCFHDF5` | start of the pass |
| name of the k-point group | `kPointGroupName (doSYBD_PSCF, doMTOP_PSCF, name)`, 17 characters | `O_KPoints` | same |
| `eigenVectorsPSCF_gid`, `eigenVectorsPSCF_did (parts, numKPoints, spin)`, `eigenVectorsPSCF_aid` | group `eigenVectors` under the k-point group; dataset names `real` or `imag` followed by the k-point and the spin, each as seven digits (`i7.7`); the Gamma engine has one dataset with no prefix; size `(valeDim, numStates)`; attribute `status` on the real dataset, 1 when finished | `initPSCFEigVecHDF5` or `accessPSCFEigVecHDF5` (`O_PSCFEigVecHDF5`) | same |
| `eigenValuesPSCF_gid`, `eigenValuesPSCF_did (numKPoints, spin)` | group `eigenValues`; names the k-point and the spin as seven digits each; size `(numStates)` | `initPSCFEigValHDF5` or `accessPSCFEigValHDF5` (`O_PSCFEigValHDF5`) | same |
| `energyEigenValues (numStates, numKPoints, spin)` | `secularEqnPSCF` (computed, or read back for a finished k-point) | `O_SecularEquation` | `bandPSCF` |
| the same, shifted | less `occupiedEnergy` | `shiftEnergyEigenValues` | `subroutine optc`, after `populateStates` |
| `valeVale (valeDim, numStates, 1)` (`valeValeGamma` in the Gamma engine) | allocated in `computeTransitions` when `inSCF == 0`; filled by `readDataPSCF (h, i, numStates, code, slab=1)` of `O_SecularEquation`, which owns the array | `O_OptcTransitions` | once for each spin `h` and k-point `i` |
| `valeValeMM (valeDim, valeDim, 3)` | allocated in `computeTransitions`; filled by the same call when the code is 2 | same | same |
| the momentum matrix on file | `gaussOverlapMM`, run when `doOPTC_PSCF >= 1` | `intgPSCF` | before `bandPSCF` |
| `orbitalDiff` and the counts of transitions | from `energyEigenValues` | `getEnergyStatistics` | `subroutine optc`, before `computeTransitions` |

What follows from it.

- **The handles of the post-SCF modules belong to the state the
  call is computing.** `intgPSCF`, `secularEqnPSCF` and
  `readDataPSCF` write and read through them, in a core-hole
  call as in a ground-state call, and in every job (a density
  of states of the core-hole state uses them too). They cannot
  be made to mean the ground state. The ground state's file is
  therefore the one that gets a second set of handles, and that
  set is named for what it holds.
- **The names of the file and of its datasets are each built in
  one routine.** A second set of handles that repeated the
  naming would let the two drift. 80.5 takes the naming out
  into routines that both sets use.
- **The post-SCF pass runs on the root process only** (the
  block `if ((doPSCF == 1) .and. (mpiRank == 0))` of the main
  program). The new reads need no message passing.
- **`energyEigenValues` is complete before `subroutine optc`
  begins, and `getEnergyStatistics` reads it.** The energies of
  the initial states must be replaced after the shift and
  before `getEnergyStatistics`.
- **The coefficients are read inside the loop over k-points.**
  They are loaded for one k-point at a time and overwritten on
  the next pass, so the ground-state columns have to be put in
  place inside that loop, after each read. This is a
  consequence of the seam.
- **Every transition routine takes both states of a pair from
  columns of `valeVale (:, :, 1)`** (`computePairs`,
  `computePOPTCPairs`, and the routines they call). None reads
  a file. Overwriting the initial columns reaches all of them.
- **`readPartialWaveFns` and `readPartialWaveFnsGamma`
  (`matrixSubs.F90`) still exist** and do what is needed: read
  a whole dataset into work arrays and copy the columns
  `init..fin` into the destination.
- **The engine accepts a job number it does not know.**
  `readJobID` has no final branch, so job 200 with a post-SCF
  basis already runs `intgPSCF` and `bandPSCF` and nothing
  else. 80.4 gives it a branch of its own so that the log names
  it.
- **The tetrahedron integration cannot be reached** in a
  core-hole run: `computeElectronPopulation_LAT` stops first
  (DESIGN 1.6). The routines `computeTransProbBanded` and
  `computeTransProbPOPTCBanded` are therefore not considered.
- **`readDataSCF` has the same wrong code** on the in-SCF path.
  That path is refused (80.4), and the call is corrected with
  the other so that no call names a matrix that is not meant.

### 80.3 The Driver

**Constants.**

```
WAVE_FUNCTION_JOB = (200, "pscf")
                    # job number and job name of a post-SCF pass
                    #   with no property
```

**The entry.** `run_prepared` is the one place every caller
passes through. It chooses between one call and the four:

```
function run_prepared(run_dir, settings):
    ... existing checks ...
    if settings.job_id == 205:
        return run_near_edge(run_dir, settings)
    return _run_core(run_dir, settings)
```

**The refusal of the in-SCF job.** In `_run_core`, beside the
refusal of the force jobs and before anything is staged:

```
    if settings.job_id == 105:
        raise ImagoError(
            "-scfpacs is not available: the near-edge spectrum "
            "needs the ground state and the core-hole state, "
            "which -pacs computes. No calculation was started.")
```

**The four steps.**

```
function run_near_edge(run_dir, settings):
    # settings: the user's, job 205, edge such as "1s".
    if settings.edge == "gs":
        raise ImagoError("-pacs needs a core edge (1s, 2p, ...), "
                         "not gs.")

    scf_basis  = settings.basis_scf       # "fb" by default
    pscf_basis = settings.basis_pscf      # "eb" by default
    if scf_basis == "no" or pscf_basis == "no":
        raise ImagoError("-pacs needs both an SCF basis and a "
                         "post-SCF basis.")

    # One settings object for each step: a copy of the user's
    #   with the six fields below replaced, so that the time
    #   limit, the verboseness and every other setting of the
    #   request apply to each step.
    steps = [
      step_settings(settings, edge="gs",          job=(0, "scf"),
                    scf=scf_basis, pscf="no"),
      step_settings(settings, edge=settings.edge, job=(0, "scf"),
                    scf=scf_basis, pscf="no"),
      step_settings(settings, edge="gs",  job=WAVE_FUNCTION_JOB,
                    scf="no", pscf=pscf_basis),
      step_settings(settings, edge=settings.edge,
                    job=(205, "pscf+pacs"),
                    scf="no", pscf=pscf_basis),
    ]

    for number in 1..4:
        step = steps[number]
        if number <= 2 and cycle_is_done(run_dir, step):
            continue
        if number == 3:
            fn = FileNames()
            runtime_fh = init_io(run_dir, fn)
            try:
                update_pacs(settings.edge, scf_basis, fn,
                            run_dir, runtime_fh)
            finally:
                close runtime_fh
        result = _run_core(run_dir, step)
        if result.status is not CONVERGED and not SKIPPED:
            return result            # the step that failed
    return result                    # that of step 4


function step_settings(settings, edge, job, scf, pscf):
    step = shallow copy of settings
    step.edge = edge
    step.qn_n, step.qn_l = EDGE_MAP[edge]
    step.job_id, step.job_name = job
    step.basis_scf,  step.basis_code_scf  = scf,
                                   BASIS_CODE_MAP.get(scf, 0)
    step.basis_pscf, step.basis_code_pscf = pscf,
                                   BASIS_CODE_MAP.get(pscf, 0)
    return step


function cycle_is_done(run_dir, step):
    # True when the cycle of this state and basis has already
    #   converged in this directory.
    potential = run_dir/<step.edge>_scfV-<step.basis_scf>.dat
    iteration = run_dir/<step.edge>_iter-<step.basis_scf>.dat
    if either file is missing: return False
    row = _last_data_row(iteration)
    return row is not None and len(row) >= 14
           and int(float(row[13])) == 1
```

`update_pacs` is called before step 3 whether or not steps 1
and 2 ran in this request, because by then both cycles are done
either way.

**`update_pacs`, corrected.** The function keeps its name, its
arguments and its purpose. Three things in it change.

1. *Where the totals come from, and that they are converged.*
   Each total is the total-energy column of the last line of
   the state's iteration file, and that line must carry the
   engine's verdict of convergence. The iteration file is
   written by every call that runs a cycle, whatever the job
   was called, so a cycle that `cycle_is_done` accepted always
   has one; the output files that the function searched by name
   exist only when the cycle was a job of its own.
2. *How it leaves on a fault.* It raises `ImagoError` in place
   of `sys.exit`, so that a caller of the library receives the
   fault (DESIGN 6.1.2).
3. *The working directory.* It forms each path from `proj_home`
   and does not change directory.

The line it writes is also rebuilt from checked values, where
the function passed a field of the old text through
(ARCHITECTURE 13).

```
function update_pacs(fin_scf_edge, update_scf_basis, fn,
                     proj_home, runtime_fh):
    basis = "-" + update_scf_basis
    ground    = converged_total(
        proj_home/gs_<fn.iteration><basis><fn.dat>)
    core_hole = converged_total(
        proj_home/<fin_scf_edge>_<fn.iteration><basis><fn.dat>)
    te_diff = abs(core_hole - ground) * HARTREE_EV          # eV

    qn_n, qn_l = EDGE_MAP[fin_scf_edge]
    imago_dat = proj_home/<fn.imago><fn.dat>
    if imago_dat does not exist:
        raise ImagoError("Cannot open <imago_dat> for reading.")
    lines = lines of imago_dat
    at = index of the line that holds "PACS_INPUT_DATA"
    # The four lines after the label are the excited atom, the
    #   energy step and broadening, the slack and window, and
    #   the number of core orbitals.  One line for each orbital
    #   follows: QN_n QN_l Init1 Init2 TEDiff, then a comment.
    count = int(first field of lines[at + 4])
    found = False
    for row in at + 5 .. at + 4 + count:
        field = lines[row].split()
        if int(field[0]) != qn_n or int(field[1]) != qn_l:
            continue
        found = True
        if float(field[4]) != -1:
            runtime_fh.write("Edge energy of <fin_scf_edge> kept
                as given in <imago.dat>: <field[4]> eV\n")
            return
        lines[row] = "<qn_n> <qn_l> <int(field[2])> <int(field[3])> "
                     "<te_diff with 6 decimals> "
                     "! QN_n QN_l Init1 Init2 TEDiff"
    if not found:
        raise ImagoError("<imago.dat> has no PACS_INPUT_DATA "
                         "line for the edge <fin_scf_edge>.")
    write lines to proj_home/pacs_temp
    safe_move(proj_home/pacs_temp, imago_dat, runtime_fh)
    runtime_fh.write("<imago.dat> Updated.\n")


function converged_total(path):
    if path does not exist:
        raise ImagoError("Cannot open <path> for reading.")
    row = _last_data_row(path)
    if row is None or len(row) < 14 or int(float(row[13])) != 1:
        raise ImagoError("<path>: the self-consistent cycle is "
                         "not converged; the edge energy cannot "
                         "be computed.")
    return float(row[4])
```

**Output names.** `manage_output` and `project_home_outputs`
already handle a job of 200 or more whose kind (`job_id % 100`)
matches no property: the combined output of step 3 is
`gs_pscf-<pscf_basis>.out`, and no property file is moved.
Step 4 writes `<edge>_pacs-<pscf_basis>.plot` as it does now.

### 80.4 The Engine's Job Numbers

In `readJobID` (`commandLine.f90`):

```
    elseif jobID == 105:
        write to unit 20:
            "The near-edge spectrum inside the SCF call (job 105)"
            "is not available. It needs the ground state and the"
            "core-hole state; run imago.py -pacs <edge>."
        stop 'readJobID: job 105 is not available'
    elseif jobID == 200:
        write to unit 20: "Doing PSCF Wave Functions Only"
        # No flag is set: doPSCF alone runs intgPSCF and
        #   bandPSCF.
```

`doOPTC_SCF = 2` is then set nowhere.

### 80.5 A Second Set of Handles, for the Ground State's File

The handles of the post-SCF modules keep their meaning: the
file of the state the call is computing (80.2). Each of the
three modules gains a second set beside its first, named with
the prefix `groundPACS`, for the ground state's post-SCF file.
The second set is opened read only, in a near-edge transition
call and in no other.

**Why the prefix names the job as well as the state.** An
ordinary ground-state run (a density of states, a bond order)
reaches its own file through the first set, and the second set
is not opened in it at all. A name that said only `ground`
would lead a reader of such a run to expect it in use. The
second set exists for one purpose, the initial states of a
near-edge spectrum, and its name says so.

No file is added. The modules changed are `O_PSCFHDF5`
(`hdf5PSCF.F90`), `O_PSCFEigVecHDF5` (`hdf5PSCFEigVec.F90`),
`O_PSCFEigValHDF5` (`hdf5PSCFEigVal.f90`) and
`O_SecularEquation` (`secularEqn.F90`).

**Naming taken out into shared routines.** So that one routine
knows each name:

```
subroutine pscfFileName (edgeQN_n, edgeQN_l, fileName):
    # In O_PSCFHDF5.  The statements of initHDF5_PSCF that
    #   build "<edge>_pscf-<mb,fb,eb>.hdf5" from the two
    #   quantum numbers and basisCode_PSCF, moved here
    #   unchanged.  0, 0 gives the edge "gs".
    # initHDF5_PSCF calls it with excitedQN_n, excitedQN_l.

subroutine openEigVecDatasets (parent_gid, eigVec_gid,
                               eigVec_did, allOpened):
    # In O_PSCFEigVecHDF5.  The statements of
    #   accessPSCFEigVecHDF5 that open the group "eigenVectors"
    #   under parent_gid, allocate eigVec_did (2 or 1,
    #   numKPoints, spin) and open every dataset by its name,
    #   moved here.  allOpened is false if the group or any
    #   dataset could not be opened; the routine does not stop.
    # accessPSCFEigVecHDF5 calls it with eigenVectorsPSCF_gid
    #   and eigenVectorsPSCF_did, and stops as it did if
    #   allOpened is false.

subroutine openEigValDatasets (parent_gid, eigVal_gid,
                               eigVal_did, allOpened):
    # In O_PSCFEigValHDF5.  The same, for the group
    #   "eigenValues" and eigVal_did (numKPoints, spin).
    # accessPSCFEigValHDF5 calls it with its own two variables.
```

The rest of `accessPSCFEigVecHDF5` and `accessPSCFEigValHDF5`
(the dimensions, the property list, the data space, the
attributes) stays where it is.

**The second set.**

```
O_PSCFHDF5:        groundPACS_fid, groundPACSKPoint_gid
O_PSCFEigVecHDF5:  groundPACSEigVecPSCF_gid,
                   groundPACSEigVecPSCF_did (2 or 1, numKPoints, spin)
O_PSCFEigValHDF5:  groundPACSEigValPSCF_gid,
                   groundPACSEigValPSCF_did (numKPoints, spin)
```

**Opening and checking.**

```
subroutine openGroundPACSHDF5_PSCF (numStates):      # in O_PSCFHDF5
    call pscfFileName (0, 0, fileName)
    if the file does not exist:
        stop with: "The ground state's post-SCF file <fileName>
                    is not in the scratch directory of this run.
                    It is made by running imago.py -pacs <edge>
                    in this directory."
    open the file READ ONLY                    -> groundPACS_fid

    call kPointGroupName (doSYBD_PSCF, doMTOP_PSCF, name)
    if the group <name> does not exist in the file:
        stop with: "<fileName> holds no wave functions for the
                    post-SCF k-points of this run."
    open the group                             -> groundPACSKPoint_gid

    call accessGroundPACSEigVecHDF5 (groundPACSKPoint_gid, numStates,
                                 fileName)
    call accessGroundPACSEigValHDF5 (groundPACSKPoint_gid, fileName)


subroutine accessGroundPACSEigVecHDF5 (parent_gid, numStates,
                                   fileName):
    # In O_PSCFEigVecHDF5.
    call openEigVecDatasets (parent_gid, groundPACSEigVecPSCF_gid,
                             groundPACSEigVecPSCF_did, allOpened)
    if not allOpened:
        stop with the k-points message above
    for h = 1 .. spin:
        for i = 1 .. numKPoints:
            open the attribute "status" of
                groundPACSEigVecPSCF_did (1, i, h), read it, close it
            if status /= 1:
                stop with: "<fileName>: the wave functions of
                    k-point <i>, spin <h> are not finished."
    read the extent of groundPACSEigVecPSCF_did (1, 1, 1)
    if it is not (valeDim, numStates):
        stop with: "<fileName> was made with a different basis
                    or number of states: <extent> against
                    <valeDim>, <numStates>."


subroutine accessGroundPACSEigValHDF5 (parent_gid, fileName):
    # In O_PSCFEigValHDF5.
    call openEigValDatasets (parent_gid, groundPACSEigValPSCF_gid,
                             groundPACSEigValPSCF_did, allOpened)
    if not allOpened:
        stop with the k-points message above
```

Every stop writes its message to unit 20 first and flushes it.

The name of the group holds the three counts of the mesh, and
`openEigVecDatasets` opens one dataset for each k-point of this
run. Those two together are the check of the k-points that
DESIGN 49.5 asks for, and they are all of it: the shift of the
mesh and the k-points themselves are not compared (DESIGN 49.5,
"What the check of the k-points does not see"; task O18).

**Closing.**

```
subroutine closeGroundPACSHDF5_PSCF:                 # in O_PSCFHDF5
    close every dataset of groundPACSEigVecPSCF_did and
        groundPACSEigValPSCF_did, and deallocate the two arrays
    close groundPACSEigVecPSCF_gid, groundPACSEigValPSCF_gid,
        groundPACSKPoint_gid and groundPACS_fid
```

It is called before `closeHDF5_PSCF`, which closes the HDF5
library.

**The two reads.** They are in `O_SecularEquation`, beside
`readDataPSCF`, because that module owns the two arrays they
fill. The initial states are `firstInitStatePACS` to
`lastInitStatePACS` of `O_Input`.

```
subroutine readGroundPACSInitEnergies (numStates, energyShift):
    # energyEigenValues is already shifted by energyShift
    #   (= occupiedEnergy of the core-hole state).
    if firstInitStatePACS < 1 or
       lastInitStatePACS < firstInitStatePACS or
       lastInitStatePACS > numStates:
        stop with: "PACS_INPUT_DATA names no initial states for
                    this edge."
    allocate groundEnergies (numStates)
    for h = 1 .. spin:
        for i = 1 .. numKPoints:
            read groundPACSEigValPSCF_did (i, h)
                into groundEnergies (1 .. numStates)
            for j = firstInitStatePACS .. lastInitStatePACS:
                energyEigenValues (j, i, h) =
                    groundEnergies (j) - energyShift
    deallocate groundEnergies
```

The same shift is applied so that the array stays on one scale.
Its value does not reach the spectrum: `getEnergyStatistics`
forms `orbitalDiff` from this array, and `computeTransitions`
moves every transition by `totalEnergyDiffPACS - orbitalDiff`.

```
subroutine readGroundPACSInitStates (h, i, numStates, slab):
    # Called after readDataPSCF (h, i, numStates, 2, slab) has
    #   filled valeVale (:, :numStates, slab) with the core-hole
    #   state's coefficients of spin h and k-point i.
    allocate tempRealValeVale (valeDim, numStates)
    allocate tempImagValeVale (valeDim, numStates)
    call readPartialWaveFns (groundPACSEigVecPSCF_did (:, i, h),
            valeVale (:, :numStates, slab),
            tempRealValeVale, tempImagValeVale, valeStatesPSCF,
            firstInitStatePACS, lastInitStatePACS,
            valeDim, numStates)
    deallocate the two work arrays
    # Gamma engine: readPartialWaveFnsGamma, with the one
    #   dataset groundPACSEigVecPSCF_did (1, i, h), the array
    #   valeValeGamma and no imaginary work array.
```

`valeStatesPSCF` is the pair `(valeDim, numStates)` that the
first set's access routine has already stored; the check in
`accessGroundPACSEigVecHDF5` is what makes it right for the second
file too.

### 80.6 The Transition Stage

**`subroutine optc` (`imago.F90`).** After the existing

```
    call populateStates
    call shiftEnergyEigenValues (occupiedEnergy)
```

add

```
    if doOPTC == 2:
        call openGroundPACSHDF5_PSCF (numStates)
        call readGroundPACSInitEnergies (numStates, occupiedEnergy)
```

and after the existing `call printOptcSpectra (doOPTC)` add

```
    if doOPTC == 2:
        call closeGroundPACSHDF5_PSCF
```

`inSCF` is 0 whenever `doOPTC == 2`, because job 105 stops in
`readJobID` (80.4). `subroutine optc` gains `numStates` from
`O_Input`, the two ground routines from `O_PSCFHDF5` and
`readGroundPACSInitEnergies` from `O_SecularEquation` in its `use`
statements.

**`computeTransitions` (`optc.F90`).** The two reads lose their
branch on the kind of calculation:

```
    if inSCF == 1:
        call readDataSCF  (h, i, numStates, 2, slab=1)
    else:
        call readDataPSCF (h, i, numStates, 2, slab=1)
    # 2 = the momentum matrix, for every kind of optical
    #   calculation.
```

and immediately after them, still inside the loop over the
k-points `i` of spin `h`:

```
    if doOPTC == 2:
        call readGroundPACSInitStates (h, i, numStates, 1)
```

Nothing else in `optc.F90` changes. The block of commented-out
code below the reads, which is the earlier form of these two
reads, is removed with this change: what it recorded is now
stated in DESIGN 49.3 and coded above.

### 80.7 Acceptance

Run in `jobs/claude/xanes/`, with k-point files whose
operations the typed cell has (DESIGN 49.7). The cells are the
eight-atom silicon cell with a silicon target and the nine-atom
quartz cell with an oxygen target, both at the 1s edge, and for
item 9 the quartz cell with a silicon target.

1. **The run ends normally.** `imago.py -pacs 1s` in a fresh
   near-edge directory returns 0. The directory holds
   `gs_iter-fb.dat`, `1s_iter-fb.dat`, `gs_pscf-eb.out` and
   `1s_pacs-eb.plot`, and the `runtime` file shows four engine
   calls.
2. **The edge energy.** The TEDiff of the 1s line of
   `imago.dat` equals the difference of the two last totals of
   the iteration files times 27.21138386, to the six decimals
   written. The first energy of `1s_pacs-eb.plot` is the
   largest multiple of the slack (5 eV) not above it.
3. **The ground-state file is read.** In a copy of the finished
   run, replace `gs_pscf-eb.hdf5` in scratch by a copy of
   `1s_pscf-eb.hdf5`, remove the spectrum, and repeat the
   request. The spectrum must differ from that of item 1. If it
   is identical to the last digit, the ground-state columns are
   not reaching the transition routines. The size of the
   difference is recorded: it is the effect of the choice of
   initial state that DESIGN 49.5 leaves to be measured.
4. **Nothing is repeated.** The request issued a second time in
   the finished directory runs no self-consistent cycle (the
   `runtime` file shows two engine calls) and reproduces the
   spectrum number for number.
5. **The refusals.** Each is reached and gives its message:
   `-scfpacs 1s`; `-pacs gs`; step 4 with the ground-state file
   removed from scratch; step 4 with a ground-state file made
   on a different post-SCF mesh; an iteration file whose last
   line is not marked converged.
6. **An edge energy given by hand is kept.** With the TEDiff of
   the 1s line set to a number before the request, the number
   is unchanged afterwards and the log says it was kept.
7. **The Gamma engine.** Item 1 on a cell whose post-SCF
   k-point file is the single point at the zone centre.
8. **The first set of handles is untouched.** `imago.py -optc`
   and `imago.py -dos` on the ordinary silicon cell, and
   `imago.py -dos 1s` in the near-edge directory, give the same
   output files before and after, number for number. These
   pass through the naming routines that 80.5 moved.
9. **An edge with several initial states, after another edge.**
   In the finished quartz directory of a silicon target, whose
   `PACS_INPUT_DATA` gives the 2p edge the initial states 3 to
   5, issue `imago.py -pacs 2p` after `-pacs 1s`. The run ends
   normally and leaves `2p_pacs-eb.plot`; the `runtime` file
   shows three engine calls for the second request (the ground
   state's cycle is skipped, and its post-SCF step starts and
   finds every k-point finished); the 2p line of `imago.dat`
   carries its own edge energy and the 1s line is unchanged.
   The control of item 3 is repeated on it. This is the one run
   that passes through the loop over several initial states in
   `readGroundPACSInitEnergies` and through a copy of more than
   one column. It does not separate the effect of the energies
   from that of the coefficients; silicon in quartz is chosen
   over the silicon crystal because its three 2p states are
   not degenerate by symmetry, so their spacing is not zero.
10. **The driver's own tests** (`src/tests/test_imago_near_edge.py`,
   no engine): the four step settings for the default and for
   given bases; `cycle_is_done` on a converged, an unconverged
   and a missing file; `update_pacs` on an unknown value, a
   given value, an edge with no line, and an unconverged
   iteration file.

### 80.8 The Energy Window on the Moved Energies (DESIGN 49.10)

**Status: written 2027-01-01 for BUG-044, after 80.1 to 80.7
were coded. Coded the same day; the five acceptance items
below pass, with the one exception stated in the record of
BUG-044 (the count of transitions is not printed, so its fall
in item 3 is inferred from the spectrum and not read).**

All of it is in `O_OptcTransitions` (`src/imago/optc.F90`).

**Seam inventory.** Read from the working tree on 2027-01-01
(commit `2ad5b75` with the changes of 80.6).

| Quantity | Where it comes from | Who sets it | When |
| --- | --- | --- | --- |
| `energyEigenValues (numStates, numKPoints, spin)` | `O_SecularEquation`; for a near-edge run the initial states already hold the ground state's energies (80.5) | `subroutine optc` | before `getEnergyStatistics` |
| `electronPopulation` | `O_Populate` | `populateStates` | before `getEnergyStatistics` |
| `maxTransEnergy`, `energyMin`, `energyCutoff` | module data; for a near-edge run `energyMin` is the edge energy rounded down to the slack and `maxTransEnergy = energyMin + energyWindowPACS` | top of `getEnergyStatistics` | before its loops |
| `firstOccupiedState`, `lastOccupiedState`, `firstUnoccupiedState`, `lastUnoccupiedState (numKPoints, spin)` | module data | `getEnergyStatistics`, for each spin `h` and k-point `i`: a search over the states, then an assignment that depends on the kind of calculation | in the one loop over `h` and `i` |
| `orbitalDiff` | module data, one number; set to `bigThresh` at the top of each spin, then `min (orbitalDiff, E(firstFin) - E(lastInit))` at each k-point | `getEnergyStatistics` | same loop, after the assignment |
| `transCounter (numKPoints, spin)` | module data | `getEnergyStatistics`: the count of pairs `(j, k)` that pass the tests; the count may lower `lastUnoccupiedState (i, h)` | same loop, last |
| `maxPairs` | largest `transCounter`; sizes `energyDiff`, `transitionProb` and the work arrays of the storing routines | end of `getEnergyStatistics` | — |
| the stored pairs | `computePairs` and `computePOPTCPairs`: the same double loop and the same tests as the count, storing `E_f - E_i` unmoved in `energyDiff` | called from `computeTransitions` | once for each spin and k-point |
| the move | `energyShift = totalEnergyDiffPACS - orbitalDiff`, added to `energyDiff (:, :, h)` | `computeTransitions` | at the end of each spin `h` |
| the energy scale of the printed spectrum | `energyMin` to `maxTransEnergy` | `O_OptcSpectra` | after `computeTransitions` |

What follows from it.

- **The test is written three times for the paths a near-edge
  run can take**: in the count (`getEnergyStatistics`) and in
  the two storing routines. Each compares `E_f - E_i` with
  `maxTransEnergy` and leaves the loop over final states when
  it is exceeded, which is right because the final states are
  in order of energy. The count sizes what the other two fill,
  so all three are changed together, to one function.
- **The count is in the same loop that finds `orbitalDiff`.**
  The loop is cut in two at the point where the count begins.
  Nothing in the first part uses a result of the count at an
  earlier k-point, and the count changes only the
  `lastUnoccupiedState` of its own k-point, so for a
  calculation with no move the two passes give what the one
  gave.
- **`orbitalDiff` as coded is the second spin's value by the
  time the move is made.** It is set to `bigThresh` once,
  before the first pass, and so becomes the minimum over both
  spins (DESIGN 49.10).
- **The move is needed in two routines** (the test, the move
  itself). It is computed once and kept in the module.
- **A fourth and a fifth form of the test** are in
  `selectBandedPairs` with the two banded routines, and in
  `computeSigmaE`. Neither can be reached with a move other
  than zero, and they are not changed (DESIGN 49.10).

**Module data.**

```
real :: energyShiftPACS
    # The move: what is added to E_f - E_i of every transition
    #   of a near-edge spectrum to place it in the finished
    #   spectrum.  Zero for every other kind of calculation.
```

**The test, in one place.**

```
logical function pastEnergyWindow (energyDiffOfPair):
    # True when the transition lies above the top of the
    #   requested range of the finished spectrum.
    return (energyDiffOfPair + energyShiftPACS > maxTransEnergy)
```

For a calculation with no move this adds zero, and the
comparison is the one made before.

**`getEnergyStatistics`.**

```
    ... the existing opening: the limits for each kind of
        calculation, the allocations, the initial values ...

    energyShiftPACS = 0
    if doOPTC == 2:
        orbitalDiff = bigThresh          # once, not once a spin

    # First pass: the states, the gaps and orbitalDiff.
    for h = 1 .. spin:
        for i = 1 .. numKPoints:
            ... existing, unchanged: the search over the states
                for the last occupied and first unoccupied; the
                ranges of a sigma(E) calculation; the
                assignment of the four state numbers by kind of
                calculation ...
            if doOPTC == 2:
                orbitalDiff = min (orbitalDiff,
                    energyEigenValues (firstUnoccupiedState(i,h), i, h)
                  - energyEigenValues (lastOccupiedState(i,h), i, h))
        ... existing, unchanged: the indirect gap of spin h and
            the printing of the two gaps ...

    # The move is now known for the whole calculation.
    if doOPTC == 2:
        energyShiftPACS = totalEnergyDiffPACS - orbitalDiff

    # Second pass: the count.
    for h = 1 .. spin:
        for i = 1 .. numKPoints:
            transCounter (i, h) = 0
            firstInit, lastInit, firstFin, lastFin =
                the four state numbers of (i, h)
            for j = firstInit .. lastInit:
                for k = firstFin .. lastFin:
                    if j >= k: cycle
                    if energyEigenValues (k, i, h) > energyCutoff:
                        lastUnoccupiedState (i, h) = k - 1
                        exit
                    currentEnergyDiff = energyEigenValues (k, i, h)
                                      - energyEigenValues (j, i, h)
                    if pastEnergyWindow (currentEnergyDiff): exit
                    transCounter (i, h) += 1
        maxPairs = max (maxPairs, maxval (transCounter (:, h)))

    ... the existing allocations from maxPairs ...
```

The statement that sets `orbitalDiff` to `bigThresh` inside the
loop over spins is removed. The lines written to unit 20 come
out in the order they did: the count writes nothing.

**`computePairs` and `computePOPTCPairs`.** In each, the one
line

```
    if (currentEnergyDiff > maxTransEnergy) exit
```

becomes

```
    if (pastEnergyWindow (currentEnergyDiff)) exit
```

**`computeTransitions`.** The move at the end of each spin uses
the module's number, and its local variable `energyShift` goes:

```
    if doOPTC == 2:
        energyDiff (:, :, h) = energyDiff (:, :, h) + energyShiftPACS
```

**Acceptance.** Run in `jobs/claude/xanes/`, against the files
of the runs of 80.7 made before this change.

1. **Ordinary optics unchanged.** `imago.py -optc` on the
   ordinary silicon cell gives the plot files of
   `cmp_new/ord`, byte for byte.
2. **A near-edge spectrum whose states end inside the window
   is unchanged.** Step 4 alone, repeated in copies of
   `nx_si8/si1_1` for the 1s and the 2p edge, gives the same
   two plot files, byte for byte.
3. **A near-edge spectrum with transitions above the window.**
   The same for `nx_qo/o1_4`: the file agrees with the earlier
   one to the printed digits up to a few electron volts below
   the top of the range, is nowhere higher, and the largest
   `transCounter` is smaller. Where the first difference lies
   is recorded.
4. **The control that gave nothing.** In a copy of
   `nx_si8_swap/si1_1` with the window back at 50 eV, step 4
   gives a spectrum that is not zero, and it agrees with the
   one the 250 eV window gave (`1s_pacs-eb.plot` there) over
   the 50 eV they share, but for the last electron volts.
5. **The Gamma engine.** Item 2 on `nx_si8G/si1_1`.

No spin-polarized near-edge run exists to test the one move
for both spins; that part rests on reading.
