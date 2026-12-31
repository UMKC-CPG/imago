## 75. Stating the Net Charge of a Cell
## (DESIGN 47; ARCHITECTURE 21)

### 75.1 What this codes

- In `src/scripts/makeinput.py` and `src/scripts/makeinputrc.py`:
  the option `-charge`, its default, its two refusals, the changed
  electron count, the tag `NET_CHARGE` in `imago.dat` and one line
  of the summary file.
- In `src/imago/input.f90` (module `O_Input`): the read of the tag
  and one new routine, `checkNetCharge` (NEW).
- In `src/imago/imago.F90` (the main program file): one call of
  that routine in `getImplicitInfo`.
- A new test file, `src/tests/test_makeinput_charge.py`.

The routines named below were read on 2026-12-30:
`_get_elec_and_states`, its three callers (`_print_imago_input`,
`_compute_and_print_mem`, `print_imago`) and the option parser in
`makeinput.py`; `readSharedControl` and `parseInput` in
`input.f90`; `getImplicitInfo` in `imago.F90` and its three calls;
`getAtomicSiteImplicitInfo` in `atomicSites.f90`; `readPotTypes`
in `potTypes.f90`; `readPotSites` in `potSites.f90`;
`readAndCheckLabel` in `src/readData.f90`. No section was used as
a model for the algorithm. Names marked NEW do not exist yet.

### 75.2 Seam Inventory

**Python side.**

| Quantity | Where it comes from | Who sets it | When |
| --- | --- | --- | --- |
| `rc["net_charge"]` (NEW) | `parameters_and_defaults` of the `makeinputrc.py` found in the working directory or under `$IMAGO_RC` (an installed copy, possibly older than the source) | the resource file, value 0; absent from an older copy | import |
| `settings.net_charge` (NEW) | `ScriptSettings` | from `rc`, then from `-charge` if given | start of the script |
| `settings.xanes` | `ScriptSettings` | from `rc`, then from `-xanes` | the same |
| `nuc_charge` | `_print_scf_pot` | sum over potential types of nuclear charge times atoms of the type | each file set |
| `num_total_core_states` | the basis step of `print_imago` | counted while the basis is written | each file set |
| `num_electrons`, `num_states_used` | `_get_elec_and_states` | computed on each call | three calls: `_print_imago_input` (the deck), `_compute_and_print_mem` (memory), `print_imago` (data kept for `print_summary`) |

Consequences.

- **All three callers take the count from the one function**, so
  the change is made inside it and no caller is edited for the
  count itself.
- **`_print_imago_input` writes the `SHARED_INPUT_DATA` block**,
  after it has called `_print_scf_pot` for the nuclear charge, and
  is the only writer of `NUM_ELECTRONS` in `src/`. The new tag is
  written by the same function, directly after it.
- **A core-hole job writes several file sets**, each through the
  same functions. The refusal of `-charge` with `-xanes` is made
  once, where the options are reconciled, before any file is
  written.
- **Scripts that call `makeinput.py`** pass their own option lists
  and do not name `-charge`; they receive the default and write
  neutral decks with `NET_CHARGE 0`. No other script in `src/`
  reads or writes either tag (searched 2026-12-30).

**Engine side.**

| Quantity | Module | Allocated by | Set by | When |
| --- | --- | --- | --- | --- |
| `numElectrons` | `O_Input` | scalar | `readSharedControl` | `parseInput`, every phase |
| `netCharge` (NEW) | `O_Input` | scalar | `readSharedControl` | the same, directly after `numElectrons` |
| `potTypes(:)%nucCharge` | `O_PotTypes` | `readPotTypes` | the same | `parseInput` |
| `numPotSites`, `potSites(:)%potTypeAssn` | `O_PotSites` | `readPotSites` | the same | `parseInput` |
| `coreDim` | `O_AtomicSites` | scalar | `getAtomicSiteImplicitInfo` | `getImplicitInfo`, after `parseInput` |

Consequences.

- **The check cannot be made inside `parseInput`**, because
  `coreDim` does not exist until `getImplicitInfo` has counted the
  core states. It is made in `getImplicitInfo`, directly after
  `getAtomicSiteImplicitInfo`, which is the first point at which
  every quantity in the table is set. That is before
  `initPotStructures` and long before any integral.
- **`getImplicitInfo` is called once in each of the three phases**
  (`imago.F90`, after each `parseInput`), so one call inside it
  covers all three.
- **There are two routines of this name, and only one runs.** The
  one the program calls is a routine of `imago.F90` itself. Module
  `O_LocalEnv` (`loen.f90`) holds another `getImplicitInfo` with
  nearly the same body, which nothing calls; a call placed there
  is never made. The call of `checkNetCharge` goes in the routine
  of `imago.F90`, and `loen.f90` is not edited.
- **`O_Input` may use the three modules.** `O_AtomicSites`,
  `O_PotSites` and `O_PotTypes` do not use `O_Input`, so no cycle
  is made; `O_Input` already uses `O_PotTypes`.
- **`populate.F90` changes `numElectrons` during a core-hole run**
  and restores it. Both happen after the check, which sees the
  value of the deck.
- **A stop in this module is a plain `stop` after lines written to
  unit 20**, as the two checks of the cutoffs in `readSharedControl`
  are. The file `fort.2` is then never written, and `imago.py`
  reports the run as failed.
- **Not verified by a run:** that `coreDim` of a core-hole deck
  equals the core states `makeinput.py` counted for it. The
  identity of DESIGN 47.5 was checked on ground-state decks only.
  Acceptance item 6 closes this before the change is accepted.

### 75.3 makeinput

**`makeinputrc.py`, `parameters_and_defaults`:** add, with the
miscellaneous defaults,

    "net_charge": 0     net charge of the cell, in units of the
                        proton charge

**`ScriptSettings.assign_rc_defaults`:**
`self.net_charge = rc.get("net_charge", 0)`. The fall-back is the
script's existing practice for an entry added to the resource file
(`xc_spacing_samp_gradient`, the convergence criteria): the file a
run loads is the installed copy under `$IMAGO_RC`, or one in the
working directory, and either may have been written before the
entry existed.

**The option parser:** one option, declared with the miscellaneous
options beside `-statefactor`:

    -charge Q    type int, default None, dest "charge"
    help: "Net charge of the cell in units of the proton charge:
           1 removes one electron, -1 adds one.  The engine
           completes a charged cell with a uniform background of
           the opposite charge.  Default: 0 (a neutral cell)."

**Reconciling the options** (where `args.statefactor` is taken):

    if args.charge is not None:
        settings.net_charge = args.charge
    if settings.net_charge != 0 and settings.xanes == 1:
        stop: "-charge cannot be combined with -xanes: a core-hole
               run changes its own electron count, and the two
               have not been examined together."

**`_get_elec_and_states`:** the first statement becomes

    neutral_electrons = int(nuc_charge - num_total_core_states[1]*2)
    num_electrons = neutral_electrons - settings.net_charge
    if num_electrons < 1:
        stop: "A net charge of {net_charge} leaves {num_electrons}
               valence electrons in a cell that holds
               {neutral_electrons} when neutral."

The rest of the function (the number of states from
`num_electrons`) is unchanged. Its docstring gains the sentence
that the count is the neutral count less the net charge, and why
the number of states follows it.

**`_print_imago_input`:** directly after the two lines that write
`NUM_ELECTRONS` and its value,

    write "NET_CHARGE"
    write settings.net_charge as a whole number

**`print_summary`:** directly after the line "Number of Electrons",

    "Net Charge of the Cell  =  {settings.net_charge}"

### 75.4 The Engine

**`O_Input`, module data:** `integer :: netCharge` (NEW), declared
beside `numElectrons`, with a comment that gives the sign: units of
the proton charge, +1 when one electron has been removed.

**`readSharedControl`:** directly after the read of `NUM_ELECTRONS`,

    readData(readUnit, writeUnit, netCharge, 'NET_CHARGE')

with the integer form of `readData` that `NUM_ELECTRONS` uses. An
absent tag stops the run inside `readAndCheckLabel`, with its
message.

**`checkNetCharge`** (NEW, in `O_Input`, no arguments):

    use O_AtomicSites, only: coreDim
    use O_PotSites,    only: numPotSites, potSites
    use O_PotTypes,    only: potTypes

    nuclearCharge = 0                                   (real)
    for i = 1 .. numPotSites:
        nuclearCharge += potTypes(potSites(i)%potTypeAssn)%nucCharge

    if |nuclearCharge - nint(nuclearCharge)| > 1e-6:
        write to unit 20:
           'The nuclear charges of the cell add up to' nuclearCharge
           'which is not a whole number. A cell with a fractional'
           'nuclear charge is not supported; state a net charge'
           'with the -charge option of makeinput instead.'
        stop

    neutralElectrons = nint(nuclearCharge) - 2 * coreDim

    write to unit 20:
       'Net charge of the cell asked for:' netCharge

    if numElectrons /= neutralElectrons - netCharge:
        write to unit 20:
           'NUM_ELECTRONS and NET_CHARGE of the input disagree.'
           'Electrons of the neutral cell:'    neutralElectrons
           'NET_CHARGE:'                       netCharge
           'NUM_ELECTRONS expected:'   neutralElectrons - netCharge
           'NUM_ELECTRONS found:'              numElectrons
           'Make the input again with makeinput and its -charge'
           'option; do not edit either number by hand.'
        stop

The routine carries a header comment that explains what a net
charge is, the sign, why the engine counts the neutral electrons
from its own data, and that the uniform background is what
completes a charged cell (DESIGN 46, 47).

**`getImplicitInfo` (`imago.F90`):** add `checkNetCharge` to the
names the routine already takes from `O_Input` and, directly after
`call getAtomicSiteImplicitInfo`,

    call checkNetCharge

### 75.5 Acceptance

Run under `jobs/claude/charged_cell/`, with a serial engine and an
overlay of the scripts built from the committed source and the
files of 75.1.

1. **A neutral deck gains two lines and nothing else.** For the
   8-atom silicon skeleton and the water skeleton of that
   directory, every file `makeinput.py` writes without `-charge` is
   the same as before the change, apart from `NET_CHARGE` and `0`
   in `imago.dat` and the new line of the summary.
2. **The option reproduces the hand-edited runs.** `-charge 1` and
   `-charge -1` on the 8-atom silicon cell write 31 and 33
   electrons, and the runs give the total energies of
   `runs_net_charge/silicon_p1_1_qp1` and `..._qm1` to the printed
   digits (-30.93672081 and -31.27824047), with 'Net charge of the
   cell asked for:' 1 and -1 in the output.
3. **An edited deck stops.** The neutral deck with its electron
   count changed by one stops in setup with the message of 75.4,
   writes no `fort.2`, and `imago.py` reports failure. The message
   is in the run's main output, which a failed run leaves in its
   scratch directory as `fort.20`.
4. **A deck without the tag stops** with "NET_CHARGE label not
   found".
5. **The refusals.** `-charge 40` on the 8-atom silicon cell (32
   valence electrons) and `-charge 1 -xanes` each stop
   `makeinput.py` with their message, and neither leaves a deck
   the engine can run. `-charge 1 -xanes` is refused while the
   options are read and writes nothing. `-charge 40` is refused
   where the electrons are counted, which is after the basis has
   been written: it leaves an `inputs/` whose `imago.dat` ends
   before `SHARED_INPUT_DATA`.
6. **A core-hole deck with no charge passes the check.** One
   `-xanes` job on a small cell runs through setup in its ground
   and excited file sets without stopping in `checkNetCharge`. If
   it stops, the identity of DESIGN 47.5 does not hold for such
   decks and this section is wrong: the code is not accepted and
   the design is taken up again.
7. **The 21 serial reference runs**, each with the two lines added
   to a copy of its kept deck, write the same three data files as
   `runs_net_charge/`.
8. **Tests.** `test_makeinput_charge.py` covers the count and the
   number of states for charges 0, +1 and -1, the two refusals,
   and the two lines of the deck; the whole Python suite passes.

---
