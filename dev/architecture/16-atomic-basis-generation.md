## 16. Atomic Basis Generation from Grasp2K

*Serves VISION Goal 9: the later relativistic layers need basis
functions that come from a relativistic atomic calculation, and
ARCHITECTURE 15.4 names "the atomic programs and the basis
database" as where those layers begin. This section places the
programs that produce such functions. DESIGN 18 specifies the
first of them. Governed by VISION Principle 17: what these programs
produce is stored once per element and used unchanged from one
calculation to the next, so every choice made here is made by a
rule for the elements in general and never for one material.*

### 16.1 What Is Being Built

A basis function in Imago is a radial shape, expressed as a sum
of Gaussian functions, attached to an angular momentum. The
radial shapes in the present basis database come from `contract`,
which solves the non-relativistic equation of a neutral atom in a
list of Gaussians, in the potential that `atomSCF` computed
(ARCHITECTURE 17.1).

**Standing of this route** (2026-12-20). A second route to a
relativistic basis is placed in ARCHITECTURE 17, and new work goes
there. The programs of this section are kept: Grasp2K is the outside
reference that the programs of 17 are checked against, and the
driver and run record here make that check repeatable. 17.9 lists
what of this section carries over to the new route and what does
not.

The work placed here produces radial shapes from Grasp2K, an
atomic program that solves the Dirac equation. Grasp2K returns
each orbital on a numerical grid, as a large and a small
component for each value of the total angular momentum j. Three
kinds of basis can be made from that one set of numbers:

- **one-component**: the two j partners of an orbital combined
  into one radial function, usable by the engine as it is today;
- **two-component**: the two j partners kept apart;
- **four-component**: the large and small components kept apart
  as well.

Only the one-component kind has a consumer in the engine today
(`readRadialFns` in `atomicTypes.f90` reads the fields that
would tell the kinds apart and uses only the principal and
orbital quantum numbers). The other two are named here so that
nothing in the three stages below is built in a way that could
serve the one-component kind only.

### 16.2 The Three Stages and the Files Between Them

```
   recipe ──> [1 driver] ──> numerical orbitals + run record
                                     │
                              [2 parser] ──> radial functions
                                     │        on a grid, per
                                     │        kind of basis
                              [3 fitter] ──> Gaussian exponents
                                              and coefficients
```

| Stage | Script | Reads | Writes |
| --- | --- | --- | --- |
| 1 driver | `graspElems.py` | a recipe, `isotopes.dat` | Grasp2K's files, `record.toml` |
| 2 parser | `org_radwavefn.py` | `rwfn.out` | grid functions |
| 3 fitter | `interFit.py` | grid functions | Gaussian basis text |

**The driver and the fitter are separate programs that exchange
only files.** Neither imports the other. Either can therefore be
rerun, replaced or inspected alone, and every file that crosses
that boundary is one a person can open.

**The parser is a library, not a program.** `org_radwavefn.py`
is imported by the fitter, which is its only user; nobody runs
it alone. It reads `rwfn.out` and returns the orbitals to its
caller in memory. The table above shows it as a stage because it
is a separate step of the work with its own rules (how the j
partners are combined, which components are kept), not because a
file passes between it and the fitter.

**The driver is the only stage that starts Grasp2K.** It is
governed by ARCHITECTURE 13: a closed set of program names, a
list argument vector, `shell=False`, and every answer to a
Grasp2K prompt passed through a file opened as standard input.

### 16.3 The Recipe

**A recipe is the complete statement of how one Grasp2K
calculation is to be done.** It names the element, the charge of
the ion, the orbital the calculation exists to produce (if any),
the electron configuration, which energy levels are optimized,
the radial grid, and the sequence of optimization steps with
their stopping conditions.

The recipe is the unit of everything that follows:

- **An orbital in a basis is identified by the recipe that made
  it.** A basis is a named list of (orbital, recipe) pairs. The
  occupied orbitals of an element usually share one recipe (the
  neutral atom); each unoccupied orbital usually has its own
  (an ion in which that orbital is occupied).
- **A new way of making an orbital is a new field or a new value
  in the recipe,** not a new program. This is where a
  "polarization" basis (a different list of orbitals) or a
  "compression" applied to the numerical orbital (a further
  recipe field read by the parser) attaches. The amount of
  compression is set by a rule that holds for every element
  (VISION Principle 17); the rule itself is item 5 of 16.6.
- **A recipe is data.** It is a TOML file or is built from
  command-line options by rule; it is never executed.

### 16.4 The Run Record

**Every driver run leaves a record beside its output:
`record.toml`.** It holds the recipe as it was actually run (the
configuration and grid written out in full, whether they came
from a rule or from the user), the location of the Grasp2K
programs, and what the calculation reported: whether it
converged, in how many cycles, the remaining inconsistency of
each orbital, the energy of each level, and the energy and mean
radius of each orbital.

The record serves two purposes. A stored basis function can be
traced to the calculation that made it and that calculation
repeated; and a set of runs can be compared in a table without
opening Grasp2K's own output.

The driver also keeps what each Grasp2K program printed, and the
answers it was given, as files in the run directory.

### 16.5 Where Runs Live

A run occupies one directory, `<element>/<recipe name>/`, below
the directory the driver is started in. The recipe name is built
from the charge and the target orbital (DESIGN 18.3), so the
runs for one element sit side by side and none overwrites
another.

### 16.6 What Is Not Yet Placed

Each of these is a decision for a later revision of this
section. None is settled by anything written above.

1. **The charge used for each unoccupied orbital.** The driver
   accepts any charge. The rule that chooses one for each
   element and orbital will be drawn from a survey of runs.
2. **Where a finished basis is stored and how `makeinput.py`
   draws from it.** The present database holds three nested
   lists per element (minimal, full, extended). A basis that is
   a named list of (orbital, recipe) pairs does not fit that
   form without change. VISION Principle 17 adds two things the
   store must carry: a name for each released version of the
   database, and a way for a calculation to record which version
   it drew from. **Settled in part on 2026-12-04:** a basis set
   is one directory named for the strategy that made it, holding
   one directory per element, and basis sets live at
   `$IMAGO_DATA/atomicBDB/<name of the basis set>/`; the present
   contraction inputs will move to
   `$IMAGO_DATA/atomicBDB/contracted/`. `makeinput.py` draws
   from one through `-basisdb` (DESIGN 20). The name of a basis
   set, the move, and the change of the default remain open
   (DESIGN 20.8).
3. **The contents of `isotopes.dat` that describe orbitals
   reached by substitution** (`NUM_SUBSTITUTIONS`, `ERWF`). The
   driver of DESIGN 18 does not read them. They stay in the file
   until item 2 is settled.
4. **The parser and the fitter.** Both exist and both need
   repair; neither is specified yet.
5. **The compression rule and the smallest Gaussian exponent.**
   The orbital of an ion reaches farther than a sum of Gaussians
   with a smallest exponent of 0.12 can follow, so the numerical
   orbital is compressed before it is fitted. How far, and
   whether the smallest exponent is one value for every element
   or follows from the size of the element, are decided together:
   the smallest exponent is itself a limit on how far a basis
   function may reach. Three things bear on the decision and
   none has been measured: the cost of longer-ranged functions
   (more integrals survive the negligibility cutoffs), the fact
   that the target is an electron in a solid and not in a free
   atom, and the near linear dependence that very diffuse
   functions bring to the eigenvalue problem. The tests that
   decide it are the tasks of `dev/todo/atomic-basis.md`.
6. **The fields that tag a reference system, and the program
   that runs the tests on them** (16.7). PLACED 2026-12-05: the
   tags are the `basis_development` table of DESIGN 5.7 rule 12,
   and the program is `src/scripts/basis_gen.py`, a client of
   kaleidoscope (9.7; DESIGN 22).

### 16.7 The Reference Systems

A basis is judged by calculations on real systems, and the
systems are chosen once so that two candidate bases are always
compared on the same ground.

**Two sets with two jobs.** A basis function responds to the
surroundings of its own atom: which neighbours it has, how far
away, how many, what charge the atom carries, and whether it
faces empty space. The lattice type and the space group do not
reach it directly; they exercise the program, not the basis.

- **The calibration set** spans kinds of surroundings with the
  smallest cells that show them. It is the only set whose results
  may decide how the basis is made.
- **The validation set** spans what the program must handle: the
  lattice types, a range of space groups, systems whose electrons
  are of special interest (superconductors, topological
  insulators), nanostructures, and amorphous models. It is run
  with a basis that is already fixed, and it reports what the
  method can and cannot do (VISION Principle 17).

Two kinds of system belong in the calibration set because they
strain a basis most: a system that faces empty space (a molecule
in a box, a single layer), where compression costs most, and a
solid at reduced volume, where the functions of neighbouring
atoms come closest to duplicating one another.

**Three levels.**

| Level | Run | Holds, for each element |
| --- | --- | --- |
| 1 quick | on every candidate basis | three or four cells |
| 2 thorough | before a basis is called stable | the wider range |
| 3 validation | on stable elements only | the validation set |

- **Level 1** takes minutes. Cells of 20 atoms or fewer: the
  elemental solid, a compound with a partner that takes electrons,
  a compound with a partner of another kind, and the elemental
  solid at three volumes.
- **Level 2** takes hours. Other charge states and numbers of
  neighbours, other crystal forms of the same compound, a
  molecule, a layer or thin slab, and at least one cell of 20 to
  50 atoms.
- **Level 3** is the validation set. Its systems are added as the
  elements they contain become stable.

**The set grows around stable elements.** The Level 1 systems of
an element contain, besides that element, only elements whose
basis is already stable. Hydrogen, carbon, nitrogen and oxygen are
therefore settled first: nearly every hydride, carbide, nitride
and oxide needs one of them. They are called the anchors.

**Every system is run at its measured geometry.** Nothing is
relaxed. A geometry that moved with the basis would mix two
changes into one comparison.

**One library of structures serves every use.** A reference
system is declared in the curation manifest (DESIGN 5.7), either
by its number in the Crystallography Open Database or by the path
of a structure file; the second form is how a molecule or a layer
enters. The structure is materialized under
`share/curation/structures/` (8.1). The same declarations already
supply the reference solids of the initial-potential database
(8.5). Each declaration carries tags -- the set, the level, the
elements it serves, the kind of bonding -- and each use selects
by tag. There is no second list. The tags are held in the
`basis_development` table of a declaration, under the keys
`role`, `cost_tier`, `tests_basis_of` and `chemical_setting` in
that order (DESIGN 5.7 rule 12; DESIGN 22.3 for the names). The
declarations are one format and one reader; whether basis
development and the potential database share a manifest file or
keep one each is the curator's choice, and the run settings of a
system are those of the file it is declared in.

**Where the declarations are kept** (settled 2026-12-06). The
manifest of the reference systems, and the structure files that
were written by hand, are source: no program can make them
again. They are tracked in the repository and installed beside
the pool of fetched structures:

```
src/data/curation/               tracked
  reference_systems.toml           the manifest: every reference
                                   system, with its tags
  hand_built/<name>.skl            structures written by hand:
                                   molecules, layers, slabs,
                                   tubes

share/curation/                  installed (8.1)
  reference_systems.toml           copied by the install
  hand_built/                      copied by the install
  structures/                      the pool: fetched CIFs and
                                   their skeletons, made on
                                   demand, shared with the
                                   potential database
```

The manifest names a hand-built structure by a path relative to
itself (`hand_built/h2.skl`), so the same file serves from the
repository and from the install. A structure taken from the
database is not kept in the repository: its number and revision
in the manifest are its source, and the pool is only a cache.
The hand-built files stay out of `structures/` so that the pool
can still be cleared whole. 8.1's rule that everything under
`share/curation/` can be made again still holds, the two
installed items being made again by an install.

**The first wave: H, C, N, O, Si, Fe.** The list below is the
plan; the manifest (`src/data/curation/reference_systems.toml`)
is the record, and where they differ the manifest is right. The
sixteen crystals were entered on 2026-12-06 with their numbers
and revisions in the database, and the atom count of each was
confirmed after conversion. Two entries differ from the plan as
first written: alpha-quartz is the P3_1 21 form (the mirror
image of P3_2 21, the same structure for this purpose), and the
database's Fe4N is listed in P-43m. The structures written by
hand were entered the same day: the eight molecules, each in a
cubic box of 15 Angstrom, graphene, and an unreconstructed
Si(100) slab of twelve layers. The carbon nanotube is postponed.
Atom counts are for the primitive cell.

Level 1:

| System | Atoms | Space group | Serves |
| --- | --- | --- | --- |
| diamond | 2 | Fd-3m | C |
| graphene | 2 | single layer | C, empty space |
| silicon | 2 | Fd-3m | Si |
| 3C-SiC | 2 | F-43m | C, Si; carbide |
| alpha-quartz | 9 | P3_2 21 | Si, O; oxide |
| bcc Fe, ferromagnetic | 1 | Im-3m | Fe; magnetic metal |
| fcc Fe, non-magnetic | 1 | Fm-3m | Fe; close-packed metal |
| Fe3Si | 4 | Fm-3m | Fe, Si |
| Fe4N | 5 | Pm-3m | Fe, N; nitride |
| H2, N2, O2 | 2 | molecule | H, N, O |
| CH4, H2O, NH3 | 3 to 5 | molecule | H, C, N, O |

Level 2:

| System | Atoms | Space group | Serves |
| --- | --- | --- | --- |
| graphite | 4 | P6_3/mmc | C; weak overlap of layers |
| 2H-SiC | 4 | P6_3 mc | C, Si; hexagonal form |
| stishovite | 6 | P4_2/mnm | Si with six neighbours |
| beta-Si3N4 | 14 | P6_3/m | Si, N; nitride |
| FeSi | 8 | P2_1 3 | Fe, Si; narrow gap |
| Fe3C | 16 | Pnma | Fe, C; carbide |
| hematite | 10 | R-3c | Fe, O; antiferromagnetic |
| dry ice | 12 | Pa-3 | C, O; molecular solid |
| benzene, SiH4 | 12, 5 | molecule | C, H, Si |
| a silicon slab | 12 to 20 | slab | Si; surface |
| a small carbon nanotube | 16 to 20 | tube | C; curvature |

Level 3 is chosen as elements arrive. Three limits apply to it
from the start. A topological insulator needs spin-orbit
coupling, which the engine does not have, so it waits for the
two-component layer (15.4). A metal depends on how the engine
fills partly occupied bands, and iron brings that into the first
wave. And hematite is a solid that the local density
approximation describes poorly; the calibration measures (total
energy, the overlap matrix, the settling of occupied energies)
hold there all the same.
