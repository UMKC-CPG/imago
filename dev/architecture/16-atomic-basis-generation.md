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
radial shapes in the present basis database come from `atomSCF`,
which solves the non-relativistic equation for a neutral atom.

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
   it drew from.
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
