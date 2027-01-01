## 17. Atomic Basis Generation by Solving the Atom in Gaussians

*Serves VISION Goal 9: "the atomic functions are made at the level of
the layer", by programs that are Imago's own. Governed by VISION
Principle 17: what these programs produce is stored once per element
under a named release and used unchanged from one calculation to the
next. This section places the programs. It is the second route to a
relativistic basis; the first, which fits orbitals computed by
Grasp2K, is ARCHITECTURE 16, and 17.9 states how the two stand to
one another. No DESIGN section exists yet for anything placed here.*

### 17.1 The Route, and the Chain It Starts From

**The route has three steps, and the basis is made in the third.**

```
   [1 atom] ──> potential of the neutral atom on a radial grid
                          │
   [2 fit]  ──> the same potential as a sum of Gaussians
                          │
   [3 solve] ─> the atom's one-electron equation solved again,
                this time in a fixed list of Gaussian functions
                and in the fitted potential; the solutions are
                the basis functions
```

Step 1 solves the atom self-consistently on a numerical grid and
keeps only its potential. Step 2 fits that potential. Step 3 takes
one list of Gaussian exponents for the element, builds the matrix of
the one-electron equation in those Gaussians for each angular
momentum, and diagonalizes it. Each solution is a set of coefficients
on the Gaussians, which is exactly the form in which the engine holds
a basis function. The lowest solutions are the core orbitals; the
next ones are the valence orbitals of the minimal, the full and the
extended basis.

**The basis in use today is made this way.** The three programs are
`atomSCF`, `gaussFit` and `contract`, run by `makeBDB.py` (steps 1
and 2, once per element) and `makeinput.py` (step 3, each time an
input is made). Three properties of that basis follow from the route
and not from any setting, and the new work keeps all three:

- **Nothing is fitted to an orbital.** A basis function is an exact
  solution within its list of Gaussians. No orbital has to be
  followed by a sum of Gaussians after the fact, so the difficulties
  that a fit brings (closely spaced exponents, large coefficients of
  opposite sign) do not arise.
- **The Gaussian list bounds the reach of every function.** No
  function can extend farther than the Gaussian of smallest exponent
  allows. An orbital that would be diffuse in the free atom is
  confined by the list; no separate compression step exists.
- **The unoccupied orbitals come from the same matrix.** The
  functions added in the full and extended bases are the next
  solutions of the neutral atom's own equation. No calculation on an
  ion is needed to make them.

**The present chain is non-relativistic at every step.** `atomSCF`
has a relativistic option that was never finished: the routine that
would integrate the Dirac equation is absent. `contract` builds the
non-relativistic kinetic energy and nothing else.

### 17.2 What Is Being Built

**Two new programs, in one new directory, `src/atomicBasis/`.**

| Step | Today | New | Status of the new program |
| --- | --- | --- | --- |
| 1 atom | `atomSCF` | `atomRSCF` | second to be built (17.6) |
| 2 fit | `gaussFit` | none | `gaussFit` is used as it is (17.4) |
| 3 solve | `contract` | `basisContract` | first to be built (17.3) |

**`basisContract` is built first, and it can be.** Step 3 needs only
a potential, and for a first version the potential that `atomSCF` and
`gaussFit` already produce will serve (17.4 says how well). So the
Dirac solve in Gaussians can be written, tested and used to make
trial bases before a relativistic atom program exists.

**The new programs are new code, not edits to the old.** `atomSCF`,
`gaussFit` and `contract` stay where they are and keep their
structure and their methods, so the basis in use today can still be
made by the route that made it. The new programs are free to take a
clearer structure than the old ones have.

**The old programs are not frozen line by line, and their results
are not held fixed to the last digit** (amended 2027-01-01 by the
programmer's ruling). Their source is read by students as the rest
of the package is, so it may be tidied to the standard of the rest.
PSEUDOCODE 79 did so: it wrote their roots as roots in place of
powers with a real exponent. What that did to each program is
measured in PSEUDOCODE 79.9:

- `contract` writes the same files as before.
- `atomSCF` agrees with its earlier results to rounding.
- `gaussFit` does NOT reproduce its earlier fits. Its search is
  sensitive to the last digit of its starting exponents, and one
  line now rounds them differently. A potential fitted with a build
  after commit `6190da1` is a different fit of the same data from
  one made before it, neither being the more correct. A database of
  fitted potentials is therefore made whole with one build, and is
  not patched element by element across that commit.

**One directory, because the two programs must agree.** The atom
program and the solve must use the same model of the nucleus, the
same value of the speed of light, the same labelling of orbitals and
the same form of the potential file. In the present chain each
program carries its own copy of such things and only the files
written by `makeBDB.py` join them. In `src/atomicBasis/` they are
modules that both programs compile, so the agreement is a property of
the build. The modules shared across all of `src/` (`kinds.f90`,
`constants.f90`, `radialGrid.f90`, the readers and writers) are used
as they are by every other subprogram.

### 17.3 `basisContract`

**It solves one of three equations, chosen in its input.**

- **Schroedinger.** One matrix for each orbital angular momentum l.
  This is what `contract` does, and for the same input the two
  programs must give the same functions; that is the first test of
  the new program.
- **Dirac.** One matrix for each pair of orbital and total angular
  momentum (l, j): s with j = 1/2; p with j = 1/2 and p with
  j = 3/2; and so on. Each solution has two radial parts, called the
  large and the small component.
- **Scalar relativistic.** The Dirac equation with its dependence on
  the direction of the spin averaged out before it is solved. One
  matrix for each l, as in the Schroedinger case, and one shape for
  each orbital (n, l). It keeps the contraction of the inner
  orbitals and the change of the orbital energies, and leaves out
  the difference between the two j values. The functions it gives
  are solutions of one stated equation and are orthogonal to one
  another, which an average of the two Dirac solutions of an orbital
  is not. This is the source of the one-component basis (17.5).
  Added on the programmer's ruling of 2026-12-20; DESIGN 25.4 states
  the equation.

The input can also ask for the Dirac equation with only the
j = l + 1/2 solution of each orbital, written as a one-component
basis. That solution is the one relativity changes least. It is a
case for the tests to compare with the scalar-relativistic basis,
not a second source of the basis to be released (DESIGN 25.2).

The non-relativistic case is a branch of the program in its own
right and not the Dirac branch run with a very large speed of light.
That limit is kept as a test of the Dirac branch (17.8), but as a
method it loses accuracy to cancellation between very large numbers.

**The large components use the element's Gaussian list; the small
components use functions derived from it.** In the Dirac branch the
large component of an orbital is expanded in the same Gaussians the
Schroedinger branch would use. The small component needs functions
of its own. They are not chosen freely: each is obtained from one
large-component Gaussian by a fixed rule (it is called kinetic
balance), and a solve that does not follow such a rule gives
solutions with no physical meaning. Stating the rule and the
one-centre integrals it needs is the main task of the DESIGN section.
Two consequences are known now and are placed here because they
reach beyond this program:

- For j = l + 1/2, the small-component function is a Gaussian of
  orbital angular momentum l + 1 with the same exponent. The small
  component of an f orbital is therefore of g type. This is where
  the g-type prerequisite named in 15.4 comes from.
- For j = l - 1/2, the small-component function has orbital angular
  momentum l - 1 but is not a plain Gaussian of that type: it carries
  a second term with two more powers of r. A basis function in the
  engine's file is r^l times a sum of Gaussians, which cannot hold
  that term. This matters only for the four-component kind (17.5).

**What it reads.**

- **The contraction input,** written by a script from the element
  data (17.7). It holds the element; how many core and valence
  orbitals there are of each angular momentum, for each of the three
  basis sizes; the Gaussian list (the smallest and largest exponent,
  how many, and which ones each angular momentum uses); the equation
  to solve; and the model of the nucleus.
- **The fitted potential,** written by `gaussFit`: the Gaussian
  exponents and coefficients of the atom's potential.

The contraction input of `contract` counts orbitals for each l. The
Dirac branch needs the count for each (l, j). The input states the
count for each l and the program applies it to both j values, since
an orbital (n, l) is core or valence as a whole (DESIGN 25.7).

**What it writes.** A basis file in the engine's present form (the
`.wf` body), and a record of the solve: the energy of every solution,
its mean radius, and the measures by which a basis is judged (17.8).

### 17.4 The Potential

**The potential is one function of the radius, in every equation.**
In the Dirac equation with a local-density potential, the same
potential acts on the large and the small component and on both j
values of a shell. There is no separate potential for either
component, and for a closed-shell or spherically averaged atom none
for either spin direction. The fitted-potential file therefore keeps
its present form, and `gaussFit`, which fits whatever curve it is
given, needs no relativistic counterpart. Should a shortcoming of
`gaussFit` itself be found, a replacement would be placed here then.

**A non-relativistic potential is an approximation whose error grows
with the nuclear charge.** The potential depends on relativity only
through the electron density that produces it.

- For light elements the density changes by about (Z/137)^2, near 1%
  for silicon, and the potential from `atomSCF` is adequate.
- For heavy elements it is not. Relativity pulls the s and the
  p (j = 1/2) orbitals toward the nucleus; the solve captures that in
  any potential. The contracted core then screens the nucleus more
  completely, and the d and f orbitals move outward and upward in
  energy in response. That second effect is a change in the potential
  and is missed entirely when the potential is non-relativistic.

So `basisContract` run in an `atomSCF` potential is a development
stage and a valid result for light elements. A relativistic basis
that is released for every element requires `atomRSCF` (17.6).

**The potential must be that of the engine's own approximation.**
VISION Goal 9 requires the same treatment of exchange and correlation
in the atom as in the engine. Both atom programs therefore use a
local-density functional the engine also offers, and the functional
used is recorded with the basis.

### 17.5 The Nucleus, and the Three Kinds of Basis

**The model of the nucleus is an input, and the first model is the
point nucleus the whole chain uses today.** The engine, `atomSCF` and
`contract` all write the attraction as that of a point charge, cut
off at long range by a Gaussian factor, plus a smooth remainder
(`nucAlpha` in `potTypes.f90`; the integrand of `nuclear3CIntg`
keeps the 1/r of a point charge). DESIGN 25.5 gives the evidence.

**Heavy elements will need a nucleus of finite size.** At a point
nucleus the Dirac s and p (j = 1/2) orbitals vary as a small negative
power of r near the origin, which no sum of Gaussians reproduces. The
power is negligible for light elements and grows with the nuclear
charge, and with it the dependence of the solve on the narrowest
Gaussians of the list. A nucleus whose charge is spread as a Gaussian
removes the difficulty and its integrals remain analytic. It is a
second model, added when heavy elements are taken up; the model and
its width for each element then belong to a shared module of
`src/atomicBasis/`. Whether a basis made with a finite nucleus may be
used with the engine's point nucleus, at which layers, and whether
the engine must change, is open (17.10 item 3).

**The relativistic equations yield all three kinds of basis** named
in 16.1, the first from the scalar equation and the other two from
the Dirac equation:

- **one-component**: one radial function for each orbital (n, l),
  the large component of the scalar-relativistic solution. The
  engine can read this today. Under VISION Goal 9 it is to be used
  with a layer that expects relativistic shapes, which today means
  the scalar layer;
- **two-component**: the large components of the two j partners kept
  apart. VISION Goal 9 names this as the form the basis of the
  spin-orbit layer may take;
- **four-component**: the small components kept as well.

**The basis file has room for the first two kinds and not, as it
stands, for the third.** Each function in the file carries a count of
components, twice its j, and a component number, written by
`contract` and read by the engine (`readRadialFns`,
`atomicTypes.f90`), which uses only the principal and orbital quantum
numbers and assumes one component. The two-component kind fits those
fields. The four-component kind needs the small component of
j = l - 1/2 (17.3), which the present form cannot hold.

**Only the one-component kind is to be produced for use at first.**
The other two are computed in every Dirac solve and are written to
the record, so that the program is never built in a way that serves
the first kind only.

### 17.6 `atomRSCF`

*Revised 2026-12-23 on the programmer's direction. A paragraph
marked RULED records his decision of that date.*

**It is step 1 at every level of relativity the route offers.** The
atom is solved self-consistently on a radial grid, in a potential
that is one function of the radius (17.4), with the nucleus model of
17.5. What the program is for is that potential: it writes the
converged potential in the form `gaussFit` reads, as `atomSCF` does.

**It solves one of three equations, the same three as
`basisContract` and under the same names** (17.3): `schroedinger`,
`scalar` and `dirac`. The potential depends on relativity only
through the density that produces it (17.4), so a potential is made
at the level of a layer when its density comes from the equation the
basis is afterwards solved with. The three choices follow from that:

- **`schroedinger`** is a branch in its own right, as in 17.3, and
  for the same input it must give the potential `atomSCF` gives
  (17.8, check 7).
- **`scalar`** solves on the grid the equation DESIGN 25.4 states
  for Gaussians: one radial function for each orbital (n, l).
- **`dirac`** gives each orbital a large and a small component,
  labelled by (n, l, j). The electrons of an orbital (n, l) are
  divided between its two j values in proportion to the number of
  states each holds, 2j + 1, so that a filled orbital fills both
  and a partly filled one is spread evenly over its states.

**One statement of the physics is laid down here and followed by
every later step.** The statement is: the equation, the
exchange-correlation functional, the treatment of spin, the nucleus
model, the speed of light, and the number of electrons in every
orbital. `atomRSCF` writes it into a record beside the potential, in
a form a program can read. The later steps take it from there
instead of being told a second time:

- `basisContract` solves in that potential. It is to refuse an
  equation or a nucleus model that differs from the record unless
  the input asks for the difference in so many words. The
  development-stage use of an `atomSCF` potential (17.4) is such a
  case.
- The basis carries the statement on, to the point where
  `makeinput.py` pairs a basis with the row of `xc_code.dat` that
  the user chose (15.3).

How the second and third steps read and enforce the statement is the
subject of R34 and R36 and is not placed here. What is placed is that
the statement has one origin, this program, and that nothing later
in the chain states the same physics independently.

**The functionals are the engine's, under the engine's names.**
The input names a functional as `xc_code.dat` names it (`wigner`,
`ceperley-alder`, `hedin-lundqvist`, ...). `atomSCF` has a numbered
list of its own (0 to 6), whose members and whose coding both differ
from the engine's; that list is not carried over. The first version
offers the three local functionals that do not use the gradient of
the density; `pbe` follows later. RULED 2026-12-23: it also holds
one functional the engine does not yet have, that of Vosko, Wilk
and Nusair, because the published atomic energies of check 5 (17.8)
were computed with it. Until the engine offers it (R45) it is a
reference functional: the record marks a run made with it, and no
basis is to be made from such a run.

**The functionals are coded a second time, for now, and a test
holds the two codings together.** RULED 2026-12-23. The engine's
routines are inside `potentialUpdate.F90`, and taking them out into
a module that both programs compile is a large change to the engine
that is not to be made yet (R38). Until it is, `atomRSCF` has its
own coding in one module of `src/atomicBasis/`. A comment at the
head of that module and a comment beside the engine's routines each
name the other copy and the test that compares them, so that nobody
changes one without learning of the other.

**Narrowed the same day, when the correction of the engine's
Ceperley-Alder routines (R42) began that module.** RULED 2026-12-23.
The module is `O_XCFunctionals` (section 18). `atomRSCF` compiles it
from its first version and takes from it every functional it holds:
Ceperley-Alder at once, the others as each is moved. Only a
functional that has not yet moved is coded a second time, under the
arrangement of the paragraph above. Today those are Wigner and
Hedin-Lundqvist.

**Ended 2026-12-25: no functional of the engine is coded a second
time.** RULED that day ("Let's not do the duplication. I changed my
mind."). Wigner and Hedin-Lundqvist move into `O_XCFunctionals` now
(18.8; DESIGN 30), the engine's own routines for them are deleted,
and so are the copies in `src/atomicBasis/`. The two paragraphs
above stand as the record of what was allowed for two days. What
`atomRSCF` still codes for itself is the reference functional of
Vosko, Wilk and Nusair, which the engine does not have (R45), and
the routine that chooses a functional by its name.

**The functional is evaluated behind one interface,** which is the
contract of 18.2: the density at a point (and, later, its gradient)
goes in; the energy for each electron and the potential come out.
Nothing else in `atomRSCF` knows which functional is in use. This is
what later lets the
functionals come from the `libxc` library, which the programmer
intends for the whole package, and lets a functional of Imago's own
be added beside them (R39).

**The relativistic correction to exchange is offered, as a choice
stated in the input and written in the record.** RULED 2026-12-23.
`atomSCF` applies such a correction when its relativistic flag is
set. The engine has none at any layer today. The engine is to gain
relativistic options, and what is built here is the seed the engine
is then matched to, so the correction is kept. Because it is part
of the statement of the physics, a basis made with it for an engine
that lacks it is a recorded mismatch, visible to the later steps,
and not a hidden one.

**Equal numbers of spin-up and spin-down electrons in the first
version.** RULED 2026-12-23. The atom is spherical, with whole or fractional
occupations, and one potential. A basis is not a property of a spin
arrangement (note of 2026-12-23, section 4), and the potential
database is not this program's business (17.10 item 8), so nothing
that is to be built now needs a spin-polarized atom. For a row of
`xc_code.dat` that is spin-polarized the atom uses the same
functional with no spin difference. The layer of VISION Goal 9 that
gives the two spin directions their own radial functions would need
a polarized atom; the program is designed so that the density and
the potential can later be held for each spin direction, and only
for `schroedinger` and `scalar`, since in the Dirac equation spin is
not a label an orbital carries.

**It writes its orbitals,** which `atomSCF` does not. Numerical
orbitals from the same equation and the same potential are the direct
check on what `basisContract` produces in Gaussians (17.8), and they
are what an orbital-fitting route (16) would take in place of
Grasp2K's if that were ever wanted.

**It writes measures of how far each orbital and the density
reach.** For every orbital: its energy, its number of nodes, the
radius of its largest peak, its mean radius, and the radii that
enclose 90% and 99% of its electron. For the density: the radii that
enclose stated fractions of the whole charge and of the valence
charge. The definitions are those of the basis-quality report
(17.12), so the numbers of the grid solution and of the Gaussian
solution can be set side by side. They go into the record, where
whatever sets an element's Gaussian list can read them (17.10 items
1 and 10). `atomSCF` computes several of them and prints them only
in its log.

**It is new code and not a completion of `atomSCF`.** The unfinished
relativistic option of `atomSCF` reuses the spin-up and spin-down
labels to mean the two j values, and its exchange-correlation step
then treats the unequal j populations of a closed shell as a net
spin. Untangling that inside a program the basis in use depends on is
a greater risk than writing the atom program afresh beside it.
`atomSCF` is nevertheless the second input to the design: the DESIGN
section carries an inventory of everything `atomSCF` does, each item
marked kept, changed or dropped with the reason, so that no decision
or opportunity in the old program is lost by not being noticed.

**The charged shell of `atomSCF` is carried over.** RULED
2026-12-23. `SHELL_CHARGE` and `SHELL_RADIUS` add a potential that
is constant inside a radius and falls as 1/r outside it. No shipped
atom uses it, and it is off unless the input asks for it. It is a
means of binding orbitals that the isolated atom does not hold,
which bears on 17.10 item 10. It is part of the statement of the
physics and is written in the record.

DESIGN 28 is the design.

### 17.7 The Driver, and How a Basis Reaches a Calculation

**The basis is made once and stored finished.** Today the third step
runs inside `makeinput.py` every time an input is made, from a
contraction input held in the database. For the new route the solve
is run once for each element when the database is made, and the
finished basis files are stored. That is what VISION Principle 17
describes, and the way in for a finished basis already exists: a
basis database of the second kind of DESIGN 20, which `makeinput.py`
recognizes by the finished file it holds and copies without running
any program.

**A basis set is a named directory** below `$IMAGO_DATA/atomicBDB/`
with one directory per element (16.6 item 2). Each element's
directory holds its basis files with and without the core
orthogonalized, and the inputs and records of all three steps, so
that the basis can be traced and made again.

**One script runs the three steps.** It writes each program's input
from the element data, starts the programs, and stores the results.
It is governed by ARCHITECTURE 13: a closed set of program names, a
list argument vector, `shell=False`, and input passed through a file
opened as standard input. Whether this is `makeBDB.py` extended or a
new script is open (17.10 item 5).

**Two options of `makeinput.py` act on `contract` at input time**
(`-subbasis` and `-basisVis`) and are refused for a finished basis.
What replaces them for the new route is open (17.10 item 6).

### 17.8 How the Programs Are Checked

Each check is one the program could fail.

1. **The Schroedinger branch against `contract`,** for the same
   input. Tests the new integrals and the output file.
2. **The Dirac branch with the speed of light made very large,
   against the Schroedinger branch.** Tests the Dirac matrix and the
   small-component functions.
3. **The Dirac branch for one electron in the field of a bare
   nucleus, against the known closed-form energies.** Tests the
   Dirac branch against an exact answer, with no fitted potential
   involved.
4. **`basisContract` against the numerical orbitals of `atomRSCF`,**
   in the same potential. Shows what the Gaussian list costs, orbital
   by orbital.
5. **`atomRSCF` against published Dirac local-density energies of
   atoms.** Tests the atom program.
6. **Orbitals against Grasp2K's** (16). Shows the size of the
   difference between a local-density and a Dirac-Fock atom.
7. **The `schroedinger` branch of `atomRSCF` against `atomSCF`,**
   for the same atom, grid and functional. Tests everything in the
   new atom program that is not relativistic: the grid, the
   potential of the electrons, the self-consistency loop and the
   potential file.

A basis made by this route is then judged as any candidate basis is:
on the reference systems of 16.7, by `basis_gen.py`, with the
measures of VISION Principle 17.

### 17.9 How This Route Stands to the Grasp2K Route

**Both exist; this one is where new work goes.** The programs of
ARCHITECTURE 16 are not retired. Grasp2K remains the outside
reference that the new programs are compared against, and its driver
and run record are what make that comparison repeatable.

**Why a second route.** Grasp2K solves the Dirac-Fock equations, and
no version installed here offers a local-density potential. The
engine uses a local-density potential. The core orbitals of the two
differ enough that a Grasp2K core in the engine's Hamiltonian changed
the total energy of silicon by tens of millihartree
(`dev/todo/atomic-basis.md`, AB22). The route of this section makes
the core, the valence orbitals and the unoccupied orbitals in the
engine's own approximation, which is what VISION Goal 9 asks.

**What carries over from 16 unchanged:** the three kinds of basis
(16.1), where a basis set is stored (16.6 item 2), and the reference
systems and the levels of testing (16.7).

**What does not apply to this route:** the recipe and the run record
of a Grasp2K calculation (16.3, 16.4), the choice of an ion for each
unoccupied orbital (16.6 item 1), and the compression of an orbital
before it is fitted (16.6 item 5). The question inside item 5 that
does remain is the smallest Gaussian exponent, which in this route is
the only limit on the reach of a function.

### 17.10 What Is Not Yet Placed

1. **The Gaussian list for each element.** The present lists (for
   silicon, 21 exponents from 0.12 to 200000 in a constant ratio)
   were chosen for the non-relativistic equation and a point
   nucleus. Whether they serve the Dirac branch with a finite
   nucleus, and how the smallest exponent is set, is decided by the
   tests of `dev/todo/atomic-basis.md`.
2. **How the two j partners are combined** into the one-component
   kind. SETTLED 2026-12-20: they are not combined after the solve;
   the scalar-relativistic equation of 17.3 is solved instead. What
   remains open is whether its solutions suit the engine's scalar
   layer in practice (DESIGN 25.11 item 4).
3. **The nucleus in the engine** (17.5).
4. **The four-component basis file** (17.5), which waits for the
   engine's side of that layer (15.4).
5. **The driver script** (17.7), and whether the element data it
   reads needs counts for each (l, j).
6. **`-subbasis` and `-basisVis`** for a finished basis (17.7).
7. **When `basisContract` replaces `contract`.** SETTLED 2026-12-20
   by the programmer: it will, once he is satisfied with three
   things, and not before: the quality of its results, its
   performance, and its integration with the rest of the package.
   Until then both programs are kept and `contract` makes the basis
   in use. The first check of 17.8 (the same functions as
   `contract`) is a condition of the judgment and not the whole of
   it.
8. **The potential database is not part of this work.** SETTLED
   2026-12-20 by the programmer. The potentials of isolated atoms
   serve only as starting potentials for the engine, and improving
   those is a separate activity with its own methods (8). Nothing
   placed in this section remakes or renames that database.
9. **The name of a basis set made by this route** (DESIGN 20.8 holds
   the same question for every basis set).
10. **What the functions a basis adds should be, and how a user
    chooses a basis.** Four connected questions, opened 2026-12-21
    to 2026-12-23 and on hold behind `atomRSCF`: what the added
    functions are for and what potential they are solved in; a
    `basis` keyword for `makeinput.py` that selects the range and
    the growth of a basis, with the basis still made when the input
    is built; a rule that gives each element its own smallest
    exponent (which bears on item 1); and one exchange-correlation
    functional through the atom, the basis and the engine. The
    measurements, the programmer's proposal and what he has decided
    are in `dev/notes/basis-strategy-2026-12-23.md`; the tasks are
    R33 to R37 of `dev/todo/relativistic-corrections.md`. Nothing
    of it is placed in this section yet.

### 17.11 Sections That Gain an Entry When Code Arrives

Sections 1, 2 and 4 (repository layout, module map, build system)
each gain `src/atomicBasis/` and its executables in the edit that
creates the directory, and not before. An executable added to the
directory later (`atomXCTest` on 2026-12-23; `atomRSCF` when its
sources exist) is entered in those sections in the edit that adds it.

### 17.12 Judging the Functions: the Basis-Quality Report

The checks of 17.8 establish that a program of this route solves its
equation. They do not establish that the functions it writes are a
good basis: a correct solve in a poor list of Gaussians gives poor
functions, correctly. The weaknesses seen in `contract`'s functions
(a higher function lying inside a lower one, a reach capped by the
smallest exponent, bends) pass every check of 17.8.

A separate tool therefore describes a finished basis by measures of
its radial functions: nodes, where the electron is most likely and
where it is on average, how far the function reaches against what
its list allows, how smooth it is, and how it differs from a
reference orbital. It is a script in `src/scripts/`, not a program
of `src/atomicBasis/`, for three reasons:

- it reads the basis file the engine reads, so it serves this route,
  the Grasp2K route (16) and the shipped basis alike, and gives the
  comparison with Grasp2K that 17.9 keeps that program for;
- its reference is a Grasp2K run, and the one reader of those is the
  Python library `org_radwavefn`;
- it makes nothing that a calculation consumes.

It states measures and lists findings against stated limits; it gives
no verdict. It looks at the functions of the free atom only. How a
basis behaves in a solid is the business of the test runner (DESIGN
22), and the two are read together. DESIGN 26 specifies it.
