## 26. The Basis-Quality Report

Written 2026-12-21 at the programmer's direction, before TODO R23
(the first trial bases), so that a basis is judged by stated measures
and not by eye. READ by the programmer the same day, with the five
rulings of 26.12; PSEUDOCODE 52 follows it. No code exists yet.
Serves VISION Principle 17 (a stable basis for each element) and
ARCHITECTURE 17.12.

### 26.1 The Problem

The automated tests of `basisContract` (PSEUDOCODE 51.12) establish
that the program solves its equation correctly in the list of
Gaussians it is given. They say nothing about whether the functions
that come out are a good basis. Because `basisContract` reproduces
`contract` to the printed digits, it also reproduces every weakness
of `contract`'s functions.

Three weaknesses were seen while the Grasp2K route was developed, and
all three are visible in the first silicon run of `basisContract`
(2026-12-20, `jobs/claude/basis_contract/r2_si_schroedinger`):

    function   basis      energy (Ha)   mean radius (Bohr)
    3s         minimal    -0.398        2.15
    4s         full       +0.196        3.46
    5s         extended   +1.340        2.51
    3p         minimal    -0.151        2.63
    4p         full       +0.286        3.51
    5p         extended   +1.295        2.59
    3d         full       +0.115        3.64
    4d         extended   +0.495        3.16

1. **Wrong order.** A function of higher n lies closer to the nucleus
   than one of lower n: 5s inside 4s, 5p inside 4p, 4d inside 3d.
2. **Limited reach.** Nothing extends past about 3.6 Bohr. Orbitals
   from Grasp2K, even those of triply charged ions, reach further.
3. **Bends.** Some functions (iron was the example) are visibly not
   smooth.

The likely common cause is that every function beyond the minimal
basis has a positive energy: the atom does not bind an electron
there, so the function is not an orbital of the atom but merely the
next solution that the finite list of Gaussians allows. Its shape is
set by the list. This is a reading of the table above and has not
been tested; the report of this section is the means of testing it.

### 26.2 What Is Built

One program, `basisQuality.py`, in `src/scripts/`. It reads a basis
in the form the engine reads, computes a fixed set of measures for
every radial function in it, optionally compares each function with a
reference, and writes a table for a person and a record for a
program.

It makes no basis and changes none. It does not decide whether a
basis is acceptable: it states measures, and it lists *findings*,
each of which is a measure that crossed a stated limit, with the
limit printed beside it. Whether a finding matters is for the reader.
The limits are inputs with defaults in a resource file,
`basisQualityrc.py`, as for every other script.

It starts no other program. Everything it reads is read as numbers
and labels; the records are read with `tomllib` (ARCHITECTURE 13).

### 26.3 The Functions That Are Analysed

A radial function of the basis file is

    R(r) = r^l * sum over k of c_k exp(-a_k r^2)

with the integral of R^2 r^2 equal to 1. The report works throughout
with

    P(r) = r R(r) = r^(l+1) * sum over k of c_k exp(-a_k r^2)

because P(r)^2 is the *radial probability density*: P(r)^2 dr is the
probability of finding the electron between r and r + dr, whatever
the direction. Every "position" below is a property of P^2. (R^2
itself is largest at the nucleus for every s function and says little
about where the electron is.)

Three sources of functions, in the order they will be needed:

- **A basis file** (`waveFn.dat` or `<element>.wf`), from `contract`,
  from `basisContract` or from `interFit.py`. One function for each
  (n, l). This is the whole of what the first version must read.
- **A `basisContract.toml` record beside it**, if present. It adds
  the energy of each function, which the basis file does not hold,
  and the equation that produced it.
- **A `basisContract.toml` record of a `dirac` run, alone.** There is
  no basis file for that equation (DESIGN 25.8). The functions are
  then the large components of each (n, l, j), from `large_coeffs`,
  each scaled to unit norm for the analysis, and the small-component
  weight is carried into the report as the record gives it. The two
  j partners of one orbital appear as two rows.

Because P is a sum of Gaussians, it and its first and second
derivatives are known at every r in closed form. The report never
differentiates numerically.

### 26.4 The Measures of One Function

**Identity.** n, l, twice j if the source has it, whether the
function is core or valence, the smallest basis that holds it
(minimal, full, extended), and its energy if a record gives one.

**Norm.** The integral of P^2, in closed form. It should be 1 to the
digits of the file; the departure is reported.

**Nodes: how many and where.** A node is a radius greater than zero
at which P changes sign. An orbital of quantum numbers n and l has
n - l - 1 of them, and the nodes are what keep it orthogonal to the
orbitals below it. The report gives:

- the position of every node, found by bracketing a sign change on a
  fine grid (26.6) and refining it on the closed form of P;
- the *weight of every lobe*: the probability between one node and
  the next (and from 0 to the first, and from the last outward). A
  sum of Gaussians with coefficients of alternating sign can change
  sign far out in its tail, where it holds 1e-12 of the electron;
  such a node is real but means nothing;
- the count of *significant* nodes, those that separate two lobes
  each holding more than a stated weight (default 1e-6), beside the
  expected n - l - 1.

A count that differs from the expectation is a finding.

**Position: the peak and the average.** Two definitions, as the
programmer asked, and both always reported:

- *the peak radius*: the radius at which P^2 is largest, that is, the
  top of the highest of its peaks. This is the most probable distance
  from the nucleus. It is found among the zeros of dP/dr, each
  refined on the closed form;
- *the mean radius*: the integral of P^2 r, in closed form. This is
  the average distance.

The two differ, and the difference is informative: a long thin tail
moves the mean outward and leaves the peak where it was. The report
also lists every other peak of P^2, with its radius and its height as
a fraction of the highest, since for a function with nodes the inner
peaks show how much of it sits in the core.

**Extent.** Three more radii, each the radius inside which a stated
share of the electron is found: r50 (the median), r90 and r99. With
the root-mean-square radius, the square root of the integral of
P^2 r^2, these describe how far the function reaches. r99 is the
measure of diffuseness used in the comparisons below.

**Reach against the limit of the list.** The yardstick is the
widest Gaussian available to the function's l, which is
r^(l+1) exp(-a_min r^2) with a_min the smallest exponent that l
uses. No function of the list falls off more slowly than this one
does at large r. The report gives the mean radius and r99 of that
single Gaussian and the function's own values as fractions of them.
A function near 1 is pressed against the wall of the list: its outer
shape is that of the list and not of the atom. This is the direct
measure of the second weakness of 26.1. A fraction above a stated
value (default 0.9) is a finding.

The fraction can exceed 1, and the first report showed it (silicon,
2026-12-21: 4s has 1.50 for the mean radius and 1.20 for r99; an
earlier form of this paragraph said no function could). A function
with nodes cancels its own inner part against the tighter Gaussians,
and what is left lies further out than the widest Gaussian alone,
though its tail still falls as that Gaussian's does. A fraction above
1 therefore says the same thing as a fraction near 1, more strongly:
the outer lobe is as far out as the list can put it.

**Tail.** For a bound orbital of energy E the outer tail falls as
exp(-q r) with q = sqrt(-2E), so the rate of fall, -d(ln|P|)/dr, is
nearly constant. A sum of Gaussians falls as exp(-a_min r^2), whose
rate of fall grows in proportion to r without limit. The report gives
the rate of fall at r90 and at r99; where the energy is known and
negative it also gives q beside them. A rate at r99 much above the
rate at r90 says the tail is the list's Gaussian tail and not an
orbital's. No finding is attached: every Gaussian basis has this
property far enough out, and the numbers are for comparison between
bases.

**Bound or not.** Where the energy is known, whether it is negative.
A valence function of positive energy is a finding, in the sense of
26.1: it is not an orbital of the neutral atom.

**Smoothness: counting the bends.** An orbital satisfies

    P'' = [ l(l+1)/r^2 + 2 (V(r) - E) ] P

so its curvature P'' vanishes in two kinds of place only: at the
nodes of P, and where the bracket vanishes, which are the *turning
points* at which the electron's kinetic energy is zero. A bound
orbital has one turning point if l = 0 (the outer one) and two if
l > 0 (an inner one as well, made by the l(l+1)/r^2 term). The number
of points where the curvature changes sign is therefore known in
advance:

    expected inflections = (n - l - 1) + (1 if l = 0 else 2)

Each one beyond that count is a bend the equation does not put there.
The report finds every sign change of P'' (bracketed on the grid,
refined on the closed form), keeps those lying where the function is
not negligible (|P| above a stated fraction of its largest value,
default 1e-3), and reports their number beside the expected number
and the radius of each. An excess is a finding, and the radii say
where to look on a plot. This needs no potential and no reference, so
it applies equally to a function from `contract`, from `basisContract`
and from a fit.

**Numerical health.** Two numbers already defined for the fitter
(DESIGN 19.9), computed here by the same routines so that the two
programs cannot disagree:

- the largest coefficient in magnitude;
- the cancellation factor: how many times larger the terms of the
  norm are than the norm itself. Its logarithm to base ten is the
  number of digits every matrix element of the function loses to
  subtraction.

### 26.5 The Measures of a Basis as a Whole

**Order.** Within one l, and one j where j is kept, both the mean
radius and the peak radius should grow with n. Each pair of
neighbouring functions for which either falls is a finding. This is
the first weakness of 26.1.

**Overlaps.** The overlap integral between every two functions of the
same l, in closed form. Solutions of one `contract` or
`basisContract` block are orthogonal, so anything but 0 off the
diagonal there measures the rounding of the file; fitted functions
are not orthogonal, and the table shows by how much.

**The list.** For each l: the number of exponents, the smallest and
largest, and the ratio between neighbours (constant for the present
lists). The summary also counts the findings of each kind.

### 26.6 The Grid

The closed forms give norms, mean radii and overlaps exactly. Nodes,
peaks, inflections and the radii r50, r90, r99 need a search, and the
search needs brackets. They come from one grid, evenly spaced in the
logarithm of r:

    from  r_first = 1e-3 / sqrt(a_max)
    to    r_last  = sqrt(40 / a_min)
    with  a stated number of points (default 4000)

a_max and a_min being the largest and smallest exponent the function
uses. At r_last the widest Gaussian has fallen to exp(-40), about
4e-18 of its value at the origin; inside r_first every Gaussian is 1
to six digits and P is its leading power of r. A sign change between
two neighbouring points is refined by bisection on the closed form to
a relative width of 1e-12. The enclosed probability, needed for r50,
r90, r99 and the lobe weights, is the closed-form integral of P^2
from 0 to r, which for Gaussians is a sum of error functions and
their relatives; where the PSEUDOCODE finds that closed form
unwieldy for high powers it may integrate on this grid instead, and
must then state the accuracy it reaches.

Two nodes closer together than one grid step would be missed. With
4000 points over the ten or so decades of a heavy element's list a
step is about half a percent of r, far finer than any feature a sum
of some twenty Gaussians a factor of two apart can make. The number
of points is an input so that the claim can be tested by doubling it.

### 26.7 Comparison With a Reference

Optional. A reference is one of:

- **Grasp2K orbitals, named by a basis definition of the fitter**
  (DESIGN 19.3). The definition is the TOML file that says, orbital
  by orbital, which finished run each is taken from: `3s` from
  `q0_ground`, `4s` from `q2_4s`, and so on. The programmer ruled on
  2026-12-21 that the comparison must follow it, because an orbital
  that the neutral atom does not occupy exists in Grasp2K only as
  the orbital of an ion, and which ion is exactly what a definition
  records. No rule inside the report could choose the run. The file
  written beside every fitted basis, `<name>.definition.toml`, is
  such a definition with every field filled in, so a trial basis can
  be compared with exactly the orbitals a fitted basis of the same
  element was made from;
- **another basis file**, for comparing two bases of one element,
  for example the shipped one and a trial.

The report does not read the runs itself. It hands the definition to
the fitter's own `load_definition` and `load_functions`, which read
every run through `org_radwavefn` and return one item for each
function with its label, the name of its run, and two functions on
one common grid: `original`, the orbital as Grasp2K gave it, and
`target`, the same after the compression the definition asks for
(DESIGN 19.6). The reference of the report is `original`. The
distance and the overlap are given against `target` as well where the
two differ, since `target` is what a fitted basis was asked to
reproduce.

Which reference function is set beside which basis function:

    basis function            reference function
    one for each (n, l)       Grasp2K: the item of that label from a
                              definition read with the kind
                              `one_component`, in which the fitter
                              combines the two j partners; another
                              basis: its function of the same (n, l)
    one for each (n, l, j)    Grasp2K: the item of that (n, l, j)
    (a `dirac` record)        from the same definition read with the
                              kind `two_component`, which keeps the
                              partners apart

The kind is set by the report from what it was given to analyse, and
the `kind` written in the definition file is not used: the same
definition serves both rows. A function of the basis that the
definition has no orbital for is reported as having no reference, and
an orbital of the definition that the basis lacks is listed as
absent from the basis; neither stops the report.

The basis function is evaluated on the reference's own radial grid
(a basis function can be evaluated anywhere; a Grasp2K orbital exists
only on its grid), and the reference's own integration weights are
used. The sign of the reference is chosen to make the overlap
positive. Then, for each pair:

- the *overlap*, the integral of P_basis P_ref: 1 for identical
  functions;
- the *distance*, the square root of the integral of
  (P_basis - P_ref)^2: 0 for identical functions. This is the
  fitter's `fit_error` (DESIGN 19.9) and is named as such so the two
  can be read together;
- *where the difference lies*: the radii inside which 10%, 50% and
  90% of the integral of (P_basis - P_ref)^2 has accumulated. A
  difference concentrated beyond the basis function's r90 is a
  shortfall of reach; one concentrated near the nucleus is something
  else;
- the reference's own node count, node positions, peak radius, mean
  radius and r99, obtained on its grid (the fitter's `sign_changes`
  for the count, with its threshold; linear interpolation for the
  positions, which is accurate to a small fraction of a grid step),
  and the difference of each from the basis function's;
- the *share of the reference left outside*: the probability the
  reference holds beyond the basis function's r99. For two equal
  functions it is 0.01. A value of 0.2 says a fifth of the reference
  electron lies where the basis function has effectively ended.

A Grasp2K orbital of a free atom or ion and a basis function made in
the potential of a neutral atom are not expected to be equal, and the
two programs treat exchange differently (ARCHITECTURE 17.9). The
comparison is a description of how they differ and carries no
findings.

### 26.8 What Is Written

Into the current directory, refusing to replace a file that exists:

- `basisQuality.txt`: for a person. One line for each function with
  the measures that fit a line (n, l, j, basis, energy, nodes found
  and expected, peak radius, mean radius, r99, reach fraction, bends
  found and expected, cancellation), then the order table, then the
  comparison lines if a reference was given, then the findings, each
  as one sentence with its limit. The same text goes to the screen.
- `basisQuality.toml`: every measure of 26.4 to 26.7, including the
  lists (node positions, lobe weights, peaks, inflection radii,
  overlaps), the limits in force, and the identity of every file that
  was read.
- `basisQuality.plot`, on request: r, then P(r) for every function,
  then the reference functions, in columns on the grid of 26.6, for
  the project's plotting tools. The bends and nodes the report lists
  can then be looked at where it says they are.

### 26.9 The Command Line

    basisQuality.py BASIS [--record FILE]
                    [--definition FILE | --other-basis FILE]
                    [--name NAME] [--plot] [--points N]
                    [limits: --lobe-weight, --reach-limit,
                     --bend-threshold]

`BASIS` is a basis file, or a `basisContract.toml` of a `dirac` run.
`--definition` names a basis definition of the fitter, whose runs are
the Grasp2K reference; `--other-basis` names a second basis file as
the reference. One or neither may be given, not both.
`--record` names the `basisContract.toml` that goes with a basis
file; without it, a file of that name in the directory of `BASIS` is
used if there is one, and the report says which was used or that none
was. `--help` states every default. The program records its command
line in the file `command`, as every runnable script does.

### 26.10 Seam Inventory

What the program consumes, where it comes from, and who wrote it.

**The basis file.** Written by `printWaveFns`
(`src/contract/printResults.f90`), by `writeWaveFnFile`
(`src/atomicBasis/contractOutput.f90`) or by `write_wf`
(`src/scripts/interFit.py`); renamed to `<name>.wf` by
`makeinput.py`. Read by the engine in `readRadialFns`
(`src/imago/atomicTypes.f90`), which is the definition of the
format: after the two lines of whole numbers of a function it reads
exactly N_l coefficients, N_l being the entry of `NUM_ALPHA_S_P_D_F`
for that l, and takes them as belonging to the FIRST N_l exponents of
`ALPHAS`. The report reads the file the same way.

No reader of this file exists in Python. `makeinput.py` moves through
it by counting lines and never forms a function; the test file
`test_basis_contract.py` has a private one written for check C. The
report's reader, `read_basis_file`, becomes the one reader, and the
test file is to use it once it exists.

*A defect found while writing this inventory, not part of this
work.* `contract` and `basisContract` both write, for a function of
angular momentum l, as many coefficients as the index of the last
exponent that l uses (`numBasisTerms`), while the header gives the
number of exponents it uses (`numBasisGaussians`), and the engine
reads the latter. The two agree only when each l uses an unbroken run
of exponents starting from the smallest. Every list in the shipped
database is of that kind, so nothing in use is affected; a list with
a gap (`1 0 1 1 ...`) would be misread by the engine without any
message. Recorded as TODO R32, and closed for `basisContract` by the
ruling of 26.12 item 5: it now refuses such a list. `contract` does
not, so the report still checks what it can of a file it is given:
it stops if a function has more or fewer coefficients than the
header gives its l.

**The record `basisContract.toml`.** Written by `writeRecordFile`
(`src/atomicBasis/contractOutput.f90`, PSEUDOCODE 51.10). Keys used:
`equation`, `light_speed_factor`, `alphas`, and of each `[[solution]]`
`n`, `l`, `two_j`, `role`, `energy`, `small_weight`, and for `dirac`
`large_coeffs`. A record whose `light_speed_factor` is not 1 is a
test result and is refused. The solutions of a record and the
functions of a basis file are matched by (n, l); a function with no
solution, or the reverse, stops the program.

**The Grasp2K reference.** A basis definition (a TOML file written
by a person or by `interFit.py`'s `write_definition`) and the runs it
names (`rwfn.out` and `record.toml` in `<runs>/<element>/<run>/`,
written by `graspElems.py`). The report reads none of these itself.
It calls, in `interFit.py`:

- `load_defaults()`, which reads the fitter's resource file
  `interFitrc.py` for the fields a definition leaves out;
- `load_definition(path, defaults)`, which reads the file with
  `tomllib` and returns a definition in which every value has been
  rebuilt and checked (`validate`); the report then sets the `kind`
  of that definition as 26.7 says before the next call;
- `load_functions(definition)`, which reads every run through
  `org_radwavefn.read_run`, refuses runs made on different radial
  grids, extends all to one grid, and returns `runs`, `items` and
  the valence radius. Of each item the report uses `label`, `run`,
  `class`, `original`, `target` and `compressed`; the grid and its
  integration weights are those of any one of `runs` (`r`,
  `weights`), all being the same after the call.

`load_functions` stops if a run named by the definition did not
converge and the orbital's entry does not say
`accept_unconverged = true`. The report inherits that refusal
unchanged: a reference that the fitter would not fit is not one to
compare against.

The path `runs` inside a definition is taken as written, relative to
the directory the report is run in, exactly as the fitter takes it.

**The fitter's measures.** `cancellation_factor`, `exact_norm`,
`evaluate_fit` and `sign_changes` are functions of `interFit.py`,
which the test suite already imports as a module. The report imports
them from there, by the programmer's ruling of 2026-12-21 (26.12
item 3). Importing `interFit` runs none of it: its command-line
entry is under `if __name__ == "__main__"`.

**What the report produces** is read by people and, later, by
whatever compares bases (R23, R25). Nothing existing reads it.

### 26.11 What Was Considered and Left Out

- **How well a function solves its equation, point by point**: the
  integral of (H P - E P)^2, which is zero for an exact solution.
  It is the most direct measure of quality there is, but it needs
  the potential, it is a different operator for each of the four
  equations, and it does not exist for a fitted function, which has
  no equation. Left for a second version, once the first has shown
  what the simpler measures miss.
- **Smoothness as a single number**, such as the integral of the
  square of the third derivative. Any such number is dominated by
  the region near the nucleus, where every core-penetrating function
  curves sharply and rightly. Counting inflections against the number
  the equation allows has no such bias and says where the bends are.
- **A pass or fail verdict, or a return code that depends on the
  findings.** The limits are first guesses, and a tool that fails a
  basis on a guessed limit would be switched off. The return code
  reports only whether the report could be made.
- **Judging the basis in a solid.** That is the work of the test
  runner (DESIGN 22): this report looks at the functions of the free
  atom and nothing else. The two are meant to be read together.

### 26.12 The Programmer's Rulings

All five were given on 2026-12-21.

1. **The name is `basisQuality.py`.** (`basis_gen.py` is the test
   runner of DESIGN 22 and `basisReport` would read as its output.)
2. **The defaults of the three limits stand for now**: lobe weight
   1e-6, reach fraction 0.9, bend threshold 1e-3 of the largest |P|.
   All three are guesses until the first reports on real bases
   exist, and are to be revisited then.
3. **The fitter's measures are imported from `interFit.py`.** The
   alternative, a library of their own imported by both programs,
   was set aside.
4. **The comparison with Grasp2K follows the fitter's basis
   definition**, which says orbital by orbital which run each is
   taken from. The first draft of this section took every orbital
   from the neutral atom's run; that cannot work, because the higher
   unoccupied orbitals can be made only in ions. 26.7 and 26.10 are
   written to the ruling.
5. **`basisContract` refuses a Gaussian list with a gap, for now.**
   This may be relaxed later, and not yet. The change is specified
   in PSEUDOCODE 51.6 and closes TODO R32 for `basisContract`;
   `contract` is left as it is.

### 26.13 Tests

Specified here so that PSEUDOCODE can state them exactly.

- **Hydrogen-like functions in closed form.** A single Gaussian
  r^(l+1) exp(-a r^2) has no node, a peak radius of
  sqrt((l+1)/(2a)), and a mean radius known in closed form; a
  difference of two Gaussians has one node at a radius that can be
  written down. Every measure of 26.4 against these.
- **A function with a planted bend.** A smooth function plus a small
  narrow Gaussian away from its nodes must show exactly two more
  inflections than the smooth one, at the planted place.
- **A node in the far tail** is found, given a lobe weight below the
  limit, and not counted as significant.
- **Order**: two functions made so that the higher n lies inside
  produce the finding; the same two exchanged do not.
- **The two readers agree**: a basis file written by `interFit.py`'s
  `write_wf` in a test, and one written in `contract`'s layout, read
  back to the functions they were written from.
- **The comparison of a function with itself** on a Grasp2K grid
  gives overlap 1, distance 0 and an outside share of 0.01.
- **The silicon table of 26.1** is reproduced from the files of
  `jobs/claude/basis_contract/r2_si_schroedinger`, by hand, as the
  first use.
