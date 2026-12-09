## 19. From Grasp2K Orbitals to a Gaussian Basis: Parser and Fitter

*Serves VISION Goal 9 under VISION Principle 17. ARCHITECTURE 16
places the parser and the fitter as the second and third stages
after the driver of DESIGN 18. PSEUDOCODE 45 will be the
specification of the code. This section is written before the
tests of `dev/todo/atomic-basis.md` have been run, and that is
deliberate: every quantity those tests are to decide is an input
here, with no value built into either program.*

### 19.1 The Problem

`org_radwavefn.py` reads the orbitals Grasp2K wrote and
`interFit.py` fits them with Gaussians. As found, they have these
faults.

1. **The parser drops grid points.** It discards the first point
   (r = 0) and, through a slip in its index arithmetic, the last
   point of every orbital as well.
2. **The two j partners are averaged without weights.** An
   orbital with l > 0 comes from Grasp2K as two functions, one
   for j = l - 1/2 and one for j = l + 1/2, which hold 2l and
   2l + 2 electrons when full. The parser treats them equally.
3. **The fitter fits the wrong target.** It divides the orbital
   by a power of r before fitting and gives every grid point the
   same weight. The grid is logarithmic, so most of its points
   lie within a hundredth of a Bohr of the nucleus, and the fit
   is governed by that region.
4. **The error is measured on the first few grid points only.**
   The sum that forms the error runs over the number of Gaussian
   terms, not over the grid.
5. **The equations are solved in their squared form** (the
   matrix A^T A, factored without pivoting). Gaussians in a
   geometric series are nearly dependent on one another, and
   squaring the matrix squares that difficulty.
6. **The compression has an error in its exponent** (a factor of
   one half too many) and sets the orbital to zero abruptly at
   its cutoff radius.
7. **Nothing about the fit is kept.** A fitted basis cannot be
   traced to the runs it came from, nor can the quality of the
   fit be read afterwards.
8. **Choices are built into the code:** a table of largest
   exponents by atomic number, the smallest exponent, the range
   of term counts.

### 19.2 What Is Built

```
  basis definition ──┐
                     v
  <run>/rwfn.out ──> parser ──> radial functions on the grid
  <run>/record.toml             (one per orbital of the basis)
                                   │
                                compression (if asked)
                                   │
                                  fit ──> exponents, coefficients
                                   │
                                measures ──> pass or fail against
                                   │         the tolerance
                                   v
                    <name>.wf, <name>_nocore.wf, fit_record.toml
```

The parser stays a library (ARCHITECTURE 16.2). The fitter is
the program. **One run of the fitter makes one basis for one
element** from one basis definition.

### 19.3 The Basis Definition

**A basis definition is the complete statement of how one basis
is made from finished driver runs.** It is a TOML file. It is to
the fitter what a recipe is to the driver (DESIGN 18.2), and a
definition with every field filled in is written beside the
output, so that running that file repeats the fit.

```toml
name = "si"                     # optional; see below
element = "Si"
kind = "one_component"
runs = "../survey_default"      # holds <element>/<run>/
reference_run = "q0_ground"

[compression]
method = "cutoff"               # or "none"
reference = "valence_radius"    # or "bohr"
multiple = 2.0
power = 4
applies_to = "valence"          # "valence", "added", "none"

[exponents]
series = "geometric"            # or "explicit"
smallest = 0.12
largest = [1.0e4, 1.0e6]        # two numbers: searched
terms = [16, 25]                # two numbers: searched

[tolerance.core]
fit_error = 0.001
energy_error = 0.0001
[tolerance.valence]
fit_error = 0.01
[tolerance.added]
fit_error = 0.02

[[orbital]]
label = "3s"
run = "q0_ground"
role = "valence"                # or "core"
basis = 1                       # 1 minimal, 2 full, 3 extended

[[orbital]]
label = "4s"
run = "q2_4s"
role = "valence"
basis = 2
```

The numbers in this example are placeholders. No value of any
field is decided by this section.

**`name` and `element` are different things.** `element` says
which atom the basis is for: it selects the directory of driver
runs that is read and must be a symbol of the table of elements.
`name` only sets the names of the files written (19.11). When it
is left out it is the element's symbol in lower case, so that the
fitter run in an element's directory of a fitted basis database
writes `si.wf`, the name `makeinput.py` looks for (DESIGN 20.2).
This one default is the element itself and so is not a value kept
in the resource file. The programmer ruled on 2026-12-04 that the
strategy by which a basis set is made is named by the top
directory of that set and never by the names of files inside an
element's directory, so within a basis set `name` is always left
at its default. A different name remains available for work
outside a basis set. (Until 2026-12-04 a definition built by rule
was named `q<Q>_<BASIS>`.)

**The charge of the ion is not a field.** It is chosen by naming
the run an orbital is taken from: `q2_4s` is the 4s orbital of
the doubly charged ion. The fitter knows nothing about charges.

**An orbital may carry its own `compression` table,** which
replaces the general one for that orbital. This is the override
that a rule for the elements in general needs: an exception is
written in the definition, in view, and no code changes.

**A definition comes from one of two places:** a file named on
the command line, or command-line options that build one by rule
(19.12). Defaults for fields that are left out come from the
resource file `interFitrc.py`, where each provisional value is
marked as provisional. Nothing is defaulted inside the program.

### 19.4 Reading a Run

The parser reads `rwfn.out` (the text form written by `readrwf`)
and `record.toml` from one run directory.

**The file.** After a first line `G92RWF`, each orbital is a
line of four fields (n, kappa, energy, number of points N), one
line holding one number, then three blocks of N numbers each:
the large component P, the small component Q, and the radii r.
Fortran `D` exponents are read as `E`. **Every point is kept,**
the one at r = 0 included.

**The grid.** Grasp2K places its points by one law for all
orbitals of a run,

```
  t_i = (i - 1) h,   ln(r_i / rnt + 1) + hp r_i = t_i ,
```

with `rnt`, `h` and `hp` stated in the record (DESIGN 18.7). An
orbital is written only as far as it is not negligible, so the
orbitals of one run have different lengths and each is the
beginning of the same grid. The parser takes the longest as the
grid and fills the shorter orbitals with zeros.

**The weights.** An integral over r is formed in the variable t,
in which the points are evenly spaced:

```
  integral f dr  =  h * sum_i  w_i f(r_i) (dr/dt)_i ,
  dr/dt = (r + rnt) / (1 + hp (r + rnt)) ,
```

with w = 1/2 at the two ends and 1 between (the trapezoid rule;
for a smooth integrand that vanishes at both ends its error
falls faster than any power of h). The parser returns the
products h w_i (dr/dt)_i as the weights of the grid. Every
integral in this section is a sum with these weights.

**Checks made on reading, each of which stops the program:**

- the radii in the file do not follow the law the record states;
- an orbital named in the record's configuration is missing;
- the integral of P^2 + Q^2 of any orbital differs from 1 by
  more than a stated limit (Grasp2K normalizes it to 1, so this
  tests the reading and the weights together).

**Runs used together must share one grid law.** The orbitals of
a basis come from several runs (the neutral atom and one ion per
added orbital). The fitter compares `rnt`, `h` and `hp` of every
run it reads and stops if they differ. Interpolation between
grids is not provided; the driver makes every run of an element
on one grid unless told otherwise.

### 19.5 The Radial Functions of Each Kind

**One-component.** For l = 0 there is one function, kappa = -1.
For l > 0 the two partners are combined with the weights decided
on 2026-12-01,

```
  P(r) = ( l P_(j=l-1/2)(r) + (l+1) P_(j=l+1/2)(r) ) / (2l + 1),
```

after the sign of the second has been chosen so that the
integral of the product of the two is positive. P is then
divided by the square root of the integral of P^2, so that
integral becomes 1. The small components enter only here: they
are the reason the integral of P^2 alone was below 1. Last, the
sign of P is chosen so that it is positive at small r.

**Two-component** returns each partner separately, rescaled in
the same way. **Four-component** returns P and Q of each partner
with the integral of P^2 + Q^2 left at 1.

**What the fit receives is the same for all three:** a list of
entries, each a label, a power of r, and a function on the grid.
The power is l + 1 for a large component and l' + 1 for a small
one, where l' is the orbital angular momentum of the small
component (l - 1 or l + 1 by the sign of kappa). The kinds
differ only in how the list is built and in how the result is
written. The fit and the measures of 19.8 and 19.9 are written
once and serve all three. **Only the one-component kind is
written to a file** (19.11), because only it has a reader in the
engine (ARCHITECTURE 16.1); asked for another kind, the fitter
prints the measures and writes the fit record but no basis file.

### 19.6 Compression

Compression changes the numerical function before it is fitted,
to bring an orbital of a free atom or ion toward the range that
orbital can have in a solid. **A compression is a named method
with parameters,** stated in the definition. Two methods exist
at first.

- `none`: the function is fitted as Grasp2K gave it.
- `cutoff`: the function is multiplied by

  ```
    exp( -(r / r_cut)^power )
  ```

  and divided by the square root of the integral of its square.
  The factor is smooth: it and all its derivatives are
  continuous, it is 1 at the nucleus, it is never exactly zero,
  and nothing is set to zero at any radius. Inside `r_cut` the
  orbital is nearly untouched (at half of `r_cut` with `power =
  4` the factor is 0.94); beyond it the orbital falls away
  quickly. `power` sets how sharply. With `power = 2` the factor
  is itself a Gaussian, which a Gaussian basis can follow
  exactly; a larger power leaves the inner part more nearly
  alone and bends the orbital more abruptly near `r_cut`.
  `r_cut` is `multiple` times a reference length. With
  `reference = "bohr"` the reference length is 1 Bohr and
  `multiple` is the radius itself. With `reference =
  "valence_radius"` it is the largest mean radius (the integral
  of P^2 r) among the valence orbitals of the definition that
  are taken from `reference_run`, which by default is the neutral
  atom. One value of `multiple` then states the same compression
  for every element, which is the form of rule that VISION
  Principle 17 asks for.

`applies_to` says which orbitals are compressed: `valence`
(every orbital whose role is valence; the default, decided
2026-12-03), `added` (only those whose run has a target, that
is, the orbitals unoccupied in the neutral atom), or `none`.
Core orbitals are never compressed.

**A further method is a further name,** with its own parameters,
and no other part of the fitter changes. More methods than these
two are expected. Each is one function that takes the grid, the
numerical orbital and the method's parameters and returns the
changed orbital; the fitter finds it by its name in a table of
methods. The form of `cutoff` and its `power` are themselves
inputs to the tests (task AB5); nothing here asserts they are
right.

**What compression costs is measured, not assumed.** The energy
of each compressed orbital is compared with the energy of the
same orbital before compression (19.9). That difference is the
physical price of the compression in the orbital's own atom, and
it is reported for every compressed orbital.

### 19.7 The Exponents

All radial functions of an element share one ascending list of
exponents. A function of angular momentum l uses the first N_l
of them, the most diffuse ones. This is fixed by the file the
engine reads (19.13), which holds one list and four counts, with
N_s >= N_p >= N_d >= N_f.

The list is stated in one of three ways.

- `series = "geometric"`: N exponents from `smallest` to
  `largest`,

  ```
    a_k = smallest * (largest / smallest)^((k-1)/(N-1)) .
  ```

  `largest` and `terms` are each one number, used as given, or a
  pair of numbers, which is a range to be searched (19.10).
  `smallest` is always one number. It is never searched: it is a
  property of the basis that the tests of task AB3 set, and a
  search would move it wherever the fit happened to be best.
- `series = "widening"`: N exponents from `smallest` to
  `largest`, closely spaced at the diffuse end and steadily
  wider toward the tight end. The step from one exponent to the
  next, measured in the logarithm, grows by the same amount each
  time:

  ```
    ln a_(k+1) - ln a_k = d * ( 1 + (growth - 1) (k-1)/(N-2) ),
  ```

  k = 1 .. N-1, with d fixed by the two ends. `growth` is the
  last step over the first; `growth = 1` is the geometric
  series. It is one number or a pair to be searched, like
  `largest`. The list still has a fixed, small number of
  parameters whatever its length (three: the two ends and
  `growth`), so it remains a rule and not a set of adjustable
  exponents.

  *Why it helps.* The functions of an element make opposite
  demands on one shared list. A core orbital needs very large
  exponents, but few of them: near the nucleus it is smooth on a
  logarithmic scale. A valence orbital, above all a compressed
  one with several sign changes, needs many closely spaced small
  exponents. A geometric series spaced closely enough for the
  second spends most of its terms where only the first is
  served. Measured on silicon (extended basis, added orbitals
  from the doubly charged ion, the provisional compression and
  tolerances, every function using the whole list): one
  geometric series passes with 36 exponents; a widening list
  passes with 18 (`growth = 6`, neighbouring ratios from 1.26
  to 3.95). A list of two geometric parts joined at an exponent
  of 3 passes with 22. The probe is
  `jobs/claude/grasp_basis/fitter_check/series_probe.py`. One
  element is not a rule; whether the gain holds across the
  elements is for the tests to show.
- `series = "explicit"`: `values`, the list itself, and
  `terms_by_l`, the four counts. Nothing is searched. This form
  lets two bases differ in exactly one exponent, which the map
  of stability against the smallest exponent needs: a geometric
  series with a new `smallest` moves every exponent at once.

### 19.8 The Fit

For one radial function P of power p = l + 1, the coefficients
c_k of

```
  P_fit(r) = r^p * sum_k c_k exp(-a_k r^2)
```

are those that make the integral of (P - P_fit)^2 smallest. With
the weights of 19.4 this is a linear least-squares problem: the
matrix has one row per grid point and one column per exponent,
each row multiplied by the square root of its weight. Each
column is first divided by its length. The problem is solved by
singular value decomposition (`numpy.linalg.lstsq`), with the
cutoff on small singular values an input (`rcond`). The squared
form of the equations is not used (fault 5).

The fitted function is then rescaled to unit norm, using the
exact integral

```
  integral r^(2p) exp(-(a_j + a_k) r^2) dr
      = Gamma(p + 1/2) / ( 2 (a_j + a_k)^(p + 1/2) ) .
```

**The coefficients written are those of G(r) = sum c_k
exp(-a_k r^2), where the basis function is R = r^l G and the
integral of R^2 r^2 is 1.** That is the convention of the
present basis files (verified on `contract1_si.wf`).

The fit of one function does not depend on any other function,
so all functions of one l are solved together against the same
matrix.

### 19.9 The Measures of a Fit

For each orbital the fitter computes and records the following.
All refer to unit-norm functions P on the grid.

1. **Fit error:** the square root of the integral of
   (P_fit - P)^2, where P is the function that was fitted (the
   compressed one, if compression was applied). It is 0 for
   identical functions and 1.41 for functions with no overlap.
2. **Sign changes** of P and of P_fit, counted where the
   function exceeds a thousandth of its largest magnitude. A
   poor fit shows itself in oscillations the orbital does not
   have.
3. **Mean radius** of the orbital as Grasp2K gave it, after
   compression, and after the fit.
4. **Energy** of each of those same three functions, defined
   below, and the two differences: *the cost of compression*
   (compressed minus original) and *the energy error of the fit*
   (fitted minus the function that was fitted).
5. **The size of the coefficients:** the largest magnitude of
   c_k and the condition number of the fit's matrix. Large
   coefficients of alternating sign mean the function is built
   from cancelling terms.
6. **Overlaps on the atom.** For each l, the overlap of every
   pair of fitted functions of the element, beside the same
   overlap of the numerical functions. A valence function is
   made orthogonal to the core functions inside the engine, so
   an error in a core function passes into every valence
   function of that l; this table shows it. Nothing is corrected
   on account of it.
7. **The cancellation factor** (added 2026-12-08; task AB22).
   The norm of the fitted function is a sum over pairs of terms,

   ```
     sum over j, k of  c_j c_k Gamma(p + 1/2)
                       / ( 2 (a_j + a_k)^(p + 1/2) ) ,
   ```

   and the factor is the sum of the magnitudes of those terms
   divided by the magnitude of their sum. It is 1 for a function
   whose terms all have one sign. Its logarithm to base ten is
   the number of digits that every matrix element of the
   function loses to subtraction, of the sixteen that double
   precision holds. It is computed in decimal arithmetic of
   fifty digits from the coefficients and exponents as they are
   written to the file, because ordinary arithmetic cannot state
   a factor near or above 1e16.

   **It is recorded and printed, and nothing is decided by it.**
   It is not a tolerance, it does not enter the verdict on an
   orbital and the search does not look at it (the programmer's
   ruling of 2026-12-08: record it first; if anything is done
   about cancellation, the first step is to limit the spacing of
   the exponents by construction, not to steer the fit by this
   number). For scale, measured that day
   (`jobs/claude/ab22/`): the basis Imago ships has factors of 1
   to 9 for occupied orbitals and up to 1e3 for unoccupied
   ones, with a ratio of 2 between neighbouring exponents; the
   compressed fits of Stage 1 have 6e4 to 2e10 with ratios of
   1.09 to 1.19; the uncompressed fits reach 5e17.

**The energy of a radial function** is

```
  E[P] = integral ( (1/2) P'^2 + l(l+1) P^2 / (2 r^2)
                    + V(r) P^2 ) dr ,
  V = -Z/r + V_H(r) + V_x(r) ,
```

in Hartree. V_H is the electrostatic potential of the electrons
of the run the orbital came from, and V_x is the exchange
potential of the local density approximation for the same
density:

```
  n(r)   = sum over orbitals a of  q_a ( P_a^2 + Q_a^2 ) ,
  V_H(r) = (1/r) integral_0^r n ds + integral_r^inf (n/s) ds ,
  V_x(r) = -( 3 n / (4 pi^2 r^2) )^(1/3) .
```

The occupations q_a are those of the run's configuration as its
record states it, an occupation of an orbital with l > 0 being
shared between its two partners in the proportion 2l to 2l + 2.
The derivative P' is taken by the same finite-difference formula
in t for all three functions, the fitted one included (it is
first evaluated on the grid). An error of the formula then
enters the three energies alike and leaves their differences
clean; the exact derivative of the fitted function serves as a
test of the formula.

**The measures describe the numbers that are written.** The
exponents are rounded to the digits of the file before the fit
is made, and the coefficients are rounded to the digits of the
file before any measure is computed.

This energy is a measuring stick and not a physical result. The
same V is used for the three functions of one orbital, so the
differences state how much each change to the function costs.
It is not the energy Grasp2K reports for the orbital: the
kinetic term is the non-relativistic one, the nucleus is a
point, and exchange is local. The kinetic part of each
difference is printed separately, since it depends on no model
of V. For the innermost orbitals of a heavy element the fit
cannot follow the relativistic form of the function at the
nucleus, and the kinetic part will show it; what that means for
a tolerance is for task AB7 to say.

### 19.10 The Tolerance and the Search

**A tolerance is a limit on the fit error, a limit on the
magnitude of the energy error of the fit, or both,** stated
separately for three classes of orbital: `core`, `valence` (the
valence orbitals occupied in the neutral atom) and `added`. An
orbital passes if it is within every limit stated for its
class and, for every class, if the fitted function has the same
number of sign changes as the function that was fitted (19.9,
measure 2). The last condition needs no model, and a poor fit
is known to break it. A basis passes if every orbital passes.

**With nothing to search,** the fit is made once and judged.

**With a range of `terms`, of `largest`, or both,** the fitter
looks for the smallest basis that passes:

1. For N from the lower to the upper bound of `terms`: for each
   trial `largest` (values evenly spaced in the logarithm
   across its range; how many is an input) and, for a widening
   series, each trial `growth` (likewise), fit every function
   with all N exponents. If any trial passes, keep the one whose
   worst orbital is furthest inside its limit, and stop
   increasing N.
2. With that list fixed, lower N_p as far as every p function
   still passes, then N_d no higher than N_p, then N_f.

The cost of a basis in the engine grows with the number of
exponents, which is why the smallest passing basis is wanted.

**If nothing passes,** the trial that came closest is written
all the same, the fit record states that the tolerance was not
met and by which orbitals, and the fitter ends with a non-zero
status. The person running it decides what follows (VISION
Principle 16).

### 19.11 What Is Written

Into the directory the fitter is started in:

- **`<name>.wf`**: the basis in the form the engine reads
  (19.13), core functions and valence functions listed apart.
- **`<name>_nocore.wf`**: the same functions with none assigned
  to the core; those that were core are listed as valence
  functions of the minimal basis. `makeinput.py` uses a file of
  this form for an atom whose core is excited.
- **`<name>.fit.toml`**: the fit record. It holds the definition
  as it was run with every field filled in; for each run that
  was read, its name, its date, the driver version and whether
  it converged, copied from that run's `record.toml`; the
  reference length of the compression; the exponents and the
  four counts; every measure of 19.9 for every orbital;
  whether each orbital and the basis as a whole passed; and the
  identity of the code that made it (below).
- A table of the measures on standard output.

**The code that made a basis is identified by its git version.**
The fit record carries the answer of `git describe --always
--dirty` for the directory the fitter is in, which is how the
driver identifies itself in each run's record (DESIGN 18). One
scheme serves both programs, so the fit record states the
fitter's version and each run's driver version in the same
terms. Where git is absent or the fitter is not in a
repository, the version is recorded as "unknown" and the fit
goes on.

**An orbital from a run that did not converge is refused**
unless its entry in the definition says `accept_unconverged =
true`. Using one is then a visible act, recorded in the fit
record.

Where these files are stored for use, and how a calculation
finds them, is not settled here (ARCHITECTURE 16.6 item 2, task
R17).

### 19.12 The Command Line

```
interFit.py [options] --definition FILE
interFit.py [options] ELEM BASIS --charge Q
```

The second form builds a definition by rule. `BASIS` is `MB`,
`FB` or `EB`. The orbitals and the basis each first appears in
are those the driver uses for the same `ELEM BASIS` (DESIGN
18.9); an orbital occupied in the neutral atom is taken from
`q0_ground` and every other from `q<Q>_<orbital>`. There is no
default charge, as in the driver.

| Option | Meaning |
| --- | --- |
| `--runs DIR` | where the driver runs are |
| `--name NAME` | name of the files written (19.3) |
| `--kind KIND` | `one_component`, `two_component`, ... |
| `--compression METHOD` | 19.6 |
| `--multiple X`, `--power X` | parameters of `cutoff` |
| `--reference NAME` | `valence_radius` or `bohr` |
| `--applies-to WHICH` | `added`, `valence`, `none` |
| `--smallest X` | smallest exponent |
| `--largest X [X]` | one value, or a range to search |
| `--series NAME` | `geometric` or `widening` |
| `--growth X [X]` | one value, or a range to search |
| `--terms N [N]` | one value, or a range to search |
| `--write-definition` | write the definition; fit nothing |

An option overrides the same field of a definition file. The
options of the present program (`-comp`, `-shrink`, `-tol`) are
withdrawn.

### 19.13 Seam Inventory

What the parser and fitter consume and produce, and who owns
each.

- **The orbitals P, Q and r:** `<run>/rwfn.out`, the text file
  written by `readrwf` under the driver.
- **The grid law, the configuration and the convergence:**
  `<run>/record.toml`, written by the driver (DESIGN 18.8).
- **The atomic number:** `element_data.ElementData`, as in the
  driver.
- **The orbitals of each basis and which of them are core:**
  the `VALE` and `CORE` lines of `isotopes.dat`, the file the
  driver takes its targets from. The parser has its own short
  reader of those lines, because the driver and the fitter do
  not import one another (ARCHITECTURE 16.2).
- **Defaults:** `interFitrc.py` in `$IMAGO_RC`, rewritten for
  the fields of 19.3.
- **`<name>.wf`:** written by the fitter; read by `makeinput.py`
  and then by `readRadialFns` in the engine.

**Two meanings of "core" meet here.** The role `core` in a basis
definition is the set of orbitals the engine orthogonalizes out
of its eigenvalue problem; it is the `CORE` line of
`isotopes.dat`. The `core` of a driver recipe is the set of
closed inner subshells Grasp2K is told about, which the driver
derives from that line and may alter (DESIGN 18.4). They need
not be the same set, and the fitter uses only the first.

**`isotopes.dat` and `elements.dat` describe the same orbitals
for all 103 elements.** The comparison is of the `CORE` and
`VALE` lines of the one with the counts by l of the other, and
it is worth repeating when either file is edited: on 2026-12-03
it found three elements in disagreement, since corrected on the
programmer's ruling. Francium and radium have both 6s and 7s in
the minimal basis (the 7s is occupied; `elements.dat` had
counted one s orbital). Actinium has no f orbital in any basis
(`isotopes.dat` had listed a `6f`); a later basis with
polarization functions may change that. The fitter follows
`isotopes.dat`, as the driver does.

**The `.wf` file** is the body of what `contract` writes as
`waveFn.dat`; `makeinput.py` copies it whole into the engine's
input and adds what precedes it. In order:

```
NUM_ALPHA_S_P_D_F
   N_s N_p N_d N_f
ALPHAS
   the N_s exponents, ascending, four to a line
NUM_CORE_RADIAL_FNS
   count in MB, in FB, in EB     (each includes the one before)
NL_RADIAL_FUNCTIONS              (absent when the count is 0)
   for each function:
      1  basis                   (components; 1, 2 or 3)
      n  l  2l  2(2l+1)  1
      the N_l coefficients, four to a line
NUM_VALE_RADIAL_FNS
   count in MB, in FB, in EB
NL_RADIAL_FUNCTIONS
   ...
```

Functions are ordered by l, then by n. `readRadialFns`
(`atomicTypes.f90`) keeps a function when its `basis` number is
no greater than the basis asked for, reads N_l coefficients for
it, and uses of the five integers only n and l. The engine takes
the first exponent as the smallest of the type
(`getAtomicTypeImplicitInfo`), so the list must ascend. The
engine reads s, p, d and f only. The third and fourth integers
are written as `contract` writes them for the present basis.

**`makeinput.py` reads this file by counting lines**
(`_print_basis_set`): the counts are on the second line, the
exponents and each set of coefficients are four to a line
without exception, the first of the three core counts and the
third of the three valence counts are the ones it uses, and the
`NL_RADIAL_FUNCTIONS` line is absent when the core count is
zero. The file must keep that layout exactly.

**The present `interFit.py` writes a different file:** a whole
input for one atom, with the atom-type lines before the basis
and a potential block after it that only restates the range of
potential exponents from `elements.dat`. That form is withdrawn.
`makeinput.py` supplies both parts for every calculation, and
the potential functions are outside this section (task AB9).

**Files from elsewhere.** Both programs read files they did not
write. They are read as data only: `tomllib` for the two TOML
files, and for `rwfn.out` a reader that accepts integers and
real numbers and nothing else (ARCHITECTURE 13). The fitter
starts one program, `git`, to learn its own version for the fit
record, in the same way as the driver: a fixed name, a list of
fixed arguments, `shell=False`, and nothing from any file it has
read. The library starts none.

### 19.14 What Was Rejected

- **Fitting P divided by a power of r, with equal weight on
  every grid point** (the present code). The error it makes
  small is not the error anything else is judged by.
- **A merged grid with interpolation.** The orbitals of a run,
  and of the runs of one element, lie on one grid already.
- **Searching the smallest exponent.** It is decided by what a
  solid can bear, not by what fits best (19.7).
- **Optimizing each exponent freely.** A geometric series has
  two parameters whatever its length; free exponents would be
  many adjustable numbers per element, which is what VISION
  Principle 17 guards against. The `explicit` series exists so
  that another rule for the list can be tried, not so that a
  list can be tuned.
- **Compression by scaling the radius** (P(r) to P(s r)). It
  moves the inner part of the orbital as well, where the orbital
  must stay as it is to remain orthogonal to the core.
- **Compression by solving the atom in a confining potential.**
  Physically the cleanest form, but Grasp2K offers no such
  potential. It would be a new method of 19.6 and a new field of
  the driver's recipe if it were ever wanted.
- **Making the compressed functions orthogonal to one another
  again.** The engine computes every overlap on an atom; the
  overlaps are reported (19.9) and left alone.

### 19.15 Open, for the Programmer

Decided 2026-12-03:

1. **The energy of 19.9** is as written there, local exchange
   included. If computing the exchange term proves troublesome
   it may be dropped.
2. **Every valence orbital is compressed by default.**
3. **An orbital from an unconverged run is refused** unless the
   definition accepts it by name. For now.

4. **The provisional values in `interFitrc.py`,** from which the
   tests begin. Each is a starting point and none is a result.

   | Field | Value |
   | --- | --- |
   | kind | `one_component` |
   | compression | `cutoff`, on every valence orbital |
   | reference length | `valence_radius` |
   | multiple, power | 2.0, 4 |
   | smallest exponent | 0.12 |
   | series | `widening` (2026-12-03, after the probe of 19.7) |
   | growth, searched | 1 to 10, 5 trials (see below) |
   | largest exponent, searched | 1e3 to 1e7, 9 trials |
   | terms, searched | 12 to 30 |
   | `rcond` | the default of `numpy` |
   | limit of the norm check on reading | 1e-5 |
   | threshold for a sign change | 0.001 of the maximum |

   | Class | Fit error | Energy error (Hartree) |
   | --- | --- | --- |
   | core | 0.001 | 0.001 |
   | valence | 0.01 | 0.001 |
   | added | 0.02 | 0.005 |

   The growth range comes from scans at fixed growth on carbon,
   silicon and iron (extended basis, added orbitals from the
   doubly charged ion). Most of the gain is reached by a growth
   of 6 to 10: silicon is smallest at 6 to 10 (18 exponents for
   s), iron at 10 to 16 (25 at 10, 23 at 16), carbon is nearly
   level from 6 upward. Above 10 the most diffuse exponents
   crowd to a ratio of 1.1 or less between neighbours and the
   coefficients grow, for one or two terms saved at most. The
   upper bound of 10 was the programmer's choice on 2026-12-03;
   a broader search is left for a return to this point.
   Potassium and caesium fail at every growth from 1 to 32,
   because their outer orbitals cannot be fitted with a smallest
   exponent of 0.12; that belongs to the tests of the smallest
   exponent, not to the spacing. The scans are in
   `jobs/claude/grasp_basis/fitter_check/growth_scan.txt` and
   `jobs/claude/grasp_basis/growth_scan/`.

   The energy limit is the requirement; 0.001 Hartree is about
   the size of the energy differences per atom a calculation is
   asked to resolve. The limits on the fit error follow from it
   by an estimate: the energy error is roughly the square of the
   fit error times a typical energy of what was wrongly mixed in
   (taken as 1 to 10 Hartree for a valence orbital and a few
   hundred for a core orbital). The core is tightest because a
   core function is fixed and its error passes into every
   valence function; the added orbitals are loosest because the
   solid recombines them. The table of task AB7 replaces these
   numbers. Whether 0.001 can be reached for the core of a heavy
   element within 30 terms is not known.

### 19.16 Tests

To be specified with PSEUDOCODE 45. At the least:

- every orbital of a finished run integrates to 1 with the
  weights of 19.4;
- a function that is exactly a sum of Gaussians of the series is
  recovered, with a fit error at the level of rounding;
- the exact norm of 19.8 agrees with the norm on the grid;
- the j average reproduces a hand calculation for one p orbital;
- for a hydrogen-like 1s function the kinetic and nuclear parts
  of the energy are Z^2/2 and -Z^2;
- a `.wf` file written for silicon is read by `makeinput.py` and
  by the engine without complaint;
- a definition written by `--write-definition` and run again
  gives the same files.
