## 18. The Exchange-Correlation Functional Module

*Drafted 2026-12-23 for the programmer's review and revised the same
day after his rulings, which are marked RULED. Nothing here is
coded. It was opened by TODO R42, the correction of the engine's
Ceperley-Alder routines, and it is written so that the correction is
the first step of a module that is meant to last, and not a repair
that the later refactoring of `potentialUpdate.F90` has to undo.*

*Serves VISION Goal 9 ("the atomic functions are made at the level
of the layer"): the atom that makes a basis and the engine that
uses it can be held to one functional only if both compile the same
coding of it.*

### 18.1 What the Module Is

**One module holds the exchange-correlation functionals, and it
holds nothing else.** It is `O_XCFunctionals`, in
`src/xcFunctionals.f90`, at the top of `src/` beside the other
modules that more than one program compiles (`kinds.f90`,
`constants.f90`, `mathSubs.f90`, `radialGrid.f90`). It uses
`O_Kinds`, `O_Constants` and the cube root of `O_MathSubs`, which
itself uses only those two, so a test program can link it
with no crystal, no files and no self-consistent cycle, which is the
same reason `O_Darwin` is a module of its own (15.2).

**It is the module that TODO R38 names,** the one that the engine
and `atomRSCF` are both to compile. It begins with a single
functional, Ceperley-Alder, because that is the one being corrected
(DESIGN 29). The others stay where they are in `potentialUpdate.F90`
until R38 moves them, one at a time, by the steps of 18.5.

### 18.2 The Contract Every Functional in the Module Keeps

A functional in this module is one routine, and the routine answers
one question: at a point where the electron density is this, what is
the exchange-correlation energy for each electron and what potential
does an electron of each spin direction feel?

- **In:** the density of all the electrons at the point, and the
  spin difference there (the density of spin-up electrons less that
  of spin-down electrons).
- **Out:** the exchange-correlation energy for each electron, the
  potential for spin up, and the potential for spin down.
- **Units:** Hartree atomic units, in and out.
- **A calculation that is not spin polarized is the same routine
  with a spin difference of zero.** There is no second coding of a
  functional for that case, so the two cannot drift apart. TODO R10
  records what happened when there were two.
- **The routine keeps nothing and reads nothing.** It has no data
  that changes, opens no file and writes no message. The same
  arguments give the same answer on every rank and in every program.
- **The routine knows the physics of the functional and no more.**
  It does not know the numbers of `xc_code.dat`, the mesh, the
  Gaussians of the potential, or which electrons are core electrons.

**The relativistic correction to exchange is in the module, coded
once, as a routine of its own.** RULED 2026-12-23, both that it is
in the module now and that it has this form. Given the density at
a point and the speed of light, the routine returns what the
correction adds to the energy for each electron and to the
potential. A caller that wants the correction calls the
functional, calls this routine, and adds. `atomRSCF` does so when
its input asks (17.6). The engine never calls it, because it has no
such correction at any layer today, and its calls of the functionals
carry nothing for it. The speed of light is the caller's to give, so
that a program which changes it for a test (DESIGN 28.12) changes it
here as well.

The routine is defined for a density with no spin difference, which
is the only case any program has. It can stand apart from the
functionals because every functional that uses the density alone has
the same exchange, a known formula of the density; what the
correction adds is therefore the same whichever of them is in use,
and does not need to be worked into each. For a functional that uses
the gradient this is not so, and no correction is offered for one.

*Considered and not adopted:* a switch for the correction in the
argument list of every functional. A separate routine gives one
coding, in the module, and no later change to the engine's calls,
without two arguments at every call that the engine would never
use.

*Amended 2026-12-29 by 18.10, ruled by the programmer that day:
the form described in the rest of this subsection, three
numbers in and a finished potential out, was coded for `pbe`
(DESIGN 39) and is to be replaced by the form of the `libxc`
library, in which a functional of the gradient returns
derivatives of the energy and the caller builds the potential.
The text below is kept as the record of what is coded today.*

**A functional that also needs the gradient of the density** (`pbe`)
keeps the same contract and takes three more numbers in. RULED
2026-12-23 as to the form; nothing of it is coded until that
functional is moved (R38). The three are the quantities the formula
of such a functional depends on at a point, and each is a single
number that does not depend on how the axes are chosen:

- the size of the gradient of the density;
- the Laplacian of the density;
- the gradient of the density multiplied, component by component
  and summed, with the gradient of its own size.

The reason for this form is that the two programs hold different
derivatives. The engine has the three first and the six second
derivatives of the density along x, y and z; `atomRSCF` has the
first and second derivatives along the radius and nothing else.
Either can form the three numbers from what it holds, and neither
can supply the other's. Turning derivatives into the three numbers
is geometry and stays with each caller, as the density itself does.
The engine's `pbe96` takes the nine derivatives today and does that
step inside itself; when it moves, that step is left behind in
`makeSCFPot`. The functional's own examination comes first (TODO
R44).

### 18.3 What Stays with the Caller

- **Choosing the functional.** The engine's `makeSCFPot` chooses by
  `xcCode` today and goes on doing so. The module gains a routine
  that chooses by name only when it holds more than one functional
  (18.5).
- **The energy of the core electrons.** The engine evaluates the
  functional a second time at the density of the core electrons
  alone, because its total energy counts that part separately
  (`potentialUpdate.F90`, the sum that forms `exchCorrEnergy`). That
  is bookkeeping of the engine's energy and not part of any
  functional. The old routines took the core density as one more
  argument; in the module the caller makes a second call.
- **Everything about where the points are:** the mesh, the weights,
  the projection of the results onto the Gaussians of the potential,
  and the treatment of a density that comes out negative.

### 18.4 How This Stands to the Refactoring of `makeSCFPot`

`makeSCFPot` is one routine of about 2,160 lines. The programmer
intends to divide it (stated 2026-12-23; TODO R43). That division
has not been designed, and this section does not begin it.

For exchange and correlation the routine does four things in turn,
for each potential site: it reads the site's mesh and the operator
that turns density coefficients into densities at the mesh points;
it forms the densities at each point; it evaluates the functional
at each point; and it adds the results, weighted, into the
right-hand sides of the fit that follows the loop over sites.

**The module takes out the third of these and leaves the other three
exactly as they are.** The reason this is safe to do first is that
the third is the only one whose proper boundary does not depend on
how the rest is later divided. However the reading, the forming of
densities and the projection are separated, the functional will
still be asked the question of 18.2 one point at a time. Nothing
done now presumes an answer to a question the refactoring has yet to
ask.

**What is deliberately not done now,** because each would be a piece
of that refactoring made without its design:

- no routine that chooses among functionals, while the module holds
  one;
- no change to the loop over sites or over points, to the arrays
  the results are packed into, or to the other functionals' calls;
- no thin routines left in `potentialUpdate.F90` under the old
  names. The three old Ceperley-Alder routines are deleted and their
  two calls are rewritten. A routine kept only to preserve an old
  argument list would be exactly the residue that has to be cleared
  away later.

### 18.5 How the Other Functionals Arrive (R38)

One functional at a time, and each by the same steps:

1. it is written in the module to the contract of 18.2, from its
   published form, with a DESIGN section of its own;
2. a test compares it, point by point, with the routine it replaces,
   and every difference is explained before anything is removed.
   DESIGN 29 does this for Ceperley-Alder, where the differences are
   the defects being corrected;
3. the call in `makeSCFPot` is rewritten and the old routine is
   deleted.

When the last has moved, the chain of tests on `xcCode` in
`makeSCFPot` becomes one call to a routine of the module that takes
the functional's name. The `libxc` library (R39) would then sit
behind that one routine, unseen by either program. `libxc` returns
its results for a gradient functional in a different form from the
one of 18.2, and what that means for the callers is a question for
R39.

*That one call exists as of 2026-12-30: `evaluateFunctional` of
the module, which takes the module's number for the functional
(`functionalIndex` gives it for a name) and the arrays of a whole
mesh (18.10; DESIGN 40, with the results of its checks in 40.14).
The engine and `atomRSCF` both reach every functional through
it.*

**One routine is expected not to move at all.** `oldEXCORR` (codes
152 and 352) is, by its own comment, meant to be the same functional
as `vonBarthHedin`. The programmer intends to retire it (stated
2026-12-23), and that is decided within R38 when its turn comes.

### 18.6 `atomRSCF` Compiles This Module from Its First Version

RULED 2026-12-23. `atomRSCF` takes each functional from this module
as soon as the functional is in it, and codes for itself only those
that have not yet moved. On the day of the ruling that means
Ceperley-Alder comes from the module, and Wigner and
Hedin-Lundqvist are coded a second time in `src/atomicBasis/` under
the arrangement 17.6 describes, each until it moves. This narrows
the ruling 17.6 recorded earlier the same day, which had all three
coded a second time; 17.6 and DESIGN 28.8 now say so.

Whatever `atomRSCF` codes for itself keeps the contract of 18.2, so
that the rest of that program is unchanged on the day a functional
moves.

### 18.7 Sections That Gain an Entry When Code Arrives

Section 1 (the file at the top of `src/`), section 2 (the module),
section 3 (the engine and the test program depend on it) and
section 4 (the source lists that name it).

### 18.8 Wigner and Hedin-Lundqvist Move Now

RULED 2026-12-25. The programmer withdrew the deferral that 17.6 and
18.6 record: the two functionals that `atomRSCF` had coded a second
time are moved into this module at once, so that no formula the
engine uses exists in two places. DESIGN 30 is the design; this
subsection says what the move is at the level of modules, and how it
stands to the division of `makeSCFPot` (18.4; TODO R43).

**What moves, and from where.** Each functional is one routine of
the module to the contract of 18.2. Its text comes from
`src/atomicBasis/atomXC.f90`, where it was written to that contract
from the published form and is tested. The engine's four routines
(`wignerXC`, `wignerXCEnergy`, `hedinLundqvistXC`,
`hedinLundqvistXCEnergy`) are deleted, and the two branches of
`makeSCFPot` that called them are rewritten in the form the
Ceperley-Alder branch already has: one call at the total density,
one at the core density. That is steps 1 to 3 of 18.5, taken for
two functionals together because they attach to the engine at the
same kind of place and are checked by the same runs.

**It fits the division of `makeSCFPot` for the reason 18.4 gives,
and does no more than 18.4 allows.** Only the evaluation at a point
leaves the routine. The loop over sites and points, the arrays, the
fit and the other functionals' calls are untouched, nothing is left
under the old names, and no routine that chooses among functionals
is added to the module or to the engine. When this is done, three of
the engine's branches (Wigner, Ceperley-Alder without spin,
Hedin-Lundqvist) differ in the name of the routine they call and in
nothing else, which is the shape the one call of 18.5 will later
replace.

**A functional defined for equal spin populations only.** Neither
Wigner's formula nor Hedin and Lundqvist's has a form for unequal
spin populations (the form of von Barth and Hedin is the one that
extends the second). Such a routine keeps the argument list of 18.2,
so that every functional is called alike, and its comment says that
it is valid for a spin difference of zero, does not look at the
spin difference it is given, and returns the same potential for
both directions. The engine reaches these two only through codes
whose row of `xc_code.dat` has no spin polarization.

**What `atomRSCF` keeps.** Its module `O_AtomXC` becomes the
routine that chooses by name, `evaluateXC`, and the reference
functional of Vosko, Wilk and Nusair. The chooser stays there, and
is not moved into this module, because 18.4 puts off a chooser in
the module until the engine's own chain of tests on `xcCode` is
replaced; moving it now would settle that by the back door.

*With that chain replaced (2026-12-30; DESIGN 40.5), the choice
among the shared functionals is made in this module for both
programs. `evaluateXC` of `O_AtomXC` decides only between this
module and the reference functional it codes itself, and adds
the relativistic correction to exchange. It offers every
functional of this module that uses the density alone, which
brought `von-barth-hedin` to `atomRSCF`; `pbe` is refused there
because `atomRSCF` forms no gradient of the density.*

**What changes for a user of the engine.** Results with Wigner
(codes 100 and 300, and 100 is the default of `makeinput.py`) move
by about one part in a thousand of the exchange-correlation energy,
because the engine's coding had rounded constants (R40; DESIGN
30.4). Results with Hedin-Lundqvist move by about one part in ten
million.

### 18.9 von Barth-Hedin Moves, `oldEXCORR` Goes, and `pbe` Is Repaired

RULED 2026-12-26 and 2026-12-27, three rulings on what is left of
R38. DESIGN 38 is the design of the first two, and they were
carried out on 2026-12-27 (PSEUDOCODE 64; results in DESIGN 38.10).
DESIGN 39 is the design of the third, carried out from 2026-12-27
to 2026-12-29 (PSEUDOCODE 65; results in DESIGN 39.10). With it
every functional of the engine is in the module, and step 7 of
19.6 waits on nothing.

**von Barth-Hedin moves next,** by the steps of 18.5, as one routine
of the module to the contract of 18.2. It is the first functional
after Ceperley-Alder that uses the spin difference it is given. The
engine's routine takes the core density as a third argument and
returns four numbers; in the module the caller makes a second call
at the core density with a spin difference of zero, as it does for
every other functional (18.3). `atomRSCF` gains nothing by it yet:
that program has equal spin populations only (17.6), and its
routine that chooses by name is not given a new name by this step.

**`oldEXCORR` is retired in the same step, and its two rows leave
`xc_code.dat`.** The routine, the two functions it calls (`g1`,
`g2`) and the branch of the engine for codes 152 and 352 are
deleted, and the table has twelve rows where it had fourteen. A
deck that names 152 or 352 is then refused with the message every
unknown code gets, by `makeinput.py`, by `imago.py` and by the
engine, each of which reads the table. *Considered and not adopted:*
keeping the two numbers as second names for 151 and 351. An old
deck would then run and give a different answer from the one it
gave before, with nothing said.

**`pbe96` is repaired now, so that the one call of the functional
waits for nothing.** 18.5 says that the chain of tests on `xcCode`
becomes one call "when the last has moved", and step 7 of 19.6
says "when R38 allows". Two courses were put to the programmer:
make the one call for the functionals of the density alone and
leave `pbe96` beside it as a branch of its own, or hold step 7
until `pbe` had moved. He ruled a third on 2026-12-27: "fix pbe96
now ... Then we can do step 7 totally unblocked." So the routine
and the derivatives of the density it is given are examined
against the papers and repaired (R44), as a design of their own,
and `pbe` moves into the module to the three numbers of 18.2;
then step 7. This sets aside, for this functional only, the
ruling of 19.14 that the gradient functional is carried through
the division unrepaired. The +U code is still carried as it is.

**What the engine holds after these steps.** Six branches, each
of which calls a routine of the module twice (at the total density
and at the core density). They differ in the routine's name, in
whether the spin difference is passed, and, for `pbe`, in the
three numbers of the gradient that are passed besides.
`scfExchCorrPot.F90` holds no functional.

### 18.10 The Form of `libxc` for a Functional of the Gradient

*Drafted 2026-12-29 on two things the programmer said that day,
and RULED by him the same day; his rulings are at the end and the
text is revised to them. Nothing here is coded. It amends 18.2
for a functional of the gradient, extends it to unequal spin
populations (TODO R59), and says how the `libxc` library (TODO
R39; VISION Goal 3, "a future integration of an external
exchange-correlation library") is to stand beside functionals
written here.*

His words. On the form: "Yes, adopt the libxc form." On what it
must not cost: "I'd also like to be able to develop our own
exchange correlation functionals. I don't want the adoption of
libxc to preclude that, but I definitely want to take advantage
of what libxc offers in terms of functionality and efficiency."
And earlier the same day, on spin: "I definitely will be adding
spin differences in the relatively near future so we do not want
to design that out." On why the form is fixed now: "so that
atomRSCF, contract, and the engine will all be in agreement."

**What is said here about `libxc` is from memory of its manual**
(https://libxc.gitlab.io/) and is to be checked against the
manual before any DESIGN rests on it: what it takes in, what it
returns, the order of its spin quantities, its units, and how it
is called from Fortran.

#### What changes, in one sentence

A functional of the gradient no longer returns a potential. It
returns the energy for each electron and the derivatives of the
energy with respect to what it was given, and the caller builds
the potential from those.

#### Why

The potential of a functional of the gradient is not a function
of the density and its gradient at a point. It contains the
divergence of a vector, and so second derivatives of the density.
There are two ways to deal with that.

*The way of 18.2 as first written* (coded in DESIGN 39): the
caller supplies second derivatives, reduced to numbers that do
not depend on the axes, and the functional returns the finished
potential. Each functional must then carry a hand-derived formula
for its potential. For unequal spin populations the functional
would need about thirteen numbers at a point.

*The way of `libxc`, and of every program that works in
Gaussians:* the functional returns first derivatives of the
energy only, and the divergence is dealt with where the potential
is USED. A program that wants the integral of the potential
against a function moves the derivative onto that function
(integration by parts), and then nothing is ever differentiated
twice. A program on a radial grid takes one derivative along the
radius.

The second way is adopted because:

- it is the form `libxc` has, so that the library can stand
  behind the module with no change to any caller;
- a functional written here needs its energy and first
  derivatives only, and those can be tested by differences of an
  ordinary function of a few numbers, by ONE test that serves
  every functional, past and future;
- second derivatives of a fitted density, the least accurate
  thing the engine forms, are no longer formed;
- the engine stores four rows of its mesh operator for such a
  functional where it stores ten.

#### The contract

For a functional of the density alone nothing changes: 18.2
stands, and all four such functionals in the module keep their
argument lists.

For a functional of the gradient, at one point:

- **In:** the density of all the electrons and the spin
  difference, as for every functional; and three numbers made
  from the gradients of those two:
  - the gradient of the density dotted with itself;
  - the gradient of the density dotted with the gradient of the
    spin difference;
  - the gradient of the spin difference dotted with itself.
- **Out:** the energy for each electron; the derivative of the
  energy in a unit volume with respect to the density of each
  spin direction, which are the two potentials of 18.2 in the
  part that does not involve the gradient; and its derivative
  with respect to each of the three numbers above.
- **Everything else of 18.2 holds:** Hartree units, no state, no
  file, a spin difference of zero for a calculation without spin
  polarization (the last two of the three numbers are then zero,
  and what is returned for them is not used).

**The three numbers are in Imago's variables, the total and the
spin difference, and not in the library's, the two spin
directions.** The library takes the gradient of the up density
dotted with itself, up with down, and down with itself. The two
sets carry the same information and each is three fixed sums of
the other, so the routine that reaches the library converts on
the way in and on the way out, exactly. Imago's pair is proposed
(item 1 below) because every functional of the module already
takes the total and the difference, because the engine holds the
total charge and the spin difference as two lists of
coefficients and so has exactly these gradients, and because a
caller without spin passes one number and two zeros.

#### What stays with the caller, added to 18.3

**Building the potential.** With f the energy in a unit volume,
rho the density, s the spin difference, and f_1, f_2, f_3 the
derivatives with respect to the three numbers in the order
above, two vectors are formed at a point:

```
A = 2 f_1 grad(rho) + f_2 grad(s)       (from the total)
B = f_2 grad(rho) + 2 f_3 grad(s)       (from the spin difference)

potential, spin up   = potUp   - divergence of (A + B)
potential, spin down = potDown - divergence of (A - B)
```

with potUp and potDown the two that the functional returned.
Without spin B is zero, A is 2 f_1 grad(rho), and both lines are
the same. How the divergence is taken is geometry and belongs to
each program:

- *The engine* never takes it. Its fit needs the integral of the
  potential against each Gaussian of the potential, and that is
  the integral of potUp times the Gaussian PLUS the integral of
  (A + B) dotted with the gradient of the Gaussian. The gradient
  of each Gaussian at each mesh point is what rows 2 to 4 of the
  stored operator give (DESIGN 39.3). Rows 5 to 10 are no longer
  made or stored.
- *`atomRSCF`,* on its radial grid, takes one derivative along
  the radius of r^2 times the radial part of the vector.
- *`basisContract`* evaluates no functional. It is held to the
  same physics through the potential that `atomRSCF` hands it,
  so the agreement the programmer asks for along the chain is
  agreement of the two programs that do.

*Shown 2026-12-29, and the answer is that it does not hold
exactly: DESIGN 41.2. The engine's sums are a least-squares fit
on weighted sample points and not integrals (TODO R60), so
wherever this section calls them integrals, read sums of a fit.
The programmer ruled to go by parts on condition of seeing the
energies both ways first (DESIGN 41.11).*

**One thing to be shown, not assumed.** Integration by parts is
exact over all space. On the engine's meshes, which are sets of
points about each site with weights, it is exact only as far as
the weights integrate the product well. The helium atom (DESIGN
39.10 check 7) is the clean test, and the DESIGN that follows
this section is to make it before anything else is built on it.

#### Many points in one call

The library is written to be given all the points of a mesh in
one call, and that is where its speed is. So the one call that
chooses the functional (19.4; DESIGN 40) takes ARRAYS over the
points of one mesh, in and out. A functional written here remains
a routine for one point, as now, which is the easiest thing to
write, to read and to test; the module loops over the points for
it. The library is handed the arrays whole. Neither program can
tell which happened.

**Building the potential gains from this as well, and the gain is
in Imago's own code.** The library builds no potential; it hands
back arrays, one value for each point. In the engine what follows
is, for every Gaussian of the potential, a sum over the points of
weight times a returned value times the Gaussian (or a component
of its gradient) at the point. With the returned values held as
arrays that is the site's stored operator, a matrix, multiplied
by a vector: one such product for each spin direction and two for
the energies, and three more for each spin direction when the
functional uses the gradient. The loop over points leaves the
engine's step, and the products go to the linear algebra library
the engine already links. How the step's time divides between the
functional and these sums has not been measured; the DESIGN that
follows is to measure it.

*Measured 2026-12-29 (DESIGN 40.13) and ruled 2026-12-30: the
sums stay loops over the points. As products they were slower at
the sizes of a real run, and they changed the last bits of the
sums, which would have cost the test that every reference run
stays the same byte for byte. The one call still takes whole
meshes. The functional and its sums together are about a tenth of
the stage's time (TODO R62).*

#### Functionals of Imago's own, and the library

**Both stand behind the one call, and the call is the only thing
a program sees.** A program names a functional; the module either
has a routine of that name or asks the library.

- **Which functional a calculation uses is chosen when it runs,**
  by the row of the table that its input names, and one
  executable serves functionals written here and functionals of
  the library alike.
- **Whether an executable contains the library is settled when it
  is built.** Where the library is found at build time it is
  linked statically, so that it is inside the executable and
  cannot be missing when the program starts. (A program linked to
  a shared library that is absent does not start at all, even for
  a calculation that would never have used it.) Where the library
  is not found, Imago still builds: the module that reaches the
  library is replaced by a stand-in that stops with a plain
  message when a functional of the library is asked for.
- **A functional written here is complete in itself.** It needs
  nothing from the library and runs in either build.
- **Not adopted:** loading the library on demand while the
  program runs. It gives up the library's Fortran interface for
  hand-written bridging in C.
- **To be checked before the library is linked:** that its
  licence (Mozilla Public License 2.0, from memory) allows static
  linking into a program under Imago's ECL-2.0.
- **What a new functional of Imago's own must supply** is the
  contract above and nothing more: a routine for one point, in
  `src/xcFunctionals.f90`, with its formulas and its source in
  the comment, and one line in the routine that chooses. The
  general test of derivatives then applies to it unchanged. That
  is deliberately a small thing to do.
- **The library is reached through one module of its own,**
  beside `O_XCFunctionals`, which is the only file that names a
  routine of the library. It converts variables (above), and
  nothing else in Imago knows the library's conventions.
- **A functional that exists in both is an asset.** `pbe` written
  here and `pbe` of the library should agree to rounding, and a
  test that compares them point by point is worth more than any
  test either has alone. So the table of functionals must be able
  to name which is meant.
- **Which one a calculation used is written in its output,**
  with the library's version when the library was used, because
  results must be traceable to a coding.

How a row of `xc_code.dat` names a functional of the library
(the library has exchange and correlation as separate
functionals, each with a number) belongs to R39 and is not
settled here.

#### What this does not cover

- Functionals that need more than the gradient: the kinetic
  energy density or the Laplacian (the library's next family),
  and those that mix in exact exchange. The form above extends to
  the first by more numbers in and more derivatives out. The
  second needs an exchange integral that Imago does not have.
- The relativistic correction to exchange (18.2), which stays as
  it is and is not offered for a functional of the gradient.

#### What it means for work already done

- **DESIGN 39** (`pbe`): the energy formulas, the routine of
  Perdew and Wang, the stored rows as plain sums and the first
  derivatives of the density all stand. The formulas of the
  potential, the three numbers of 18.2 as first written, and the
  second derivatives are replaced. The three reference runs with
  `pbe` get new baselines and the checks of 39.10 that touch the
  potential are made again.
- **DESIGN 40** (the one call): stands, with arrays in place of
  single points and with the engine's accumulation gaining the
  term in the gradient of each Gaussian. Its PSEUDOCODE is
  written after the DESIGN that follows this section, against
  the new contract.
- **TODO R59** (`pbe` with spin) becomes one functional to the
  contract above, where it was a contract still to be invented.

#### The order of work proposed

1. This section, ruled on.
2. A DESIGN for the new form: `pbe` returning derivatives, for
   equal spin populations first (item 5 of the rulings); the
   engine's fit by parts; `atomRSCF`'s radial derivative left
   until it offers such a functional. It begins with the test of
   integration by parts on the engine's meshes, and it measures
   how the step's time divides.
3. PSEUDOCODE and code for that.
4. DESIGN 40 revised to whole meshes (its loop over points
   becomes the products of a matrix and a vector described
   above), then its PSEUDOCODE and code. *Done 2026-12-30
   (DESIGN 40.14), with the running sums kept as loops (the
   note under "Many points in one call" above).*
5. Spin for `pbe` (R59).
6. The library (R39), as a design of its own. It begins with
   installing the library, which neither compiler environment
   holds today, and with checking against its manual what this
   section says of it from memory.

Steps 2 and 4 rewrite the same loop and could be one design.
They are kept apart so that each has a check of its own: new
baselines for the three runs with `pbe` in step 3, and every
reference run the same byte for byte in step 4.

#### The programmer's rulings

RULED 2026-12-29, on the six items below as they were put to
him. Where his ruling changed an item the text above is revised
and the item says so.

1. "This is fine."
2. "Agreed. No helper in the module." The engine and `atomRSCF`
   each build the potential. `basisContract` builds none: it
   evaluates no functional (checked in `src/atomicBasis/`
   2026-12-29) and takes the atom's potential from `atomRSCF`.
3. "Sounds good", once restated: the one call always takes the
   arrays of a whole mesh; inside the module a functional written
   here is called for one point at a time in a loop, and the
   library is handed the arrays whole.
4. Changed. He preferred a choice at run time and asked what
   precluded it. Nothing does for the choice of functional; the
   presence of the library is a matter of the build. Ruled:
   "build statically when possible/available, but permit building
   without it."
5. "Yes, after."
6. The order of work above, agreed after items 1 to 5 were
   settled.

The items as put:

1. **The three numbers in Imago's variables** (total and spin
   difference), converted where the library is reached. The
   alternative is the library's own (the two spin directions)
   everywhere, which would also argue for changing the density
   arguments of every functional of the module from total and
   difference to up and down.
2. **The caller builds the potential,** by parts in the engine
   and by a radial derivative in `atomRSCF`, and the module holds
   no routine for it. The alternative is a helper in the module
   that forms the two vectors A and B, leaving only the
   divergence to the caller.
3. **Arrays over the points of a mesh at the one call,** single
   points for a functional written here.
4. **The library is an option of the build,** and Imago without
   it is whole.
5. **Spin for `pbe` in the same step as the change of form, or
   after it.** Proposed: after. The change of form is checked
   against results that exist (helium, the three reference runs,
   the present routine's energy); spin has nothing to be checked
   against until a spin polarized reference exists. The contract
   is fixed for spin now either way.
6. **The order of work above,** in particular that DESIGN 40 is
   coded after the change of form and not before. Coding it first
   would mean writing its loop once for three numbers and a
   finished potential and again for the new form.
