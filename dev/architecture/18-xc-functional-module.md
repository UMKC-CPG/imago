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
`constants.f90`, `radialGrid.f90`). It uses `O_Kinds` and
`O_Constants` and no other module, so a test program can link it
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
