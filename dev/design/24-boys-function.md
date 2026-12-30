## 24. The Boys Function: A Table Written by the Generator

AGREED by the programmer 2026-12-08, with PSEUDOCODE 50, and the
generator coded from them the same day. After the profile of
24.6 he set aside the three-engine timings and chose the default
table; the engine's file was regenerated with it the same day.
The results of the checks are in 24.12. The history of the
review follows.

Written 2026-12-06 for the programmer to read
before any code existed. The programmer first ruled
(2026-12-06): the method is the table of 24.4, written into the
Fortran by the generator; the whole of `gaussIntegrals.f90` is
regenerated, not patched; the vectorized file is recorded and left
alone; the eighth order of BUG-014 is to be repaired, but he
wishes to see how before it is done. Computational efficiency is
to be treated as extremely important. PSEUDOCODE 50 specifies the
code and is likewise unreviewed.

First reading by the programmer, 2026-12-08, with these rulings:
the eighth order is to be returned (24.11 point 1); the numbers
of the method are to be options of the generator's command line,
so that alternatives are tried by changing the command and
nothing else (24.4, 24.11 point 2); the size of the generated
file is accepted; the cost of the table in the processor's cache
is to be measured in real use against the present routine (24.6);
the table is to be made by `osrecurintg.py` and its modules, not
by a further script (24.5, which already meant that and now says
so). He asked whether the cancellation of 24.3 is general; the
answer is recorded there. Later the same day he ruled that the
generator is also to offer the method without a table (the
series method of 24.10) through an option, so that the present
routine, the series and the table can all be timed inside the
engine (24.4, end). Still unreviewed as a whole; no code.

Governs: the routine `boys` of `src/imago/gaussIntegrals.f90`,
and the program that writes that file, `src/scripts/osrecurintg.py`
with `osrecurintgana.py`. Repairs BUG-034 and closes BUG-014 of
`dev/campaigns/debug.md`. Found by the third Stage 1 round of the
basis programme (AB3; task AB21 of `dev/todo/atomic-basis.md`).

No change to VISION or ARCHITECTURE: the routine keeps its name,
its place and its callers. What changes is how it obtains its
values, and that it returns eight of them where it returned seven.

### 24.1 What the Routine Is For

The Boys function of order N is

    F_N(T) = integral from 0 to 1 of t^(2N) exp(-T t^2) dt

It appears whenever the product of two Gaussian functions meets a
potential that falls off as 1/r. In the engine that is the nuclear
potential integral (`nuclear3CIntg`) and its derivative with
respect to the position of an atom (`dnuclear3CIntgCB`). Each
calls `boys` once for every pair of primitive Gaussians, every
nucleus and every lattice cell, with

    T = (a1 + a2 + a3) |G - C|^2

where a1 and a2 are the exponents of the two basis Gaussians, a3
the exponent of the nucleus, G the centre of the product of the
three and C the position of the nucleus. A diffuse pair near a
nucleus gives a small T.

How many orders are wanted follows from the angular momentum. Two
s functions need order 0 alone. Each unit of angular momentum on
either function needs one more, so two f functions need orders 0
to 6, seven in all. The derivative raises the angular momentum of
one function by one and needs order 7 as well. With `lmax` the
highest angular momentum of the basis (3 today):

    orders returned = 2 lmax + 2        (8 today: N = 0 ... 7)

`nuclear3CIntg` reads the first 2 lmax + 1 of them and
`dnuclear3CIntgCB` reads all.

### 24.2 The Defects

The routine as it stands has two branches.

For T of 0.1 or less it sums seven terms of a series, for each
order separately. The constants of the series (values of the
gamma function) are written in the source without the mark of
double precision, so the compiler keeps seven digits of each.

Above 0.1 it evaluates, for each order separately, a closed
expression in erf(sqrt(T)) and exp(-T). For the higher orders
that expression is the difference of two nearly equal numbers
when T is small.

Measured against values good to sixty digits
(`jobs/claude/boys_fix/boys_accuracy.txt`) and against a
quadruple-precision reference in compiled Fortran
(`jobs/claude/boys_fix/bench/results.txt`), the largest relative
error of each order is:

    range of T      N=0     N=1     N=2     N=3     N=4     N=5     N=6
    0   to 0.1    4e-09   7e-08   2e-08   2e-10   1e-08   3e-08   4e-08
    0.1 to 1      3e-16   7e-15   2e-13   6e-12   3e-10   2e-08   1e-06
    1   to 5      4e-16   7e-16   2e-15   8e-15   5e-14   3e-13   2e-12
    above 5       all orders 1e-15 or better

Three defects, then:

1. **The constants of the series hold seven digits.** Every order
   is wrong in the eighth or ninth digit whenever T is 0.1 or
   less. This is BUG-034 as first found.
2. **The closed expressions lose digits between 0.1 and about 4.**
   This does not depend on the basis. It touches the integrals of
   d and f functions in every calculation: one part in a million
   at order 6, one in a hundred million at order 5.
3. **Seven orders are returned where the derivative routine reads
   eight.** This is BUG-014: the committed file reads a value that
   was never set, and the generator's present output reads past
   the end of an array.

Writing the constants in double precision would cure the first
alone, and not wholly: seven terms of the series leave an error
of 6e-12 at T = 0.1 for order 0.

The second branch is also slow. It raises T to seven
half-integer powers at every call: about 310 nanoseconds a call
against 36 for the first branch (24.6).

### 24.3 How the Defect Surfaced

An error of four parts in a thousand million is harmless when the
terms of a matrix element are all of one sign. The orbitals of
Stage 1 round 3 (fitted without compression) are sums of Gaussian
terms that nearly cancel. For the 2s orbital of hydrogen fitted
down to a smallest exponent of 0.10, the terms of the nuclear
matrix element are 7e14 times larger than their sum. For that
element in the hydrogen molecule
(`jobs/claude/absurd_energy/nuclear_check.py`):

    exact, sixty digits                        -0.00761565
    double precision, Boys function exact      -0.00751476
    double precision, Boys function as coded   -0.40939522
    stored by the engine in the run            -0.40899

An error of 0.4 Hartree in the Hamiltonian, with a smallest
eigenvalue of the overlap matrix of 0.007, gave an occupied level
at -43 Hartree and a total energy of -88.23 Hartree. The overlap
matrix itself was hardly disturbed, which is why the conditioning
report of DESIGN 21 said nothing.

Two things follow that this section does not repair. A fitted
orbital whose terms cancel to one part in 1e14 cannot be served
by double precision however the Boys function is computed (the
second line of the table above is already wrong in the second
digit), and the basis file holds eight digits of each
coefficient. A limit on that cancellation belongs to the fitter
(DESIGN 19; task AB22).

The cancellation is not peculiar to hydrogen or to the exponent
0.10. Take as its measure the sum of the sizes of the terms of
an orbital's norm divided by the norm itself; the logarithm of
that factor is the number of digits lost. The largest factor
among the orbitals of each Stage 1 basis file
(`jobs/claude/absurd_energy/cancellation_table.txt`; "tight" is
the compressed family of round 2, "uncompressed" that of round
3):

    family        smallest     H      C      N      O      Si
                  exponent
    tight           0.20      1e05   2e05   4e05   3e04   2e10
    tight           0.16      3e04   8e04   2e05   6e04   9e07
    tight           0.12      7e04   6e04   1e05   3e04   4e06
    tight           0.10      5e05   6e05   1e05   2e04   2e06
    tight           0.08      2e05   2e05   4e04   7e05   5e05
    uncompressed    0.20      6e17   1e15   9e13   7e13   1e06
    uncompressed    0.16      3e07   5e13   3e13   2e13   4e03
    uncompressed    0.12      5e10   1e13   2e14   5e12   6e12
    uncompressed    0.10      4e15   5e12   2e12   1e12   6e11
    uncompressed    0.08      1e16   1e12   5e11   3e11   2e11

Three things are plain from it. Every element of the uncompressed
family loses eleven digits or more of sixteen in nearly every
file. The compressed family loses four to six, and silicon at
0.20 loses ten. And the factor does not follow the smallest
exponent or the element in any orderly way (hydrogen
uncompressed: 3e07 at 0.16 between 6e17 and 5e10), because
nothing in the fitter looks at it: the fit is judged on how well
the sum reproduces the orbital, and two very different sets of
coefficients can do that equally well. The factor for the shipped
basis has not been measured.

So this is a general property of the fitted bases, at present
uncontrolled, and it sets how many digits every integral of the
engine must deliver. It is to be treated in its own right under
AB22, in DESIGN 19, not as a note to this repair: what the fitter
measures and reports, what limit it holds, and by what means it
holds it (fewer or more widely spaced exponents, a penalty on the
size of the coefficients, or a refusal).

### 24.4 The Method

Four exact relations are used. The first three hold for every T
greater than zero, the fourth everywhere.

    (1) series      F_N(T) = exp(-T) * sum over k = 0, 1, 2, ... of
                             (2T)^k / [(2N+1)(2N+3)...(2N+2k+1)]
    (2) downward    F_(N-1)(T) = (2T F_N(T) + exp(-T)) / (2N - 1)
    (3) upward      F_(N+1)(T) = ((2N+1) F_N(T) - exp(-T)) / (2T)
    (4) derivative  dF_N/dT = -F_(N+1)(T)

Every term of (1) and of (2) is positive, so neither can lose
digits by subtraction. (3) subtracts; it loses digits when T is
small and is safe once T is large. The present routine's series
is (1) cut off at seven terms, and its closed expressions are (3)
applied N times to F_0 and written out.

The routine holds a table of the function at evenly spaced values
of T,

    T_i = i h,    i = 0, 1, ..., tableEnd / h

for the orders 0 to (2 lmax + 1) + numPowers. For an argument
below the end of the table it takes the nearest tabulated point
T_i, forms the small difference d = T - T_i, never larger than
h/2 in size, and expands each wanted order about that point. By
(4) the coefficients of the expansion are the higher orders at
the same point:

    F_N(T_i + d) = F_N(T_i) - d F_(N+1)(T_i) + (d^2 / 2!) F_(N+2)(T_i)
                   - ... + ((-d)^p / p!) F_(N+p)(T_i),  p = numPowers

No exponential, error function, square root or division is
evaluated, and the work does not depend on T.

At and beyond the end of the table it takes order 0 from the
error function,

    F_0(T) = (1/2) sqrt(pi / T) erf(sqrt(T))

and the higher orders by (3). This is safe there: with T of 4 or
more, (3) alone already gives order 7 to 5e-16 (the first table
of `bench/results.txt`).

The numbers of the method:

    h         = 0.05     spacing of the table
    tableEnd  = 36       721 tabulated points
    numPowers = 6        highest power of d kept

The first term left out of the expansion is d^7 / 7! times
F_(N+7) at some point between. With d no larger than 0.025 that
is 1.2e-15 times a number smaller than F_N itself (at T = 0 the
ratio F_(N+7) / F_N is (2N+1)/(2N+15), which is 1/15 for order 0
and about a half for order 7), so the truncation is below one
part in 1e15 of the answer for every order.

With lmax = 3 the table holds 14 orders at 721 points: 10,094
numbers, 81 kilobytes. The values of one point lie together in
memory, so one call reads 14 neighbouring numbers.

The three numbers are not fixed in the generator. Each is an
option of its command line with the value above as its default
(PSEUDOCODE 50.2), the generated routine takes its dimensions
and its expansion from them, and the generator writes into the
routine's heading comment the numbers used and the size of the
first term left out. An alternative is tried by regenerating
with a different command and rebuilding. What each number buys:

- **A shorter table** (smaller end). Relation (3) is accurate
  from T of about 4, so the end may be brought well down, but a
  call beyond the end costs more, and how much depends on T: the
  error function is itself slow for moderate arguments. Measured
  on the generated routines (below), a call beyond the table
  costs 86 nanoseconds for T from 12 to 36 and 47 above 36,
  against 33 inside the table. (An earlier text of this section
  gave "31 in place of 16" for every T beyond the end; that was
  the figure above 36 only.)
- **A coarser spacing with more powers.** Fewer points, each a
  little longer, and one more multiplication and addition at
  each call for each added power.
- **A finer spacing with fewer powers.** The reverse.

Some sets that keep the truncation at or under 1e-15, for
lmax = 3:

    spacing   end   powers   points   numbers   kilobytes
     0.05      36     6        721     10,094       81
     0.05      12     6        241      3,374       27
     0.10      36     8        361      5,776       46
     0.10      12     8        121      1,936       15
     0.02      36     5      1,801     23,413      187

The generated routines, 2026-12-08. Each of four settings was
generated whole, compiled with -O3 and called through the module
as the engine calls it (`jobs/claude/boys_fix/generated_check/`).
Time of one call in nanoseconds; the largest relative error of
any order over all ranges is in the last line. These times are
about twice those of 24.6, which came from a different program
on a different node with the routine in the same file as its
caller; compare the columns with one another, not with 24.6.

    range of T     table      table      table      series
                   0.05/36/6  0.05/12/6  0.10/12/8
    0   to 0.1        41         41         38         59
    0.1 to 1          32         33         38         76
    1   to 5          33         33         38        102
    5   to 12         33         33         38        132
    12  to 20         34         85         87         86
    20  to 36         34         87         85         86
    36  to 100        47         47         47         48
    worst error    1.3e-15    1.4e-15    1.4e-15    1.6e-15

All are stand-alone figures with the table in the cache. How
often the engine's arguments fall in each range is not known
(check 6).

**A second method, selectable.** The generator also carries the
method that needs no table, chosen by an option of the same
command (`--boys_method series`; the default is `table`). Below
a change-over at T = 12 it sums the series (1) for the highest
order wanted until a further term no longer changes the sum, and
obtains the lower orders by the downward relation (2); every
term is positive. From 12 upward it uses the error function and
the upward relation (3), exactly as the table method does beyond
its table. It reads no stored data but twenty-odd constants, and
calls the exponential at every call. In the stand-alone
benchmark it took 38 to 112 nanoseconds a call, as accurate as
the table (24.6, 24.10).

It is carried for one purpose: so that the measurement of 24.6
compares three routines inside the engine. The table and the
series come from the same generator by one changed option. The
present routine comes from the committed file as it stands,
built in the same test tree with the same compiler options; the
generator does not reproduce it, since it would have to
reproduce its defects. Whichever method is chosen becomes the
default, and the other stays available, tested, behind the
option.

### 24.5 How the Table Is Made

The table is computed by `osrecurintg.py` itself, in the same run
that writes the integral routines, and written into the Fortran
as constant data. The code that computes it is one new function
of `osrecurintgana.py`, the module that already holds
`print_boys`. There is no separate script and no intermediate
file. The engine has no step at start-up and no routine to call
before the first integral.

For each tabulated T the generator sums the series (1) for the
highest tabulated order until a further term no longer changes
the sum, and obtains the lower orders by (2). It does this in
decimal arithmetic of fifty digits with Python's standard
`decimal` module, which has its own exponential; no package
outside the standard library is needed. Each value is then
written with seventeen significant digits, which is enough to
fix every digit of a double-precision number.

The table is local data of the routine `boys`, set by `data`
statements, one statement for each tabulated point. It is
written once by the compiler and never changed by the program,
so every thread and every process reads the same values.

The extent of the table follows from the generator's own setting
of the highest angular momentum (`-l`, default 3). Adding g
functions (lmax = 4) lengthens each point from 14 orders to 16
with no other change.

### 24.6 Measured Cost and Accuracy

A stand-alone program (`jobs/claude/boys_fix/bench/`), compiled
with the engine's release options, compared the present routine
with the table method and with a second candidate (24.10) on two
million random arguments in each range. Time of one call in
nanoseconds, and the largest relative error over all orders:

    range of T     present            table
    0   to 0.1      36   7e-08        20   8e-16
    0.1 to 1       308   1e-06        16   8e-16
    1   to 5       321   2e-12        16   8e-16
    5   to 12      319   1e-15        16   9e-16
    12  to 36      319   5e-16        16   2e-15
    36  to 100     295   4e-16        31   1e-15

The table method returns eight orders in these figures and the
present routine seven.

Two cautions. The program calls the routine in a tight loop, so
the table stays in the processor's cache; inside the engine it
shares that cache with the arrays of the integral recursion, and
a call may at times cost more. And what share of a calculation
is spent in `boys` has not been measured. Check 6 of PSEUDOCODE
50.9 measures the integral stage of a real run before and after.

**The cache.** The processors of this cluster (Xeon Gold 6252)
give each core a first cache of 32 kilobytes for data, a second
of 1,024 kilobytes, and a share of a third of 36 megabytes. The
default table (81 kilobytes) does not fit the first and takes a
twelfth of the second. One call reads 112 bytes of it, which lie
on two or three of the 64-byte lines in which a cache holds
memory. What a call costs therefore depends on whether those
lines were read recently, that is, on how the values of T
wander from call to call and on how much other memory the
integral routine reads between calls.

What the benchmark shows and does not show. Its arguments were
random within each range, and in the range 12 to 36 they fell on
480 points, 54 kilobytes, more than the first cache holds; the
time stayed at 16 nanoseconds. So reads from the second cache are
already in those figures and cost little. It does not show the
cost when the lines have been pushed out to the third cache or to
main memory, which by the usual figures for such processors is
some tens of nanoseconds for a line (not measured here). Even
two such reads at every call would leave the table well below the
present routine's 310 nanoseconds above T = 0.1, but could bring
it above the present 36 nanoseconds below T = 0.1. Which of
these happens in the engine is not known and is to be measured,
not argued:

1. the share of the integral stage spent in `boys` in the present
   engine, on real systems, before anything is changed; if it is
   small the choice among tables hardly matters to speed;
2. the time of the nuclear-potential stage with the present
   routine and with the table, on the same systems;
3. the same for the alternatives of 24.4 that make the table
   smaller, should the default disappoint.

These are check 6 of PSEUDOCODE 50.9.

**The first of them, measured 2026-12-08**
(`jobs/claude/boys_fix/profile/`). The installed serial engine,
unchanged, with the shipped basis on alpha-quartz (9 atoms) and
on FeSi (8 atoms, d functions on iron): once as it normally
runs, for the engine's own stage timings, and once under
valgrind's call profiler, held to one self-consistency
iteration, which counts the instructions executed in each
routine and in all it calls.

                                          quartz       FeSi
    whole run, seconds                      7.4        10.7
    nuclear potential stage, seconds        0.16        0.21
    electronic potential stage, seconds     2.6         4.5
    calls of boys                        322,917     317,460
    instructions in one call of boys      1,509       1,468
    boys, share of the instructions of
      the nuclear potential stage           43 %        32 %
      nuclear3CIntg and all it calls        68 %        46 %
      the whole one-iteration run          1.6 %       0.8 %

So the routine is a large part of the small stage that calls it,
and that stage is about 2 % of a run. An instruction count is
not a time: the present routine's instructions are dominated by
powers and divisions, which are slow, so its share of the
stage's time is probably above its share of the instructions.
The count of calls gives a bound from the other side. At the
stand-alone 36 to 310 nanoseconds a call, 320,000 calls are
0.01 to 0.10 second, and the 1,500 instructions of an average
call say that most calls take the slow branch. The most the
table can save on either system is therefore about 0.1 second
in a run of 7 to 11 seconds, about 1 %; and the most a cache
penalty could cost is smaller still. The electronic potential
stage, which does not use this routine, is sixteen to twenty
times the nuclear one.

What this does not cover: forces (`dnuclear3CIntgCB`, exercised
by no run), larger cells, and runs of more than one process.
(2026-12-29: the routine's values, though not its cost, have since
been checked; see 24.7.)

### 24.7 What Changes in the Results

Every nuclear potential integral changes: in the eighth or ninth
digit where T is 0.1 or less, and by up to a part in a million
for the highest orders where T lies between 0.1 and 1. How far
that moves a total energy depends on how strongly the terms of
the basis functions cancel, which for the shipped basis has not
been measured. Check 5 of PSEUDOCODE 50.9 measures it on the
Stage 1 systems. A change of more than a few microhartree with
the shipped basis would itself be a finding and is to be reported
before the repair is accepted.

The forces are not exercised by any recorded run (BUG-014), so
the repair of the eighth order has no result to be compared with.

Verified 2026-12-29 by another route. A stand-alone program
compares `dnuclear3CIntgCB`, the one routine that reads the eighth
order, with finite differences of `nuclear3CIntg` at displaced
centres, for every pair of angular momenta up to f-f and with
arguments of the Boys function from zero to a few hundred. The two
agree to about 1e-10 of the largest derivative, which is the
accuracy of the difference itself. The program and its output are
in `jobs/claude/force_derivative_integrals/`, and
`dev/notes/forces-integral-terms-2026-12-29.md`, section 2, gives
the figures.

### 24.8 Regenerating the Whole File

The committed `gaussIntegrals.f90` is not what the generator
writes today (BUG-013 of the ledger). Regenerating it whole, as
ruled, changes four things besides `boys`:

1. **The licence header.** The three lines at the head of the
   committed file were added by hand. The generator is to write
   them itself, or every regeneration loses them.
2. **The plane-wave overlap routine.** About 1,900 lines differ
   in the spelling of one name (`preFactorko` in the committed
   file, `preFactorKO` from the generator; Fortran does not
   distinguish them), in the case of the routine's name on its
   `subroutine` line, and in where long lines are broken. The
   ledger's comparison of 2026-08-12 found no difference in any
   statement, and check 3 of PSEUDOCODE 50.9 repeats it.
3. **The loop in `dnuclear3CIntgCB`.** The generator writes
   `do m = 1, 8`. With eight orders returned that is correct.
4. **The declarations of `F`.** Eight elements where there were
   seven, in both routines that call `boys`.

The invocation is the explicit list of BUG-013, never `-a`:

    osrecurintg.py -p -o -k -e -n -m -mv -d -dk -dncb -decb -ko -do

The `-a` path of the generator stays broken (BUG-013) and is not
part of this repair.

### 24.9 Seam Inventory

**In the generator.**

- `print_boys(f)` in `osrecurintgana.py` holds the routine as
  one block of text with nothing computed. It is called from
  `main` of `osrecurintg.py` at four places: before the nuclear
  integral in production output and in test output, and before
  the derivative of the nuclear integral, in production output
  only when the nuclear integral itself was not asked for, in
  test output always. It must now be told the highest angular
  momentum, which `main` holds as `settings.max_lam`.
- The number seven is written as a literal in the declaration of
  `F` in four printers of `osrecurintgana.py`:
  `print_production_nuclear`, `print_production_dnuclearcb`,
  `print_test_nuclear_ana` and `print_test_dnuclearcb_ana`. The
  loops beside them are already computed from `max_lam`
  (`2*max_lam + 1` and `2*max_lam + 2`). So the generator's `-l`
  option has never reached the Boys function: with any value but
  3 the routine and its callers disagree.
- `print_head` in `osrecurintg.py` writes the first line of the
  file (`module O_GaussianIntegrals`, or `program
  GaussianIntegrals` for the test program). The licence header
  goes in front of that line, for every kind of output.
- The test program (`gaussIntgTest.f90`, written without `-p`)
  contains its own copy of `boys` from the same `print_boys`,
  inside a `program` unit. A table held as local data of the
  routine is valid there as it is in the module.
- `print_boys_vec` and the vectorized printers are not touched
  (BUG-035).
- `main` calls `ana.print_dboys` and `ana.print_dboys_vec` for
  two kinds of derivative integral; neither function exists. That
  is part of BUG-013 and is not touched.

**In the engine.**

- `boys(T, F)` is a routine of the module `O_GaussianIntegrals`.
  It takes T by value from its caller and fills `F`. It uses
  `pi` from `O_Constants` and nothing else. It is called from
  `nuclear3CIntg` and `dnuclear3CIntgCB`, in the same file, and
  from nowhere else in `src/` (`electron3CIntg` does not use it).
- `F` is a local array of each caller, declared by the generator.
  `nuclear3CIntg` reads `F(1)` to `F(7)`; `dnuclear3CIntgCB`
  reads `F(1)` to `F(8)`.
- `nuclear3CIntg` is called from `integrals.F90` (the nuclear
  potential and the combined routine that follows it) and
  `dnuclear3CIntgCB` from `forces.F90`. Neither call changes.
- `gaussIntegrals.f90` is compiled once into a library in each of
  `src/imago/real` and `src/imago/complex`; no build file
  changes.
- T is never negative: it is a positive number times a sum of
  squares. T equal to zero is common (a pair of functions and a
  nucleus on one site) and is the first point of the table.

### 24.10 Rejected

- **Writing the constants in double precision and nothing else.**
  Cures defect 1 of 24.2 only in part, leaves defects 2 and 3,
  and leaves the routine at 310 nanoseconds a call above T = 0.1.
- **The series for the top order with the downward relation, and
  the upward relation for large T** (candidate A of the
  benchmark). As accurate as the table, self-contained and easy
  to check by hand, but 38 to 112 nanoseconds a call against 16
  to 20, because it calls the exponential every time and its
  series lengthens as T grows. Rejected by the programmer on
  speed as the default, on the stand-alone figures; kept
  selectable so that the engine can be timed with it (24.4).
- **A table filled when the engine starts.** The same routine at
  run time, but something must then fill the table before the
  first integral on every process, and that call is a seam with
  the engine's start-up that the generated file has never had.
- **Patching `boys` into the committed file by hand** in place
  of regenerating. A smaller change to read, but it leaves the
  committed file different from what its generator writes, which
  is how the present disagreements arose.
- **Repairing the vectorized routine in the same change.**
  Nothing builds it, so nothing could show the repair to be
  right.

### 24.11 Points Put to the Programmer

Answered 2026-12-08: (1) yes, return the eighth order; (2) make
the numbers options of the generator's command so alternatives
are easily tried (now in 24.4 and PSEUDOCODE 50.2); (3) accepted;
(4) he asked what the auxiliary program is, answered below;
(5) understood.

On point 4. `src/imago/auxiliary/` already holds small Fortran
programs that exist only to be run by the test suite:
`massVelKernelTest.f90`, `darwinTest.f90` and
`overlapRcondTest.f90`. Each is built and installed with the
engine by that directory's `CMakeLists.txt`. `massVelKernelTest`
is the nearest model: it links the compiled Gaussian integral
library, calls one routine of it (`massVel2CIntg`) for a fixed
set of inputs, and prints every number it receives. It judges
nothing. A Python test, `src/tests/test_massvel_kernel.py`, runs
the installed program, computes each value again by a different
method, and compares. The proposal is a second program of that
kind, `boysKernelTest.f90`, about a hundred lines, which calls
`boys` (a public routine of the module) at chosen arguments and
prints the orders; and `src/tests/test_boys.py`, which compares
them with fifty-digit values. It is written by hand, not by the
generator, and adds three lines to that `CMakeLists.txt`.

1. **The eighth order (BUG-014).** With the table it costs one
   more expansion at each call and two more tabulated orders
   would follow for g functions. The repair as specified returns
   eight orders and lets the generator's loop stand. The entries
   it corrects are, by the ledger's account, not yet read by any
   element that reaches a result.
2. **The numbers of 24.4** (spacing 0.05, end 36, six powers).
   They were chosen to bring the truncation under 1e-15 with the
   least work at each call. A finer spacing with fewer powers is
   faster at each call and makes a larger table (spacing 0.02
   with five powers: 1,801 points); it has not been timed.
3. **The size of the generated table**: about 4,300 more lines in
   a file of 135,000.
4. **A standing test needs a small auxiliary program**
   (PSEUDOCODE 50.9 check 2), built with the engine as
   `massVelKernelTest` is.
5. **What the repair does to existing results is not known**
   until check 5 is run (24.7).

### 24.12 Results of the Checks (2026-12-08)

The checks are those of PSEUDOCODE 50.9. The engine was built
from the regenerated file in a tree of its own
(`jobs/claude/boys_fix/build_mpi`, overlay bin `bin_mpi`); the
installed engine was not replaced. Each run was made with both
engines from one job list (`jobs/claude/boys_fix/checks/`), so
the two differ in the Boys function and in nothing else.

1. **The table.** `src/tests/test_boys.py`: passes.
2. **The compiled routine.** `boysKernelTest` with the same
   test file: all eight orders at 624 arguments from 0 to 700
   agree with the sixty-digit series to better than 1e-14. The
   mass-velocity kernel test, which uses the same regenerated
   library, still passes.
3. **The regenerated file against the committed one.** The only
   statements that differ are those of `boys`, the two
   declarations of `F` and the bound of the loop over m in
   `dnuclear3CIntgCB`.
4. **The cases that failed.**

       uncompressed basis           installed       repaired
       H2,  0.10   total energy     -88.23425       -1.07431
       CH4, 0.10   total energy   -3775.695         -7.99513
       H2,  0.12   total energy      -1.07286       -1.07286
       CH4, 0.12   total energy      -7.99087       -7.99120
       H2, 0.10, nuclear element
         of the 2s orbital           -0.40899       -0.00731

   The exact element is -0.00762 and a double-precision sum
   with an exact Boys function gave -0.00751 (24.3). The
   engine's -0.00731 differs from those by 2 to 3 parts in
   10,000 of a Hartree, which is the rounding to be expected of
   terms that cancel to one part in 7e14 (7e14 times 1e-16 times
   the element). So the Boys function no longer contributes to
   the error, and what remains is the cancellation of the basis
   itself: the matter of AB22. The energies at 0.10 are now
   sensible but are not to be trusted to better than that
   rounding; methane at 0.12 moved by 0.3 millihartree for the
   same reason.
5. **What moves.** Ten systems with the shipped basis, the same
   ten with the round 2 basis at 0.12, and FeSi with the shipped
   basis (d functions on iron). In every one the total energy
   and the number of iterations are the same with both engines
   to every digit the engine prints (seven or eight figures:
   about 1e-6 Hartree for the molecules, 1e-5 for quartz and
   FeSi). Of the stored integral matrices only the nuclear
   potential changed. Its largest change in any element:

       shipped basis, ten systems     8e-11 to 2.4e-08
       shipped basis, FeSi            1.0e-07
       round 2 basis at 0.12          4e-09 to 1.1e-07

   against elements of order one. So the defect of 24.2 did no
   visible harm to results obtained with the shipped basis, and
   the repair does not disturb them.
6. **The time.** Part (a) is in 24.6; parts (b) and (c) were set
   aside by the programmer.
7. **Both builds and more than one rank.** The molecules run the
   real (gamma-point) engine and the solids the complex one;
   quartz and methane on four ranks give the same energies and
   iteration counts as on one.
8. **The generator's own test program.** NOT PASSED, for reasons
   that are not this repair's. Written with `-n` it compiles,
   with the new `boys` inside it, but it cannot be run: its
   numerical-integration routine writes past the end of an
   array, and no example of its input file exists. Written with
   `-n -dncb` it does not compile, because the generator writes
   `boys` into it twice. Both faults are in generator code this
   repair did not touch; they are BUG-036 of the ledger.

Not checked by any of this: the derivative routine
`dnuclear3CIntgCB`, whose eighth order (BUG-014) is now set but
which no run exercises.
