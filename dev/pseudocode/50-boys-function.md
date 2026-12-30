## 50. The Boys Function: A Table Written by the Generator
## (DESIGN 24)

AGREED by the programmer 2026-12-08; see the head of DESIGN 24.
The generator (50.2 to 50.7, 50.10), the test of the table (50.9
check 1) and the auxiliary program and test of check 2 are
coded, and `src/imago/gaussIntegrals.f90` was regenerated with
the default table on 2026-12-08 (50.8; the generating directory
is `jobs/claude/boys_fix/regenerate/`). The state of each check
is recorded in DESIGN 24.12.

### 50.1 What this codes

Three changes to the generator of the Gaussian integral file, and
through it one routine of the engine:

- `osrecurintgana.py`: a new function that computes the table
  (50.3); `print_boys` rewritten to print the routine of 50.5
  with that table in it (50.4); the declarations of `F` in four
  printers (50.6).
- `osrecurintg.py`: three new options of the command line for
  the numbers of the table (50.2); the four calls of
  `print_boys` pass them and the highest angular momentum;
  `print_head` writes the licence header (50.7).
  A fourth option chooses between that routine and one without
  a table, printed by a second new function (50.10).
- `osrecurintgrc.py`: the defaults of those four options.
- `src/imago/auxiliary/boysKernelTest.f90` and
  `src/tests/test_boys.py`, new and written by hand, with three
  lines in `src/imago/auxiliary/CMakeLists.txt` (50.9 check 2).
- `src/imago/gaussIntegrals.f90`: regenerated whole (50.8). It is
  never edited by hand.

`print_boys_vec`, the vectorized printers and
`gaussIntegrals.vec.f90` are not touched.

### 50.2 Constants of the method

Three numbers are settings of the generator, held with its other
settings and given in the same two places: a default in
`osrecurintgrc.py` and an option of the command line of
`osrecurintg.py` that overrides it. Each is used both to compute
the table and to print the routine, so the two cannot disagree.

    rc key         option                 default   meaning
    "boysStep"     -bs, --boys_step       "0.05"    spacing of the
                                                    tabulated arguments
    "boysEnd"      -be, --boys_end        "36"      last tabulated
                                                    argument
    "boysPowers"   -bp, --boys_powers     6         highest power of
                                                    the expansion

A fourth setting chooses the method:

    "boysMethod"   -bm, --boys_method     "table"   "table": the
                                                    routine of 50.5
                                                    "series": the
                                                    routine of 50.10

Any other value stops the generator with a message. With
"series" the three settings of the table are not used and are
not checked.

The step and the end are read as text and made into exact
decimals (`Decimal("0.05")`), never into binary floating-point
numbers, so that the tabulated arguments are exact multiples of
the step. The settings object holds them as `boys_step`,
`boys_end` and `boys_powers`. As for the other options, the help
text of each states its default, and `recordCLP` writes them into
the `command` file with the rest.

One constant stays in `osrecurintgana.py`, since it is not
something to be varied:

    BOYS_DIGITS       = 50     decimal digits of the table arithmetic

The settings are checked once, in `reconcile`, and the generator
stops with a message that names the option when:

- the step is not greater than zero;
- the end is not a whole multiple of the step, or is less than
  one step;
- the number of powers is less than 1;
- the end is less than 4. (Beyond the table the routine uses the
  upward relation, which loses digits for small arguments; at 4
  it gives order 7 to 5e-16 and at 2 only to 4e-14, by
  `jobs/claude/boys_fix/bench/results.txt`.)

It does not stop for a setting that is merely less accurate. It
computes the size of the first term left out of the expansion,

    truncation = (boys_step / 2)^(boys_powers + 1)
                 / (boys_powers + 1)!

writes it into the routine's heading comment with the three
settings (50.4), and prints a warning to the terminal when it
exceeds 2e-15. The default gives 1.2e-15.

Derived, for a highest angular momentum `max_lam`:

    num_orders        = 2 * max_lam + 2             (8 for max_lam 3)
    num_table_orders  = num_orders + boys_powers                (14)
    num_table_points  = boys_end / boys_step + 1               (721)

`BOYS_TABLE_STEP`, `BOYS_TABLE_END` and `BOYS_NUM_POWERS` in the
rest of this section mean these three settings.

### 50.3 Generator: compute_boys_table(max_lam, boys_step,
### boys_end, boys_powers)

A function of `osrecurintgana.py`, called by `print_boys` in the
same run of `osrecurintg.py` that writes the integral routines.
No other script takes part and no file passes between them.

Returns a list of `num_table_points` rows; row i (from 0) holds
the `num_table_orders` values F_0(T_i) ... F_top(T_i) as text,
each ready to be written into Fortran. `top` is
`num_table_orders - 1`.

    set the precision of decimal arithmetic to BOYS_DIGITS
    for i = 0 .. num_table_points - 1:
        T = i * BOYS_TABLE_STEP                      (exact decimal)
        expT = exp(-T)                               (decimal)

        # Series (1) of DESIGN 24.4 for the top order.
        term  = 1 / (2*top + 1)
        total = term
        k = 0
        repeat:
            k = k + 1
            term  = term * 2*T / (2*top + 2*k + 1)
            total = total + term
        until term < total * 10^(-(BOYS_DIGITS - 5))
        value[top] = expT * total

        # Downward relation (2) for the rest.
        for N = top down to 1:
            value[N-1] = (2*T * value[N] + expT) / (2*N - 1)

        row i = [ fortran_text(value[N]) for N = 0 .. top ]

At T = 0 the series ends at its first term and the values are
1/(2N+1) exactly. The loop always ends: the ratio of successive
terms is 2T / (2 top + 2k + 1), which falls below one half once
k exceeds 2T.

`fortran_text(value)` converts the decimal to the nearest
double-precision number and writes that number with seventeen
significant digits and the exponent letter `d`, for example
`3.3333333333333331d-01`. Seventeen digits identify a
double-precision number uniquely, so the compiler recovers
exactly the number the generator chose.

The function reads nothing but its argument and has no effect
but its return value. It is called once for each generation of
the file.

### 50.4 Generator: print_boys(f, max_lam, boys_method,
### boys_step, boys_end, boys_powers)

With `boys_method` equal to "series" it calls
`print_boys_series(f, max_lam)` (50.10) and does nothing else.
What follows is the "table" method. Either way the routine
written is named `boys` and has the same arguments, so nothing
that calls it knows which method the file holds; the heading
comment of the routine says which.

The heading comment of item 1 also states the three settings the
file was generated with, the number of tabulated points and
orders, and the truncation of 50.2, so that a reader of the
Fortran can tell which table is in front of them.

Writes, in this order:

1. The comment block that heads the routine today, kept in full
   (the definition of the function, what T is, the references to
   Petersson and Hellsing, Cook, and Helgaker and Taylor), with
   its account of the numerical method replaced by the method of
   DESIGN 24.4: the four relations, the table, the expansion, the
   large-argument branch, and the statement that the table was
   computed by the generator in fifty-digit arithmetic.
2. The routine of 50.5 down to its declarations, with the three
   dimensions written from `num_orders`, `num_table_orders` and
   `num_table_points`, and the three parameters from the
   constants of 50.2.
3. One `data` statement for each row of `compute_boys_table`:

       data boysTable(:,i+1) / v0, v1, ..., v_top /

   broken over continuation lines of at most 80 characters, three
   values to a line.
4. The executable part of 50.5.

The expansion of 50.5 is written out term by term for
BOYS_NUM_POWERS powers; the generator builds that nested
expression from the constant and does not hold it as fixed text.

### 50.5 The generated routine: boys(T, F)

    subroutine boys(T, F)
       uses: pi from O_Constants

       in  : T                real, the argument; never negative
       out : F(numOrders)     F(N+1) holds the order N

       (the values shown are those of the default settings and
        max_lam = 3; the generator writes each from its settings)
       constant numOrders      = 8
       constant numTableOrders = 14
       constant numTablePoints = 721
       constant tableStep      = 0.05
       constant tableEnd       = 36.0
       constant invTableStep   = 20.0          (1 / tableStep)

       local saved, set by data statements, never assigned:
          boysTable(numTableOrders, numTablePoints)
          boysTable(N+1, i+1) = F_N(i * tableStep)

       local: nearestPoint (integer), offsetT, expT, halfInvT, N

       if T < tableEnd:
          # The nearest tabulated argument and the distance to it.
          nearestPoint = nearest integer to (T * invTableStep), plus 1
          offsetT      = T - (nearestPoint - 1) * tableStep

          # Expansion about that point; relation (4) of DESIGN 24.4
          #   makes the higher orders its coefficients. Six powers,
          #   nested so that each costs one multiply and one add.
          for N = 1 .. numOrders:
             F(N) = boysTable(N,   nearestPoint) - offsetT       * (
                    boysTable(N+1, nearestPoint) - offsetT * (1/2) * (
                    boysTable(N+2, nearestPoint) - offsetT * (1/3) * (
                    boysTable(N+3, nearestPoint) - offsetT * (1/4) * (
                    boysTable(N+4, nearestPoint) - offsetT * (1/5) * (
                    boysTable(N+5, nearestPoint) - offsetT * (1/6) *
                    boysTable(N+6, nearestPoint) )))))
       else:
          # Beyond the table: order 0 from the error function, then
          #   the upward relation (3), which is safe for large T.
          expT     = exp(-T)
          halfInvT = 0.5 / T
          F(1)     = 0.5 * sqrt(pi / T) * erf(sqrt(T))
          for N = 1 .. numOrders - 1:
             F(N+1) = ((2N - 1) * F(N) - expT) * halfInvT

The fractions 1/2 ... 1/6 are written as double-precision
constants and are folded by the compiler; no division is done at
run time in the first branch.

Bounds. For T below 36 the product T * invTableStep is below 720,
so `nearestPoint` is at most 721, the last point of the table,
and `offsetT` lies between -0.025 and 0.025 apart from rounding.
The highest order read is N + 6 = 14 for N = 8, the last order of
the table. T = 0 gives point 1 and offset 0, and the routine
returns the tabulated 1/(2N+1).

The routine has no state: the table is written by the compiler
and only read. It may be called from any thread or process.

This is the routine `boys_b` of
`jobs/claude/boys_fix/bench/candidates.f90`, with the table as
constant data in place of a table filled at start-up.

### 50.6 The callers' declarations

In four printers of `osrecurintgana.py` the line

    real (kind=double), dimension (7) :: F

is written from `max_lam` in place of the literal:

    real (kind=double), dimension (<2*max_lam + 2>) :: F

The printers are `print_production_nuclear`,
`print_production_dnuclearcb`, `print_test_nuclear_ana` and
`print_test_dnuclearcb_ana`. All four already receive `max_lam`.
Their loops over m are left as the generator writes them today:
`2*max_lam + 1` passes for the nuclear integral, `2*max_lam + 2`
for its derivative. The second is the loop of BUG-014, now
reading only elements that `boys` has set.

In `main` of `osrecurintg.py` the four calls `ana.print_boys(f)`
become

    ana.print_boys(f, settings.max_lam, settings.boys_method,
                   settings.boys_step, settings.boys_end,
                   settings.boys_powers)

### 50.7 The licence header

`print_head` of `osrecurintg.py` begins every file it writes,
production or test, vectorized or not, with the three lines the
committed file carries today:

    !! SPDX-License-Identifier: ECL-2.0
    !! Copyright (c) 2026 Paul Rulis
    (an empty line)

### 50.8 Regenerating the file

In a directory under `jobs/claude/boys_fix/`, with the generator
from the working tree:

    osrecurintg.py -p -o -k -e -n -m -mv -d -dk -dncb -decb -ko -do

The file it writes replaces `src/imago/gaussIntegrals.f90`
whole. The `command` file the generator leaves there records the
invocation.

An alternative table is tried by adding the options of 50.2 to
that command, for example a shorter table with a coarser spacing:

    osrecurintg.py -p -o -k -e -n -m -mv -d -dk -dncb -decb -ko -do
                   -bs 0.10 -be 12 -bp 8

and building the result in a test tree. Nothing else changes
between two alternatives, and the file committed is the one made
with the settings finally chosen, which then become the defaults
of `osrecurintgrc.py`.

### 50.9 Checks

Run from `jobs/claude/boys_fix/`, with a test build that does not
replace the installed engine.

1. **The table, in Python alone** (a new file of `src/tests/`).
   `compute_boys_table` against values obtained another way: at
   T = 0 the exact 1/(2N+1); for order 0 at every tabulated T the
   closed form with the standard library's error function, to
   1e-15; for every order at a spread of T a direct numerical
   integration of the defining integral in fifty-digit
   arithmetic, to 1e-15. And the text of each value read back as
   a double-precision number equals the number it was written
   from.
2. **The compiled routine** (a small auxiliary program,
   `boysKernelTest`, built as `massVelKernelTest` is, and judged
   by the same test file). It calls `boys` at arguments chosen to
   fall on a tabulated point, midway between two, just either
   side of the end of the table, at zero, and at several hundred
   random values from 0 to 100, and prints all eight orders. The
   test compares each with the series (1) summed for that order
   alone in sixty-digit arithmetic, to a relative error of
   1e-14. (First written as "the fifty-digit integration of
   check 1". The integration needs ever more points as T grows
   and the program's arguments reach 700, so the series is the
   reference and the integration confirms the series at three
   moderate arguments. Amended 2026-12-08 before the test was
   written.) The scattered arguments come from a small generator
   written out in the program, so that they are the same with
   every compiler.
3. **The regenerated file against the committed one**, statement
   by statement with continuation lines joined, spaces removed
   and case folded, as the ledger's comparison of 2026-08-12 was
   made. The only statements that may differ are those of `boys`,
   the two declarations of `F`, and the bound of the loop over m
   in `dnuclear3CIntgCB`.
4. **The cases that failed.** The hydrogen molecule and methane
   with the uncompressed bases of smallest exponent 0.12 and 0.10
   (`jobs/claude/absurd_energy/`): the stored nuclear element of
   the hydrogen 2s orbital at 0.10 must come to within rounding
   of the double-precision value -0.0075 and no longer be -0.409.
   The total energies at 0.10 are reported, not judged: that
   basis cancels beyond what double precision can serve (DESIGN
   24.3).
5. **What moves.** The ten systems of
   `jobs/claude/stage1/direct/results_old.txt` with the shipped
   basis, and the round 2 bases at 0.12: total energy and number
   of iterations beside those of the installed engine. The
   differences are reported to the programmer before the repair
   is accepted (DESIGN 24.7).
6. **The time, in real use** (DESIGN 24.6). On alpha-quartz and
   on one larger system with d or f functions in its basis, with
   the shipped basis, one core, three runs of each:
   a. *Before anything is changed*, the share of the integral
      stage that the present engine spends in `boys`, from a test
      build with the compiler's profiling turned on. This says
      how much there is to gain or lose.
      DONE 2026-12-08, with valgrind's call profiler on the
      installed engine in place of a profiling build (no build
      needed, and no instrumentation in the routine measured);
      the larger system was FeSi. Result in DESIGN 24.6: the
      routine is a third to two thirds of the nuclear potential
      stage, and that stage is about 2 % of a run.
   Parts (b) and (c) were SET ASIDE by the programmer on
   2026-12-08 in the light of (a): with the routine worth about
   1 % of a run at most, differences among the methods cannot
   be measured in a run. The file is generated with the default
   table. The parts are kept here as written in case a workload
   is found where the nuclear stage weighs more (forces, for
   one).
   b. The time of the stage that holds the nuclear potential
      integrals with three engines, built in one test tree with
      the same compiler options: the committed file as it stands
      (the present routine); the file generated with
      `-bm series`; the file generated with the default table.
      The three files differ in `boys` and in the statements of
      check 3 and in nothing else.
   c. If (b) does not show the table clearly ahead, the same
      with the smaller tables of DESIGN 24.4 (end 12; spacing
      0.10 with eight powers), each made by one change of the
      generator's command (50.8).
   The figures are reported to the programmer, who chooses the
   settings.
   Check 2 is run for every setting timed, not for the default
   alone, and for the series method.

### 50.10 The series method: print_boys_series(f, max_lam)

A function of `osrecurintgana.py`. It writes the heading comment
of 50.4 item 1 with the account of this method in place of the
table's, and then the routine below. Shown for max_lam = 3; the
generator writes the dimensions, the table of reciprocals and
the downward lines from `num_orders = 2*max_lam + 2`.

    subroutine boys(T, F)
       uses: pi from O_Constants

       in  : T                real, the argument; never negative
       out : F(numOrders)     F(N+1) holds the order N

       constant numOrders      = 8
       constant changeOverT    = 12.0
       constant maxSeriesTerms = 120

       # 1 / (2 top + 2k + 1) for k = 1 .. maxSeriesTerms, with
       #   top = numOrders - 1 the highest order returned. Written
       #   by the generator as a constant array, seventeen digits
       #   each, so that the series divides by nothing.
       constant seriesRecip(maxSeriesTerms)

       local: k, N, expT, twoT, term, total, halfInvT

       expT = exp(-T)

       if T < changeOverT:
          # Series (1) of DESIGN 24.4 for the highest order. Every
          #   term is positive. It stops when a further term no
          #   longer changes the sum.
          twoT  = 2 * T
          term  = 1 / (2 top + 1)             (a written constant)
          total = term
          for k = 1 .. maxSeriesTerms:
             term  = term * twoT * seriesRecip(k)
             total = total + term
             if term < 1e-17 * total: leave the loop
          F(numOrders) = expT * total

          # Downward relation (2) for the rest; nothing subtracts.
          for N = numOrders - 1 down to 1:
             F(N) = (twoT * F(N+1) + expT) * (1 / (2N - 1))
                                              (written constants)
       else:
          # As the table method beyond its table.
          halfInvT = 0.5 / T
          F(1)     = 0.5 * sqrt(pi / T) * erf(sqrt(T))
          for N = 1 .. numOrders - 1:
             F(N+1) = ((2N - 1) * F(N) - expT) * halfInvT

The downward lines are written out one for each order, not as a
loop, as the benchmarked routine has them.

Bounds. Below T = 12 the ratio of successive terms is
24 / (2 top + 2k + 1) at most, below one half from k = 17 for
top = 7, so the loop leaves long before 120 terms; the limit is
there only so that the loop is bounded. At T = 0 the first test
leaves it at once and the routine returns 1/(2N+1). At and above
12 the upward relation gives order 7 to 5e-16 or better (first
table of `jobs/claude/boys_fix/bench/results.txt`).

The change-over and the limit on terms are fixed in the
generator, not options: the method is carried for comparison
(DESIGN 24.4) and they are the values that were benchmarked. For
a `max_lam` above 3 the accuracy at the change-over has not been
measured; check 2 would show it.

This is the routine `boys_a` of
`jobs/claude/boys_fix/bench/candidates.f90`, with the
reciprocals as constant data in place of an array filled at
start-up.
7. **Both builds**, complex and real (`GAMMA`), since the file is
   compiled into each; and a run on more than one rank.
8. **The test program of the generator** (`osrecurintg.py -n`
   without `-p`): it must still be written, compile, and report
   agreement between the analytic nuclear integrals and its own
   numerical integration.
