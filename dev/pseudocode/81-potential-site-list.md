## 81. The List of Potential Sites in Reach: Electronic Stage
## (implements DESIGN 50, sections 50.3 to 50.5)

Status: written 2027-01-01, and read by the programmer, who said to
code it and settled the order of the exponents (81.2). CODED THE
SAME DAY. Three forms of the list were measured (81.10, 81.12,
81.13). In the one that stands the integrals are unchanged, the
72-atom cell is 2.1 times faster in this stage and cells of 2 to 6
atoms are 3% to 8% slower (81.13); the programmer accepted that
exchange and said to commit. The making of the order by shells
(81.4) was written by Claude after the programmer's ruling for an
ordered list, and was reported to him with its measurement, not
read by him as pseudocode before it was coded. It covers
the electronic potential integral stage only. The nuclear stage,
`gaussOverlapHamPSCF` and the forces follow, each in a section of
its own, after this one is coded and checked (DESIGN 50.10).

### 81.1 What This Codes

In the electronic potential integral stage, every pair of exponents
of a pair of atoms tests every potential site of the term's type to
learn whether it is in reach. In a cell of 72 atoms those tests are
63% of the stage (DESIGN 50.1). This section makes, once for a pair
of atoms and an image of the second atom, a list of the site images
that any pair of exponents could reach, and has each pair of
exponents walk that list.

One file is changed, `src/imago/integrals.F90`:

- a new subroutine `makePotSiteList` (81.4);
- `gaussOverlapEP`: it owns the list, finds the smallest exponent of
  each atom, makes the list inside its loop over images, and skips
  the loops over exponents when the list is empty (81.5);
- `electronicPE`: it walks the list in place of its two loops over
  sites and lattice vectors (81.6).

Not changed: `nuclearPE`, `gaussOverlapNP`, `gaussOverlapHamPSCF`,
`forces.F90`, the deal of terms among processes, and every file
format. The integral routine `electron3CIntg` is called with the
same arguments as before.

The code named here was read on 2027-01-01 at commit `7729e8f`:
`gaussOverlapEP` and `electronicPE` whole, `elecPotGaussOverlap`
from its table of terms to its end, `checkElecPotInteraction`,
`findLatticeVector` (`lattice.f90`), the three tables of reach
(`gaussRelations.f90`) and `multWithBasisFn1` (`intgSaving.F90`).
No PSEUDOCODE section was used as a model.

### 81.2 Seam Inventory

DESIGN 50.5 lists every quantity consumed and produced, with its
owner, its allocator and the time it is loaded. That inventory holds
for this section unchanged. Three things found while writing this
section are added to it.

- **The first exponent of an atom is its smallest.** DESIGN 50.5
  asked that this be verified before it is relied on. No code
  enforces it: the reader stores the exponents as the basis file
  gives them (`atomicTypes.f90`, line 231). The programmer stated on
  2027-01-01 that the order holds for the exponents of the basis and
  of the potential alike, that everything operates on it, and that
  it is safe to assume. Other code already does
  (`atomicTypes.f90`, line 399; `alphaDist(1,1,...)` as the widest
  limit in `gaussOverlapEP`; the walk of the terms of a type from
  the most diffuse). So this section uses index 1 and makes no
  search.
- **The foot of the loop over images is not reached by a `cycle`.**
  The statement that clears the bit of `anyElecPotInteraction` is
  the last in the loop over images `k`. A pair and image that leaves
  the loop early must clear the bit itself (81.5, step 4).
- **`elecPotInteraction` is set to 0 by the caller and to 1 by
  `electronicPE`.** `gaussOverlapEP` sets it to 0 when the bit test
  passes (line 2644); `electronicPE` sets it to 1 when a site is in
  reach (line 3449). Both stay as they are.

New quantities, all local to `gaussOverlapEP`:

- **`listedSites(3, capacity)`**: allocated at entry with a
  capacity of 1024 entries; loaded by `makePotSiteList` for each
  image; deallocated at exit.
- **`numListedSites`**: a scalar, loaded with it.

### 81.3 The Bound of Reach

All distances are squared distances unless a square root is written.
For the term in hand (`currAlphaNumber`, `currPotElement`), the pair
of atoms with elements `currentElements(1:2)`, and an image of the
second atom at squared separation `shiftedAtomSiteSep`:

```
reachFactor = 1 - shiftedAtomSiteSep
                  / alphaDist(1, 1, currentElements(1),
                              currentElements(2))
maxReach = reachFactor
           * alphaPotDist(1, 1, currAlphaNumber,
                          currentElements(1), currentElements(2),
                          currPotElement)
```

This is the expression `electronicPE` evaluates for one pair of
exponents (`threeAlphaDist`), taken at the first exponent of each
atom, which is its smallest (81.2). It bounds the reach of every
pair of exponents of the two atoms: each factor falls as either
exponent grows, and a pair whose first factor is negative is never
sent to `electronicPE`.

```
if maxReach <= 0:
    the list is empty                     (no pair can contribute)
else:
    listCentre(:) = (currentPosition(:,1) + shiftedAtomPos(:)) / 2
    listRadius = sqrt(maxReach) + sqrt(shiftedAtomSiteSep) / 2
    listRadiusSqrd = listRadius * listRadius
```

### 81.4 `makePotSiteList`

```
subroutine makePotSiteList (listCentre, listRadiusSqrd,
                            firstSite, numSites,
                            numListedSites, listedSites)

   in:    listCentre(3), listRadiusSqrd
          firstSite, numSites     the sites firstSite ..
                                  firstSite + numSites - 1 of
                                  potSites are looked at
   out:   numListedSites
   inout: listedSites(:,:)        allocatable; enlarged here when
                                  it is too short

   uses potSites (O_PotSites); numCellsReal, cellSizesReal,
        cellDimsReal, findLatticeVector (O_Lattice);
        stopMPI (O_MPI)

   numListedSites = 0
   for site = firstSite .. firstSite + numSites - 1

      sitePosition(:) = potSites(site)%cartPos(:)

      # The image of the site nearest to the centre of the list.
      call findLatticeVector (listCentre - sitePosition,
                              nearestVector)
      nearestSep(:) = listCentre - sitePosition - nearestVector
      nearestSepSqrd = sum (nearestSep**2)
      if nearestSepSqrd > listRadiusSqrd: next site

      # How far out the table of lattice vectors must be walked,
      # by the triangle inequality.
      maxVectorSqrd = nearestSepSqrd + listRadiusSqrd
                      + 2 * sqrt (nearestSepSqrd * listRadiusSqrd)
      if maxVectorSqrd > cellSizesReal(numCellsReal):
         stop with the message of 81.7

      for n = 1 .. numCellsReal
         if cellSizesReal(n) > maxVectorSqrd: leave this loop
         if sum ((nearestSep - cellDimsReal(:,n))**2)
               > listRadiusSqrd: next n

         if numListedSites == size (listedSites, 2):
            enlarge listedSites to twice its second extent,
            keeping its content
         numListedSites = numListedSites + 1
         listedSites(:,numListedSites) = sitePosition
               + nearestVector + cellDimsReal(:,n)
```

**One more argument, `firstEntry`**, was added for the stages that
keep a list for each potential type: PSEUDOCODE 82.3. The
electronic stage passes 1.

**The order of the list** (added 2027-01-01 after check 4 of
81.10, by the programmer's ruling on 81.11). The routine has one
more argument, `listedSepSqrd(:)`, allocatable and enlarged
together with `listedSites`. When an entry is added, its squared
distance from the centre of the list is stored beside it:

```
         listedSepSqrd(numListedSites) =
               sum ((nearestSep - cellDimsReal(:,n))**2)
```

(the number just compared with `listRadiusSqrd`). After the loop
over sites, if the list has more than one entry, it is put in
order by `orderPotSiteList` (below).

**How the order is made: shells, not a full sort.** The first
form of this paragraph called `mergeSort` of `O_SortSubs` for a
full ascending order. It was coded and measured (81.12): the sort
cost more than the early exit saved, in every structure. A full
order is more than the early exit needs. It needs only that the
entries near the centre come before those far from it, so the
sphere is cut into `numShells = 64` shells of equal width in
SQUARED distance, and the entries are placed shell by shell, in no
particular order within a shell. That is one pass to count the
entries of each shell and one pass to place them, with no
comparison of one entry against another.

```
subroutine orderPotSiteList (numListedSites, listRadiusSqrd,
                             listedSites, listedSepSqrd)

   shellWidth = listRadiusSqrd / numShells

   for e = 1 .. numListedSites                       (count)
      shellOf(e) = min (numShells,
                        1 + int (listedSepSqrd(e) / shellWidth))
      shellCount(shellOf(e)) += 1

   firstPlace(1) = 1                                 (where each
   for s = 2 .. numShells                             shell starts)
      firstPlace(s) = firstPlace(s-1) + shellCount(s-1)

   unorderedSites = listedSites(:,1:numListedSites)  (place)
   for e = 1 .. numListedSites
      place = firstPlace(shellOf(e));  firstPlace(shellOf(e)) += 1
      listedSites(:,place)  = unorderedSites(:,e)
      listedSepSqrd(place)  = (shellOf(e) - 1) * shellWidth
```

On return `listedSepSqrd` no longer holds the squared distance of
each entry. It holds the squared INNER radius of the entry's
shell: a lower bound of the distance, which never falls from one
entry to the next. That is all the test of 81.6 uses. `shellOf`
and `unorderedSites` are automatic arrays of the length of the
list, so nothing is allocated; `shellCount` and `firstPlace` have
`numShells` elements. The `min` guards the entry that lies exactly
on the sphere. `O_SortSubs` is not used.

The position stored is formed as `electronicPE` forms its
`shiftedPotPos` today (site, then nearest vector, then table
vector), so that an image listed here has the same coordinates, to
the last digit, as the same image has today whenever the nearest
vector found about the centre of the list is the one found about
the centre of the pair of exponents.

`cellSizesReal` is in ascending order and its first entry is the
zero vector; the loop relies on the order, as the loops it replaces
do.

The routine is the single place where a list is made. A later
method of finding the sites (DESIGN 50.7, the second step) replaces
its body and keeps its arguments.

### 81.5 `gaussOverlapEP`

Declarations added: `listedSites` (real, allocatable, two
dimensions), `numListedSites`, `maxReach`, `listRadius`,
`listCentre(3)`.

1. **At entry,** with the other allocations:
   `allocate listedSites(3, 1024)`. **At exit,** with the other
   deallocations: `deallocate listedSites`.

2. (Withdrawn: a search for the smallest exponent of each atom.
   Index 1 is used, 81.2.)

3. **In the loop over images `k`,** directly after the existing
   test `if (shiftedAtomSiteSep > currentNegligLimit) cycle` and
   before `pairXBasisFn2` is set to zero:

   ```
   compute maxReach                                  (81.3)
   if maxReach <= 0:
      numListedSites = 0
   else:
      compute listCentre and listRadius              (81.3)
      call makePotSiteList (listCentre, listRadius**2,
            currPotNumber, currMultiplicity,
            numListedSites, listedSites)
   ```

4. **Directly after step 3:**

   ```
   if numListedSites == 0:
      clear the bit cellIndex of
         anyElecPotInteraction(i, j, matrixIndex)
      cycle                                  (next image k)
   ```

   `matrixIndex` and `cellIndex` were set by
   `checkElecPotInteraction(i,j,k)` at the top of this pass of the
   loop, and `elecPotInteraction` is 0 there, so this is the
   statement at the foot of the loop, made early. What is skipped
   adds nothing: with no integral, `pairXBasisFn2` stays zero,
   `multWithBasisFn1` returns zeros, and the phase factors are
   applied to zeros.

5. **The call of `electronicPE`** gains two arguments,
   `numListedSites` and `listedSites`. Nothing else in the loops
   over exponents changes.

6. **For the order of the list** (81.4): `gaussOverlapEP` also owns
   `listedSepSqrd(:)`, allocated with 1024 elements beside
   `listedSites`, passed to `makePotSiteList`, and deallocated with
   it. The call of `electronicPE` gains two more arguments,
   `listCentre` and `listedSepSqrd`.

### 81.6 `electronicPE`

Two arguments are added, both `intent(in)`: `numListedSites`, and
`listedSites(:,:)`. The `use` of `O_PotSites` and of `O_Lattice` is
removed, with the locals that only the old loops used
(`potPosition`, `latticeVector2`, `centerOriginVect`,
`centerOriginSep`, `shiftedCenterOriginSep`, `maxLatticeRadius2`,
`shiftedPotPos`, and the loop index `n`).

The opening is unchanged: `overlapCenter`, `threeAlphaDist`, the
block of `elecPotAlphaOverlap` set to zero, `contrib = .false.`. The
value of `l1l2Switch` depends on the pair of exponents alone and is
computed once, before the loop. Then, in place of the loop over `m`
and the loop over `n` inside it:

```
for entry = 1 .. numListedSites

   if sum ((overlapCenter - listedSites(:,entry))**2)
         > threeAlphaDist: next entry

   contrib = .true.
   elecPotInteraction = 1

   call electron3CIntg (currentAlphas(alphaIndex(1),1),
         currentAlphas(alphaIndex(2),2), currPotAlpha,
         currentPosition(:,1), shiftedAtomPos,
         listedSites(:,entry), l1l2Switch, oneAlphaPair)

   add the block of oneAlphaPair into elecPotAlphaOverlap
```

The close is unchanged: the block of `elecPotAlphaOverlap` is
copied into `oneAlphaPair`.

**Leaving the walk early** (added with the order of the list,
81.4). Two more arguments, both `intent(in)`: `listCentre(3)` and
`listedSepSqrd(:)`. Before the loop:

```
if threeAlphaDist < 0: skip the loop       (nothing is in reach)
centreOffset  = sqrt (sum ((overlapCenter - listCentre)**2))
walkLimitSqrd = (sqrt (threeAlphaDist) + centreOffset)**2
```

and as the first statement inside the loop:

```
   if listedSepSqrd(entry) > walkLimitSqrd: leave the loop
```

Why this loses nothing: an entry at distance `d` from the centre of
the list is at least `d - centreOffset` from the centre of this
pair of exponents (the triangle inequality). If `d` exceeds the
reach plus `centreOffset`, the entry is out of reach. What is
stored for an entry is a lower bound of its `d` (the inner radius
of its shell, 81.4), so when the stored number exceeds the limit
the true distance does too; and the stored number never falls
along the list, so every later entry is out of reach as well. The
exact test on each entry that remains is unchanged.

### 81.7 The Error Path

One new way to stop, ruled in DESIGN 50.10, item 1. In
`makePotSiteList`, when the walk of the table would need a lattice
vector longer than the table holds:

```
write to unit 20:
   'More lattice points needed for the potential site list'
   'maxVectorSqrd requested=', maxVectorSqrd
   'max available=', cellSizesReal(numCellsReal)
call stopMPI ('Potential site list exceeds the lattice table.')
```

The wording follows the message the loop over images of the second
atom gives in the same case. `stopMPI` is used, and not a bare
`stop`, because the stage runs on every process.

### 81.8 Checks

From DESIGN 50.9. The base engine is built from the commit this is
coded on; the changed engine is the same with `integrals.F90`
copied in by name. Both are built in
`jobs/claude/lattice_sum_factorization/`, at the processor level
`x86-64-v3`.

1. **The same integrals.** Counters of the calls of
   `electron3CIntg` for each value of `l1l2Switch`, added to COPIES
   of the base and the changed file (never to the repository), on
   silicon, the 72-atom quartz cell, rutile and CeO2 (note section
   12.7). The counts are to be equal for every value, or each
   difference traced to an image at the edge of reach.
2. **The same energies.** Total energy of the changed engine less
   that of the base at most 1e-9 Hartree in magnitude, with equal
   numbers of iterations: on the four structures of check 1; on
   silicon with a 4 x 4 x 4 mesh (the complex engine) and the
   quartz cell at one k-point (the real engine); and on the quartz
   cell with two and with four processes.
3. **The same pruning.** The number of passes of the loop over
   images skipped by `checkElecPotInteraction`, counted for each
   term in the copies of check 1, equal before and after.
4. **The time.** The "compute" time of the stage on the 72-atom
   cell, three runs of each engine in turn, with the number of
   sites looked at by `makePotSiteList` and the number of entries
   listed.
5. **The new stop does not fire.** No run of checks 1 to 4 stops
   with the message of 81.7. If one does, that is reported to the
   programmer before anything else is changed, since it means the
   present code has been dropping images there in silence.
6. **The standing tests.** The Python suite that exercises the
   engine passes with the changed engine as it does with the base.

### 81.9 What Is Recorded Afterwards

The state of each check under a heading "State of the checks" in
this section; a finding in `dev/campaigns/performance.md` with the
measured times; and the status line of DESIGN 50.

### 81.10 State of the Checks

Made 2027-01-01 in `jobs/claude/lattice_sum_factorization/`
(`build81.sh`, `runs81.sh`, `add_counters81.py`; runs in `runs81/`).
The base engine is `bin_v3/` and the changed one `bin_test81/`; the
counting engines are `bin_count_base/` and `bin_count_test/`. All
four are built in one build directory from one export of the
sources, with `integrals.F90` the only file that differs. The
export equals the repository at commit `7729e8f` but for clock
readings in `scfExchCorrPot.F90`, the same in every engine.

**The result in one line: the integrals are exactly the same and
the 72-atom cell is 1.7 times faster in this stage, but THE THREE
SMALL CELLS ARE SLOWER, by 18% to 39%. Check 4 is therefore not
passed as the section stands, and the programmer is to rule on
81.11 before this is committed.**

1. **Passed.** The calls of `electron3CIntg` for each value of
   `l1l2Switch` are equal, to the last call, in all four structures:
   1,537,160 (silicon), 69,375,744 (quartz, 72 atoms), 10,243,472
   (rutile) and 4,394,516 (CeO2). No image at the edge of reach fell
   differently.
2. **Passed.** Total energy of the changed engine less that of the
   base, with equal numbers of iterations in every pair:

   - silicon, 4 x 4 x 4: -1.1e-14 Hartree (3 iterations);
   - rutile, 4 x 4 x 4: +2.6e-13 (14);
   - CeO2, 4 x 4 x 4: -1.3e-13 (17);
   - quartz, 72 atoms, one k-point, one process: -1.7e-11 (10),
     the same in three runs of each;
   - the same on two processes: -1.3e-11 (10);
   - the same on four processes: +3.1e-11 (10).

   The runs on two and four processes were batch jobs 20393688 and
   20393687 on AMD nodes of the general partition.
3. **Passed.** The running totals of passes skipped through
   `anyElecPotInteraction`, and of calls, are equal after every
   term: 16 terms of silicon, 32 of quartz, 38 of rutile, 48 of
   CeO2.
4. **NOT PASSED AS A WHOLE.** The "compute" time of the stage in
   seconds, one process:

   | Structure | Base | Changed | Ratio |
   | --- | --- | --- | --- |
   | quartz, 72 atoms (mean of 3) | 41.40 | 24.55 | 0.59 |
   | silicon, 2 atoms | 0.396 | 0.476 | 1.20 |
   | rutile, 6 atoms | 2.146 | 2.981 | 1.39 |
   | CeO2, 3 atoms | 1.772 | 2.093 | 1.18 |

   The three runs of quartz agree within 0.3 s for each engine; the
   small cells were run once. On two processes the stage of quartz
   went from 14.7 s to 9.1 s, and on four from 7.5 s to 4.5 s. The
   whole run of quartz went from 86.7 s to 69.5 s.

   In quartz `makePotSiteList` looked at 28.9 million sites, where
   the old loop made 757 million tests, and listed 102 million
   entries.

   **Why the small cells lose, and quartz gains less than DESIGN
   50.7 expected.** The list is made for the most diffuse pair of
   exponents, and every pair of exponents walks all of it. In a
   small cell a site has many images within that widest reach (the
   lists of silicon average 164 entries), while a tight pair of
   exponents reaches a handful. The old loops looked at the few
   sites of the cell and then only at the images within the reach
   of the pair in hand; the list makes a tight pair read the whole
   of a long list to find its few. DESIGN 50.7 named this and left
   the cure (the list in order of distance, so that a pair stops
   early) until a measurement asked for it. This one does.
5. **Passed.** No run stopped with the message of 81.7.
6. **Passed, for what it covers.** `test_imago_gamma_kp.py`,
   `test_scf_convergence.py`, `test_scf_mixing.py`,
   `test_overlap_rcond.py`, `test_imago_api.py` and
   `test_imago_time_limit.py`: 172 tests pass with each engine. They
   take twelve seconds in all, so they exercise the engine little;
   checks 1 to 3 are the real comparison.

### 81.11 The Order of the List: Proposed, then Ruled

RULED by the programmer on 2027-01-01: write the ordered list into
81.4 and 81.6, then code and measure it. That is done in those
sections (and 81.5, item 6); the measurement is in 81.12. The
proposal as it was put follows.

- `makePotSiteList` also records, for each entry, its squared
  distance from the centre of the list, and returns the entries in
  ascending order of that distance.
- `electronicPE` computes once, for its pair of exponents, the
  largest distance from the centre of the list at which an entry
  can still be in its reach: the square root of `threeAlphaDist`
  plus the distance of its own centre from the centre of the list.
  It leaves the walk at the first entry beyond that.

The integrals computed are the same set. The order of their
addition changes again, at the level of rounding.

What is not known until it is tried: the cost of putting each list
in order (quartz makes about 800 thousand lists of about 130
entries), against the tests it saves. Two lesser forms exist if the
ordering costs too much: the distance stored but the list left
unordered, which makes each failed test one comparison; and the
order made only for lists longer than some length.

The alternatives to adding this are to commit the code as it is
(a gain for large cells, a loss for small ones) or to choose
between the old loops and the list by the size of the cell, which
keeps two versions of the same loop in the source.

### 81.12 The Fully Sorted List, Measured

Made 2027-01-01 (`build81b.sh`, `runs81b.sh`, runs in `runs81b/`;
the engine is kept as `bin_test81_sorted/`). The list was put in
full ascending order with `mergeSort`, as 81.4 first said.

**Checks 1, 2, 3 and 5 passed again**: equal calls for every case
and equal pruning after every term in the four structures; energies
within 1.4e-11 Hartree of the base with equal iterations, on one,
two and four processes (jobs 20395147, 20395146); no stop.

**Check 4: slower than the list in the order it was found, in
every structure.** Seconds of the stage, one process; the first and
last columns are means of three runs:

| Structure | Base | Unordered | Sorted |
| --- | --- | --- | --- |
| quartz, 72 atoms | 41.48 | 24.55 | 27.73 |
| silicon | 0.392 | 0.476 | 0.503 |
| rutile | 2.144 | 2.981 | 3.238 |
| CeO2 | 1.751 | 2.093 | 2.178 |

A counting engine (`bin_count_list/`, `add_counters81c.py`) says
where the time goes:

| | quartz | silicon | rutile | CeO2 |
| --- | --- | --- | --- | --- |
| entries read, no early exit (millions) | 2567 | 42.5 | 416 | 176 |
| entries read, early exit (millions) | 295 | 5.7 | 47 | 20 |
| seconds making lists, with the sort | 13.1 | 0.143 | 1.38 | 0.53 |
| seconds in the sort alone | 8.3 | 0.114 | 1.08 | 0.42 |

So both halves of the idea were confirmed, and the means was
wrong. The early exit removes nearly nine entries of every ten
read, which is what 81.10 supposed the small cells were losing to.
But a read costs little (about 2.3 ns: quartz gained 5.2 s for
2272 million reads not made), and `mergeSort` costs about 80 ns
for each entry it orders, so the sort took 8.3 s to save 5.2 s.

With the order at no cost, the same numbers put the small cells
level with the base (silicon 0.39 s, rutile 2.13, CeO2 1.73) and
quartz near 19.3 s. That is the most any ordering can give, and it
is why 81.4 now makes the order by shells, in two passes without
comparisons. Its measurement is 81.13.

### 81.13 The List in Shells, Measured: the Code as It Stands

Made 2027-01-01 (`build81d.sh`, `runs81b.sh` with the run root
`runs81d/`; engines `bin_test81/` and `bin_count_test/`). The file
built is the repository's `src/imago/integrals.F90`, byte for byte.

1. **Passed.** Calls of `electron3CIntg` equal for every value of
   `l1l2Switch` in the four structures (the totals of 81.10).
2. **Passed.** Energy of the changed engine less that of the base,
   equal iterations in every pair: silicon within 3e-14 Hartree in
   three pairs of runs; rutile within 4e-13; CeO2 within 2e-13;
   quartz on one process +2.1e-11 (the same in three runs), on two
   -1.8e-11, on four +3e-12 (jobs 20396232 and 20396231).
3. **Passed.** Passes skipped through `anyElecPotInteraction`, and
   calls, equal after every term.
4. **Passed for the large cell; the small cells lose a little.**
   Seconds of the stage on one process, means of three runs of each
   engine taken in turn:

   | Structure | Base | Changed | Ratio |
   | --- | --- | --- | --- |
   | quartz, 72 atoms | 41.52 | 20.10 | 0.48 |
   | silicon, 2 atoms | 0.387 | 0.399 | 1.03 |
   | rutile, 6 atoms | 2.124 | 2.301 | 1.08 |
   | CeO2, 3 atoms | 1.727 | 1.798 | 1.04 |

   The runs of an engine agree within 0.02 s in the small cells
   and 0.2 s in quartz, but for one base run of quartz at 42.8 s.
   On two processes the stage of quartz went from 15.4 s to 8.2 s,
   on four from 7.4 s to 3.8 s. The whole run of quartz went from
   86.0 s to 64.6 s on one process.

   The small cells are at the level 81.12 worked out as the most
   an ordering can give, less the cost of making the shells. They
   do not gain because the old loops had little to waste there: a
   cell of two to six atoms has few sites to ask.
5. **Passed.** No run stopped with the message of 81.7.
6. **Passed, for what it covers**: the 172 tests of 81.10, item 6,
   with the changed engine.

Not measured: a cell between 6 and 72 atoms, so where the change
turns from a small loss to a gain is not known; and no structure
with an f shell on both atoms beyond CeO2.
