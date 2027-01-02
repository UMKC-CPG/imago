## 82. The List of Potential Sites in Reach: Nuclear Stage
## (implements DESIGN 50.6 as amended)

Status: written 2027-01-01 on the programmer's instruction to do
for the nuclear stage what PSEUDOCODE 81 did for the electronic
stage. Not read by him before it was coded; the state of the code
and of the checks is 82.8.

This section also specifies the routine that makes one list for
each potential type (82.4), which PSEUDOCODE 83 uses as well.

### 82.1 What It Codes

`nuclearPE` is called for a pair of exponents of a pair of atoms
and asks every site of the cell whether its nucleus is in reach.
After this section the sites in reach are listed once for the pair
of atoms and the image of the second atom, one list for each
potential type, and `nuclearPE` reads the lists.

Files: `src/imago/integrals.F90` only (`gaussOverlapNP`,
`nuclearPE`, `makePotSiteList`, and the new `makeTypeSiteLists`).

### 82.2 Seam Inventory

Read in `src/imago/integrals.F90` at commit `d060c40`,
`basis.f90`, `potSites.f90`, `potTypes.f90` and
`gaussRelations.f90`.

**What `nuclearPE` consumes today, and where it comes from.**

- `numPotSites`, `potSites(m)%cartPos`, `%potTypeAssn`: module
  `O_PotSites`, loaded at input, never changed afterwards.
- `potTypes(t)%elementID`, `%nucCharge`, `%nucAlpha`: module
  `O_PotTypes`, loaded at input. `nuclearPE` reads them through
  `initializePotSite` (`basis.f90`), which only copies them out.
- `alphaNucDist(a1, a2, potElement, e1, e2)`: module
  `O_GaussianRelations`, allocated and filled once before the
  integral stages. Index 1 is the exponent of atom 1.
- `alphaDist`, `alphaCenter`: the same module.
- The table of lattice vectors and `findLatticeVector`: module
  `O_Lattice`.
- Its arguments, all from `gaussOverlapNP`: the pair of exponents,
  the elements, `currentlmAlphaIndex`, `shiftedAtomSiteSep`, the
  two positions, `currentAlphas`.

**What it produces.** `oneAlphaPair`, within the block of the two
exponents, and `contrib`. Nothing else: the nuclear stage has no
mask like `anyElecPotInteraction` and no terms.

**The order of the sites.** `potSites.f90` marks a site with
`firstPotType = 1` when its type number is higher than that of the
site before it, and says the input is sorted by type. So the sites
of one type stand one after another, `potTypes(t)%multiplicity` of
them, beginning at the marked site. `electronicPE` and
`gaussOverlapHamPSCF` already rely on this; `nuclearPE` did not
need it and now does.

**The order of the exponents.** The first exponent of an atom is
its smallest (the programmer, PSEUDOCODE 81.2). Index (1,1) is
used for the widest reach.

**Where the list is made.** `gaussOverlapNP` has the same loops as
`gaussOverlapEP`: pairs of atoms (dealt among processes), images
`k` of atom 2, then pairs of exponents. The list depends on the
two atoms and the image, so it is made inside the `k` loop, after
the test `if (shiftedAtomSiteSep > currentNegligLimit) cycle` and
before the loops over exponents. Each process makes the lists of
its own pairs; nothing is sent.

**Who allocates.** `gaussOverlapNP` allocates the arrays of the
lists beside its other work arrays and deallocates them with them.

### 82.3 A Change to `makePotSiteList` (PSEUDOCODE 81.4)

One argument is added, `firstEntry` (integer, in), after
`numSites`: the place in `listedSites` and `listedSepSqrd` where
the first entry is to go. Entries go to `firstEntry`,
`firstEntry + 1`, ...; `numListedSites` still returns how many
were made. The arrays are enlarged when
`firstEntry - 1 + numListedSites` equals their length, keeping all
they hold. `orderPotSiteList` is given only the entries just made.
The electronic stage passes 1 and is otherwise unchanged.

### 82.4 `makeTypeSiteLists`

```
subroutine makeTypeSiteLists (listCentre, halfAtomSep, typeMaxReach,
                              numTypesInReach, reachFirstSite,
                              reachFirstEntry, reachLastEntry,
                              listedSites, listedSepSqrd)

   in:  listCentre(3)       midpoint of the two atoms
        halfAtomSep         half the distance between them (a
                            distance, not a square)
        typeMaxReach(numPotTypes)
                            for each potential type, the SQUARE of
                            the widest reach of its sites from the
                            centre of any overlap of the two atoms;
                            zero or less leaves the type out
   out: numTypesInReach     types with at least one entry
        reachFirstSite(r)   index in potSites of the first site of
                            the r-th such type
        reachFirstEntry(r), reachLastEntry(r)
                            where its entries stand
   inout: listedSites(3,:), listedSepSqrd(:)   allocatable

   numTypesInReach = 0
   numEntries      = 0
   for site = 1 .. numPotSites
      if potSites(site)%firstPotType == 0: next site
      type = potSites(site)%potTypeAssn
      if typeMaxReach(type) <= 0: next site
      listRadius = sqrt (typeMaxReach(type)) + halfAtomSep
      call makePotSiteList (listCentre, listRadius**2, site,
            potTypes(type)%multiplicity, numEntries + 1,
            numTypeEntries, listedSites, listedSepSqrd)
      if numTypeEntries == 0: next site
      numTypesInReach += 1
      reachFirstSite(numTypesInReach)  = site
      reachFirstEntry(numTypesInReach) = numEntries + 1
      reachLastEntry(numTypesInReach)  = numEntries + numTypeEntries
      numEntries += numTypeEntries
```

The radius is that of PSEUDOCODE 81.3 with the type's own reach.
The three tables have `numPotTypes` elements, allocated by the
caller.

### 82.5 `gaussOverlapNP`

1. New local arrays: `listedSites(dim3,:)` and `listedSepSqrd(:)`
   (allocatable, 1024 to start), `typeMaxReach(numPotTypes)`,
   `reachFirstSite`, `reachFirstEntry`, `reachLastEntry`
   (`numPotTypes` each); scalars `numTypesInReach`, `pairFactor`,
   `listCentre(dim3)`.
2. In the `k` loop, after the test on `currentNegligLimit`:

```
   pairFactor = 1 - shiftedAtomSiteSep / alphaDist(1,1,e1,e2)
   for type = 1 .. numPotTypes
      if potTypes(type)%nucCharge < smallThresh:
         typeMaxReach(type) = 0
      else
         typeMaxReach(type) = pairFactor *
               alphaNucDist(1,1,potTypes(type)%elementID,e1,e2)
   listCentre = (currentPosition(:,1) + shiftedAtomPos) / 2
   call makeTypeSiteLists (listCentre,
         sqrt (shiftedAtomSiteSep) / 2, typeMaxReach, ...)
```

   The product is the expression `nuclearPE` evaluates, at the
   first exponent of each atom. A type whose charge factor is
   below `smallThresh` is left out here, as `nuclearPE` skipped
   its sites.
3. The `k` loop is NOT left when no type is in reach. The loops
   over exponents run, `nuclearPE` returns `contrib` false for
   each pair, and nothing is added, as today.
4. The call of `nuclearPE` gains the arguments `numTypesInReach`,
   `reachFirstSite`, `reachFirstEntry`, `reachLastEntry`,
   `listedSites`, `listedSepSqrd`, `listCentre`.

### 82.6 `nuclearPE`

The opening is unchanged: `overlapCenter`, the zeroing of the
block of `nucPotAlphaOverlap`, `contrib = false`. Then:

```
l1l2Switch   = (as today; it depends on the pair of exponents only)
pairFactor   = 1 - shiftedAtomSiteSep / alphaDist(a1,a2,e1,e2)
centreOffset = sqrt (sum ((overlapCenter - listCentre)**2))

for r = 1 .. numTypesInReach
   call initializePotSite (reachFirstSite(r), potType, potElement,
                           zFactor, nucAlpha, potPosition)
   threeAlphaDist = pairFactor * alphaNucDist(a1,a2,potElement,e1,e2)
   if threeAlphaDist < 0: next r
   walkLimitSqrd = (sqrt (threeAlphaDist) + centreOffset)**2

   for entry = reachFirstEntry(r) .. reachLastEntry(r)
      if listedSepSqrd(entry) > walkLimitSqrd: leave this loop
      if sum ((overlapCenter - listedSites(:,entry))**2)
            > threeAlphaDist: next entry
      contrib = true
      call nuclear3CIntg (alpha1, alpha2, nucAlpha,
            currentPosition(:,1), shiftedAtomPos,
            listedSites(:,entry), l1l2Switch, oneAlphaPair)
      nucPotAlphaOverlap(block) -= oneAlphaPair(block) * zFactor
```

The close is unchanged. `pairFactor * alphaNucDist(...)` performs
the same two operations on the same numbers as the present
expression, so `threeAlphaDist` is the same to the last bit. The
test on `smallThresh` is gone from here because such types are not
listed (82.5). Removed: the use of `numPotSites`, `O_Lattice`, and
the locals of the two old loops.

What differs from today, and only this: the sites are visited type
by type and nearest first, so the additions into
`nucPotAlphaOverlap` are made in another order. The set of
integrals is the same (DESIGN 50.4).

### 82.7 Checks

As PSEUDOCODE 81.8, for this stage.

1. Calls of `nuclear3CIntg` for each value of `l1l2Switch`, base
   and changed, equal on silicon, the 72-atom quartz cell, rutile
   and CeO2.
2. Total energies within 1e-9 Hartree with equal iterations on the
   same structures, and on quartz with two and four processes.
3. The time of the stage on all four, three runs of each engine in
   turn.
4. No stop with the message of 81.7.
5. The standing tests that run the engine.

### 82.8 State of the Code and the Checks

Coded 2027-01-01 as written above. Checked the same day in
`jobs/claude/lattice_sum_factorization/` (`build82.sh`,
`runs82.sh`, `add_counters82.py`; runs in `runs82/`). The base
engine (`bin_base82/`) is commit `d060c40`; the changed one
(`bin_test82/`) is built from the repository's
`src/imago/integrals.F90`, byte for byte, and holds the changes of
this section and of PSEUDOCODE 83 together. Both are built in one
build directory at processor level x86-64-v3, with that one file
the only difference.

1. **Passed.** Calls of `nuclear3CIntg` equal for every value of
   `l1l2Switch`: 40,578 (silicon), 2,364,216 (quartz, 72 atoms),
   316,280 (rutile), 118,476 (CeO2).
2. **Passed.** Total energies of the changed engine and the base,
   equal iterations in every pair: silicon, rutile and CeO2 within
   4e-13 Hartree in three pairs of runs each; quartz on one
   process -1.3e-11, on two -1.2e-11 (job 20411414), on four
   +2.2e-11 (job 20412084).
3. **The time of the pair loop of the stage**, seconds, means of
   three runs of each engine in turn, one process:

   | Structure | Base | Changed | Ratio |
   | --- | --- | --- | --- |
   | quartz, 72 atoms | 2.667 | 0.920 | 0.34 |
   | silicon, 2 atoms | 0.020 | 0.022 | 1.1 |
   | rutile, 6 atoms | 0.092 | 0.105 | 1.14 |
   | CeO2, 3 atoms | 0.062 | 0.067 | 1.08 |

   On two processes the pair loop of quartz went from 1.05 s to
   0.35 s, on four from 0.49 s to 0.16 s (means over the
   processes). As in the electronic stage, the large cell gains
   (2.9 times) and the cells of a few atoms lose a little: here
   about a hundredth of a second in a run.
4. **Passed.** No run stopped with the message of 81.7.
5. **Passed, for what it covers**: the 172 tests of PSEUDOCODE
   81.10, item 6, with the changed engine.

**Two things met on the way that are not of this section**, both
with the base engine as well as the changed one, recorded as
BUG-045 in `dev/campaigns/debug.md`:

- A run on four processes that the scheduler had spread over two
  nodes either stopped at the first secular equation, unable to
  read a stored matrix back, or finished with a wrong total energy
  and exit status zero. The same engines on four processes of one
  node are correct.
- A density of states job (`imago.py -dos`) under `mpirun` did not
  get past its overlap stage in twenty minutes, on two and on four
  processes. So check 2 on several processes was made on the
  self-consistent cycle alone.
