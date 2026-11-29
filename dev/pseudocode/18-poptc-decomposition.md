## 18. POPTC Decomposition Index (DESIGN 11)

Before any transition is computed, a partial optical run must
decide which partial each basis function belongs to.  This
section specifies that assignment for all four offered cells.
The IBZ correction applied afterwards is section 7a.

### 18.1 What is built

Five things, all sized from the decomposition request.  The
first three are what the accumulation and the output need; the
last two describe the *layout* and exist so that section 7a can
carry a partial through a symmetry operation.

- `sumNumPartials` -- how many partials this run produces.
  The stored pair matrix is this squared, so it is also the
  cost driver of DESIGN 11.4.  Note that a type-grouped
  request is not automatically the small one: `numAtomTypes`
  is fixed and tiny for a crystal or a defect supercell, but
  in an amorphous cell a type is an environment bin and the
  count grows with the cell (DESIGN 11.4).
- `pOptcIndex(valeDim)` -- for each basis function, the
  partial it contributes to.  This is the whole of the
  decomposition; everything downstream just accumulates
  through it.
- `partialsIndex(sumNumPartials)` -- how many basis functions
  feed each partial.  The Kramers-Kronig consumer needs it to
  normalize, since a complete set of partials must carry the
  additive constant of `eps1 = 1 + (2/pi) Int[...]` exactly
  once between them rather than once each.
- `segmentBase(numSegments + 1)` -- where each segment's block
  of partials begins, as a zero-based offset, with the extra
  final entry holding `sumNumPartials`.  A segment is a type
  for the type-grouped cells and a site for the atom-grouped
  ones.
- `slotsPerSegment(numSegments)` -- how many partials each
  segment owns, which is `segmentBase(s+1) - segmentBase(s)`.
  Stored rather than recomputed because section 7a walks it
  directly.

**The last two must outlive this routine**, which is the only
reason they are listed here at all.  Section 7a builds its
`partialPerm` table by taking each site's block of partials and
re-basing it onto the block of the site's image under a
symmetry operation, and that re-basing is expressible only in
terms of these two arrays.  A version of this walk that treated
them as scratch would leave 7a with nothing to build from.

### 18.2 One walk, two parameters

DESIGN 11.2 defines a cell by two independent choices, and
the assignment mirrors that directly rather than branching
per code.  The two parameters are:

- **segment key** -- what a partial belongs to.  The atom's
  TYPE index for the type-grouped cells, the atom's SITE
  index for the atom-grouped ones.
- **slots per segment** -- ONE for the total-resolved cells,
  and one per radial function (per QN_nl pair) for the
  nl-resolved ones.

Writing it as one parameterized walk rather than four
branches is worth doing for a reason beyond tidiness: it
makes the grid of DESIGN 11 visible in the code, so that a
cell added later is a new parameter value rather than a new
branch that must remember to do everything the others do.

The walk itself is indifferent to what a type means -- it
reads `atomTypeAssn` and groups by it.  What that grouping
is *worth* to the reader of the output is not indifferent,
and DESIGN 11.6 is where that is set out: for a defect
supercell in particular, a type-grouped partial averages the
defect neighbourhood into the bulk, because the types were
assigned from the pre-defect symmetry on purpose.

```
# Resolve the request into the two parameters.
#   detailCodePOPTC 0 does not reach here at all.
if detailCodePOPTC in (1, 2):  grouping = TYPE
else:                          grouping = ATOM
if detailCodePOPTC in (1, 3):  resolution = TOTAL
else:                          resolution = NL

if grouping == TYPE: numSegments = numAtomTypes
else:                numSegments = numAtomSites

# Lay out the partials: each segment owns a contiguous block,
#   segmentBase records where each block starts, and
#   slotsPerSegment records how long it is.  Both are kept
#   past the end of this routine for section 7a.
segmentBase(1) = 0
for s = 1, numSegments:
   typeOfSegment = (grouping == TYPE) ? s
                                      : atomTypeAssn(s)
   if resolution == TOTAL:
      slots = 1
   else:
      slots = sum over l of
              atomTypes(typeOfSegment)%numQN_lValeRadialFns(l)
   slotsPerSegment(s) = slots
   segmentBase(s+1)   = segmentBase(s) + slots

sumNumPartials = segmentBase(numSegments + 1)

# Assign every basis function.  The walk is over SITES in all
#   four cells, because that is the order the basis functions
#   are laid out in; only the destination differs.
partialsIndex(:) = 0
valeDimIndex = 0
for site = 1, numAtomSites:
   currentType = atomTypeAssn(site)
   segment = (grouping == TYPE) ? currentType : site

   slot = 0
   for l = 1, lAngMomCount:                 # 1=s 2=p 3=d 4=f
      for radialFn = 1, atomTypes(currentType)%
                        numQN_lValeRadialFns(l):

         # A total-resolved segment has a single slot that
         #   every radial function shares.  An nl-resolved
         #   one advances, so the slots run s, p, d, f in
         #   the order the basis is laid out.
         if resolution == TOTAL: slot = 1
         else:                   slot = slot + 1

         partial = segmentBase(segment) + slot

         for m = 1, (l-1)*2 + 1
            valeDimIndex = valeDimIndex + 1
            pOptcIndex(valeDimIndex) = partial
            partialsIndex(partial) = partialsIndex(partial) + 1
```

**Note what this removes.**  Counting `partialsIndex` by
incrementing once per assigned basis function is correct for
every cell, including the type-grouped ones where several
sites feed one partial.  A type-grouped count obtained
instead by measuring runs of equal `pOptcIndex` would be
correct only while every atom of a type is contiguous in the
basis ordering.  That happens to hold -- Imago sorts sites by
type for reasons that have nothing to do with this code --
but depending on it means an unrelated change to site
ordering breaks the normalization silently.  The increment
does not care.

**What the segment index means, and why 7a can assume it.**
The walk assigns `segment = currentType` for the type-grouped
cells and `segment = site` for the atom-grouped ones, so for
codes 3 and 4 the segment index *is* the atomic site index and
`segmentBase` and `slotsPerSegment` are indexed by site
directly.  Section 7a relies on exactly that when it writes
`segmentBase(site)`, and it is entitled to: the correction runs
only for `detailCodePOPTC >= 3`, which is the atom-grouped
half.  For codes 1 and 2 those two arrays are indexed by type
instead and no correction is applied, so the two readings never
have to coexist.

### 18.3 The withdrawn cell

There is no branch for a QN_nlm resolution.  Assigning each
basis function its own partial is a one-line change to the
walk above, and it must not be made: DESIGN 11.2 gives two
independent reasons, the binding one being that the pair
matrix would be `valeDim` squared.  The `QN_mLetter` naming
tables that only an nlm-resolved printer would need are
correspondingly absent.

### 18.4 What the printer walks

`printSpectrumPOPTC` must visit the partials in the same
order this section lays them out, since the file's sequence
numbers are the only thing tying a spectrum to its label.
The nesting is therefore the same doubly-parameterized walk,
run over the pair (initial partial, final partial):

```
for each initial partial p in layout order:
   for each final partial q in layout order:
      write SEQUENCE_NUM, the two labels, then the
        TOTAL/x/y/z columns for that pair
```

Labels follow the grouping.  A type-grouped partial names its
type; an atom-grouped one names its site.  An nl-resolved
partial appends the QN_l letter and the radial function
number.  The total spectrum is always written first, as
sequence number 1, before any pair.

---

