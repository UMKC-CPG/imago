## 11. Partial Optical Properties: Decomposition Scheme

This section specifies which decompositions the partial
optical properties offer, how they are numbered, and why the
set stops where it does. It is the first part of the optical
properties code to be brought under the document chain.

### 11.1 What is being decomposed

A total optical calculation forms, for each transition
between an occupied state i and an unoccupied state j, the
momentum matrix element between them, and accumulates its
squared magnitude into a broadened spectrum.

A partial calculation splits that matrix element by where
its two ends sit. Each basis function is assigned to a
group; the matrix element is then resolved into
contributions M(a,b) from initial-state group a and
final-state group b, and the transition probability is
distributed over the resulting pair matrix so that the sum
over (a,b) reproduces the total.

The decisive structural fact is that **the quantity carries
two group indices, not one.** The partial DOS resolves a
single-index quantity, so its storage grows linearly in the
number of groups. The partial optical properties resolve a
pair, so storage grows as the square, and the square is
multiplied by the number of transition pairs, the number of
Cartesian components, the number of k-points and the number
of spins. Everything below follows from that.

### 11.2 The two axes, and the cells worth offering

A decomposition is fixed by two independent choices.

**Grouping** -- what a partial belongs to:

- **type**: every atom of one atomic type contributes to a
  single partial.
- **atom**: every atomic site gets its own partial.

**Resolution** -- how finely a group's basis functions are
split:

- **total**: all basis functions of the group in one
  partial.
- **nl**: one partial per radial function, so per QN_nl
  pair, summed over the m components of each shell.
- **nlm**: one partial per basis function, resolving the
  individual Cartesian components of each shell.

That is a two by three grid. **The nlm column is not
offered**, for two reasons that are independent of each
other, either of which would be sufficient.

The first is cost. At nlm resolution the partial count is
the full valence dimension, so the pair matrix is
`valeDim` by `valeDim` for every transition pair at every
k-point. For a small five atom cell with an extended basis
that is already terabytes. It is not a decomposition that
can be requested and waited for; it is one that cannot be
run.

The second is correctness, and it would bite even if the
storage were free. Individual m components mix under a point
group operation via the representation matrices D^l(R), so
an nlm-resolved quantity cannot be unfolded from an
irreducible wedge by relabeling atoms. Section 2.3 gives the
proof. Note that this applies to the type-grouped nlm cell
as well: summing over every atom of a type does not rescue
it, because the mixing is within a shell rather than between
atoms.

The four remaining cells are all offered:

```
                total            nl
  type      (type, total)   (type, nl)
  atom      (atom, total)   (atom, nl)
```

### 11.3 Numbering, and the principle behind the order

```
  code  grouping   resolution   partial count
  ------------------------------------------------
  0     --         --           no decomposition
  1     type       total        numAtomTypes
  2     type       nl           sum over types of
                                  their radial fns
  3     atom       total        numAtomSites
  4     atom       nl           sum over sites of
                                  their radial fns
```

Code 0 is the default and means an ordinary total optical
calculation with no decomposition performed.

**Grouping is the major key and resolution the minor one.**
The type-grouped cells come first and the atom-grouped cells
after, so the code number is monotone in how finely the
decomposition resolves position. This is not a cosmetic
choice. It makes the IBZ correction a threshold rather than
a memorized set: codes 1 and 2 need nothing, codes 3 and 4
need the atom permutation, and the boundary is a single
comparison. A numbering that interleaved the two groupings
would leave the reader with no way to tell which codes need
the correction except by looking them up, and a reader who
guessed would guess wrong half the time.

**Any cell added later must respect the ordering.** A new
type-grouped cell belongs among the low numbers and a new
atom-grouped one at the end. A change that breaks the
monotonicity costs more than the renumbering it saves,
because it silently invalidates every place that tests the
threshold.

**The numbering is deliberately independent of the partial
DOS detail codes.** The two quantities offer different sets
-- the partial DOS offers nlm and does not offer
(type, total), for the cost reasons above that apply to a
pair matrix and not to a single-index quantity -- so a
shared numbering would have to leave gaps in both. They are
separate schemes and each is stated in full where it is
defined.

### 11.4 Cost, and who is responsible for it

Storage for the pair matrix is

    partials^2 * 3 * transitionPairs * kPoints * spins

in double precision. The `partials` column of the table
above is what to substitute.

The four cells span a wide range. The atom grouped cells
grow with the cell: (atom, total) as the square of the site
count, and (atom, nl) as the square of the site count times
the radial functions per site, which makes it the most
expensive of the four by a wide margin. A few tens of atoms
at nl resolution reaches tens of gigabytes.

The type-grouped cells are bounded by the number of atomic
types instead, and **how much cheaper that is depends
entirely on what the types mean in the system at hand.** For
an ordinary crystal the type count is small and fixed, so a
type-grouped decomposition costs essentially nothing however
large the cell grows. A point defect supercell behaves the
same way and for a reason worth knowing: its types are
assigned from the *pre-defect* symmetry precisely to keep
the count down, so growing the supercell adds sites without
adding types. An amorphous cell does not behave this way at
all. There a type is a bin of locally similar environments
rather than a symmetry orbit, so the type count is set by
how finely the environments were binned and can grow with
the cell. A type-grouped decomposition of an amorphous cell
is therefore not automatically the cheap option, and in the
limit of one type per environment it approaches the cost of
the atom-grouped cell it was chosen instead of. See section
2.3 for what types do and do not mean.

**Storage is not the only cost, and on the cells that
matter it is not the binding one.** The Fortran calculation
produces the pair matrix; `processPOPTC.py` then turns each
pair into its derived spectra, and it does that by invoking
`makePDOS.py` and `imagoKKc` once per pair. Each call to
`makePDOS.py` re-reads the whole raw spectrum file, and that
file is itself quadratic in the partial count. So the
post-processing is quartic in a quantity the calculation is
only quadratic in, and it overtakes the calculation quickly.

Measured on a five atom cell with an extended basis: the
(type, nl) cell has 24 partials and spent 56 minutes in
post-processing, while the (atom, nl) cell has 36 and needs
roughly three hours. The Fortran stage of the latter took
two minutes in 300 MB.

That asymmetry is worth stating plainly, because it inverts
the obvious reading of the storage formula above. A request
can fit in memory comfortably and still be impractical, and
the user who chose it will watch a job that appears to hang
long after the calculation itself has finished. Reducing it
is a question about the post-processor rather than about the
decomposition, so it is not settled here.

**Imago does not currently estimate either cost at input
parse time.** A request that cannot fit is discovered when
the allocation fails rather than when it is made, and a
request that cannot finish in reasonable time is discovered
by waiting for it. Choosing an affordable decomposition is
presently the user's responsibility. A general facility for
projecting the resource cost of a requested calculation
before running it belongs with the resource and cost
guidance of section 8 rather than being built once here for
one quantity.

### 11.5 Relation to IBZ correctness

Which cells need an unfolding correction on a
symmetry-reduced k-point mesh follows from the grid
coordinates alone, and is stated with its proof in section
2.5. In summary: the type-grouped cells need nothing,
because every operation carries each atom onto an atom of
the same type and a type-level sum therefore maps onto
itself; the atom-grouped cells need the atom permutation
applied to both indices of the pair matrix.

Because the nlm column is not offered, **the partial optical
properties do not depend on the deferred D^l(R)
representation matrices at all.** Every offered cell is
correctable with the atom permutation alone. This is not
true of the partial DOS, whose nlm mode still waits on them.

That the type-grouped cells need no correction is a
statement about arithmetic, and it holds whatever the types
happen to mean physically, because `buildAtomPerm` verifies
the closure at startup rather than inferring it (section
2.3). The exception is style code 0, where no symmetry maps
are built and so nothing is verified.

### 11.6 What a type-grouped partial means

Choosing a grouping is not only a cost decision, because
what a type-grouped partial *is* varies with the system.

In a crystal it is what it appears to be: a sum over
symmetry-equivalent atoms, which are physically
indistinguishable, so nothing is lost by summing them.

In an amorphous cell a type is a bin of locally similar
environments carrying no symmetry content, so a type-grouped
partial is an average over a population of genuinely
different sites. That may be exactly what is wanted -- it is
the spectroscopic analogue of asking what a *kind* of
environment contributes -- but it is an average over
inequivalent things, not a redundant sum over equivalent
ones, and the spread within the bin is not recoverable from
the output.

In a point defect supercell the trap is sharper. Types are
assigned from the pre-defect symmetry, so the atoms
neighbouring the defect usually carry the same type as
chemically identical atoms far from it. A type-grouped
decomposition then averages the perturbed neighbourhood into
the unperturbed bulk, which dilutes the defect signature by
roughly the ratio of the supercell size to the neighbourhood
size -- and the larger the supercell, the more thoroughly it
is diluted. **A defect study almost always wants an
atom-grouped cell**, and wants it for a reason that has
nothing to do with symmetry: the decomposition must be able
to separate atoms that the type assignment deliberately does
not.

---

