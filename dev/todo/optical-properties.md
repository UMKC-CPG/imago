## OPTICAL PROPERTIES (imported OLCAO code)

Items in this section sit outside the document chain.  The
optical properties code (`optc.F90`, `optcPrint.F90`,
`imagoKKc.f90`, `processPOPTC.py`) came across from OLCAO and
has never had a DESIGN or PSEUDOCODE section written above it.
Bringing it into the chain is itself a future task; until then
these entries record what is known to be open so the knowledge
is not carried only in conversation.

- [x] O1. Settle the Kramers-Kronig prefactor in
  `imagoKKc.f90`.  RESOLVED 2026-08-04 by inspection, with no
  measurement needed: **the prefactor is correct.**  No code
  changed; the two factors it multiplies together are now
  documented where it is assigned and where it is used.

  `kramersKronig` sets `multFactor = 2.0/3.0/pi` and applies
  it to each Cartesian component of eps1 separately, while
  `averageFunctions` divides the three components by 3 again
  to form `totalEps1`.  Read as a single number that is a
  factor of three applied twice.  It is not a single number.

  **The `1/3` is Simpson's third, not a directional average.**
  The quadrature multiplies by `fineEnergyDiff`, which
  `getFineEnergyDiff` computes as the mean fine-grid spacing
  -- the bare `h`, not `h/3`.  Composite Simpson needs `h/3`,
  so the missing third is carried in `multFactor` alongside
  the `2/pi` that is the actual Kramers-Kronig prefactor.
  Each component therefore receives `2/pi` exactly once, and
  the only average over x, y and z is the one in
  `averageFunctions`.  The historical agreement of computed
  eps1(0) with measured refractive indices is not a
  coincidence in need of explanation; it is what a correct
  calculation produces.

  Also settled while reading, since it is the other unlabelled
  constant in the same expression: the trailing `pOptcFactor`
  is the additive 1 of `eps1 = 1 + (2/pi)*Int[...]`.  For a
  total run it is literally 1.  For a partial run `optc.F90`
  writes each pair a share, `partialsIndex(j)*partialsIndex(k)
  / valeDimIndex**2`, which sums over all pairs to exactly 1
  -- so a complete set of partials carries the constant once
  between them rather than once each.  `partialsIndex` is
  `real`, so this is real division and not the integer
  division it resembles.

  What this does NOT settle is whether the quadrature that
  the `1/3` belongs to is itself right; see O6.

- [ ] O2. Apply IBZ atom-permutation unfolding to the
  atom-resolved POPTC detail codes.  DESIGN 2.5 already
  settled the governing rule for PDOS, and it carries over to
  POPTC once each detail code is matched to its PDOS analogue.

  **Specified in PSEUDOCODE 7a**, which carries the detail
  code table, the correction itself, the proof that the
  component-summed pair matrix transforms by pure index
  permutation, the guards, and the cost.  Code against that
  section, not against the notes below; what follows is the
  reasoning that produced it and the state of the task.

  **State.** The isotropic half is CODED, in
  `computePOPTCPairs` immediately after the transition double
  loop, and VERIFIED live on 2026-08-05.  The style code 0
  warning in `kpoints.f90` now names partial optical
  properties among the decompositions it covers.  The entry
  stays open for the per-axis half, which O3 governs.

  **The verification, and why it is believable.**  Cubic
  KNbO3 (Pm-3m, 5 atoms), whose three oxygens are one type on
  the 3c site -- symmetry equivalent, so their isotropic
  spectra must match, but each on a different Cartesian axis,
  so the cubic operations permute them non-trivially.  K and
  Nb are alone in their types and act as controls.  Two runs
  of a 4x4x4 shifted mesh differing in one thing only: the
  post-SCF k-points folded to 4 points against the same mesh
  left whole at 64.  The unfolded reference was produced by
  trimming the operation list in `kp-pscf.dat` to the
  identity, which leaves the fold nothing to fold with and
  keeps both runs on the same code path.  Both took the same
  4-point SCF; the potential is expanded per type, so the
  three oxygens share one by construction and no potential
  asymmetry can leak into the comparison.  Job directory
  `jobs/knbo3/o2_poptc_unfold` (gitignored), 83 and 86
  seconds.

  Isotropic eps2, worst relative disagreement over all 25
  atom pairs: 1.2e-8, which is the print precision of the
  `.raw` files -- agreement to the last written digit.

  Three findings make that a pass rather than a coincidence:

  1. **The comparison is demonstrably sensitive.**  The
     per-axis columns of the same files, read by the same
     parser, disagree by 1.08, 1.29 and 1.45 relative.  Those
     columns are the ones the correction deliberately does
     not repair, so a comparison that could not see a
     difference would have shown agreement there too.
  2. **The averaging did real work.**  In the reduced run the
     three oxygens agree to 5.8e-17 -- exactly, because they
     were averaged over their orbit.  In the full run they
     agree only to 5.8e-10, the roundoff of summing 64
     independent k-points.  Had the raw IBZ decomposition
     already been permutation-symmetric, the correction would
     have been a no-op and the reduced oxygens would agree at
     the raw data's own level, not at machine epsilon.
  3. **The totals did not move**, as predicted, so the sum
     rule confirmed nothing -- which is the point.

  **The A/B control, run 2026-08-05.**  The same reduced mesh
  through a binary with the block disabled by a leading
  `.false.` on its guard, inputs byte-identical to the
  corrected run so the binary was the only variable
  (`reduced_nofix`).  Without the correction the worst
  relative disagreement against the full mesh is **1.78**,
  against 1.2e-8 with it -- eight orders of magnitude, not a
  refinement.  The three oxygens, which must be identical,
  spread by 1.02 relative.

  The control validates itself, which is the part worth
  keeping.  Every atom pair that does NOT involve oxygen is
  unchanged to the last digit by the correction: K-K sits at
  1.22e-8 in both tables, K-Nb at 1.86e-12, Nb-K at 2.41e-37,
  Nb-Nb at 1.09e-37.  K and Nb are alone in their types and
  every operation maps them to themselves, so the permutation
  is the identity for them and the block must be a no-op --
  and it is, exactly.  Every pair involving an oxygen, the
  only orbit of size greater than one, is wrong by 35 to 178
  percent without it.  A correction that fired indiscriminately
  would have moved the K and Nb pairs too.

  Afterwards the source was restored, rebuilt and reinstalled,
  and the reduced run repeated on the restored install: its
  output file is byte-identical to the original corrected run,
  so the installed binary is confirmed back to the committed
  source rather than merely assumed to be.

  Incidental, found while setting this up and worth its own
  fix: the user-facing POPTC legend disagrees with the code
  on detail code 4.  `makeinput.py` writes
  `0N;1t;2a;3enl;4enlm` into every `imago.dat` and
  `makeinputrc.py` carries `0=NONE,1=elem,2=a tot,3=e nl,4=e
  nlm`, both of which read as though code 4 were element or
  type resolved.  It is atom resolved: `pOptcIndex(vdi) =
  vdi` makes every basis function its own partial, and
  `printSpectrumPOPTC` walks `numAtomSites`.  The labels also
  hide the alternation that matters here -- type, atom,
  type+nl, atom+nlm -- which is why it is codes 2 and 4 that
  need the permutation rather than 3 and 4.  This is O5's
  finding surviving in the strings a user actually reads;
  O5 corrected only the comments inside the Fortran.

  Scope is isotropic now, per-axis blocked behind O3.  The
  atom permutation makes the per-atom-pair isotropic column
  correct; the per-axis columns need the Cartesian rotation,
  which is O3's.  O2 stays open with that half deferred.

  The decisive property is that a sum taken over all atoms of
  a type is invariant under the operations used for IBZ
  reduction, while anything resolving individual atoms is not.
  Note carefully that this does *not* follow from type meaning
  "symmetry equivalent", because in Imago it often does not:
  in an amorphous cell a type is a bin of locally similar
  environments with no symmetry content at all, and in a point
  defect supercell types are deliberately assigned from the
  *pre-defect* symmetry to keep the cost down even though the
  defect has destroyed that symmetry.  DESIGN 2.3 once stated
  the rule as though species implied equivalence; that has
  since been corrected there, and 2.3 now carries the full
  argument including which direction of mis-typing is caught.

  What actually guarantees the invariance is a runtime check.
  `buildAtomPerm` in `atomicSites.f90` requires every point
  operation to carry each atom onto an atom carrying the same
  `atomTypeAssn`, and stops with a fatal error if no such
  partner exists.  So whatever the types happen to mean, the
  operations Imago actually reduces by are guaranteed to
  permute atoms within a type -- which is exactly the closure
  property a type-level sum needs.  The two awkward cases both
  land safely for this reason rather than by assumption: an
  amorphous cell carries no operations to reduce by (P1, so
  the permutation is the identity), and a defect supercell
  typed from the original symmetry is *coarser* than the true
  orbits of the reduced group, which is the safe direction --
  a union of orbits is still closed.  Typing *finer* than the
  orbits is the unsafe direction, and that is the case
  `buildAtomPerm` aborts on.

  The gap is style code 0.  With an explicit k-point list
  Imago cannot build the symmetry maps, so neither the
  unfolding nor the `buildAtomPerm` consistency check runs --
  only the warning noted in DESIGN.  A hand-supplied reduced
  k-point list for a defect supercell is therefore the one
  configuration where a wrong type-level decomposition can
  pass silently.  Worth restating in the O2 write-up.

  Mapping the four detail codes onto the rule.  **These are
  the numbers as `optc.F90` implements them today, which
  DESIGN 11.3 supersedes** -- codes 2 and 3 exchange places
  there and code 4 becomes a different cell entirely.  O7 is
  the entry that closes that gap; for the offered set and the
  numbering to write new work against, read DESIGN 11.3 and
  not this table.  It is kept because it is what the code
  under discussion here actually does.

  ```
  code  grouping        PDOS analogue   needs
  ------------------------------------------------------
  1     type            mode 0          nothing extra
  3     type + QN_nl    mode 0          nothing extra
  2     atom            mode 1          atomPerm/invAtomPerm
  4     atom + QN_nlm   mode 3          D^l(R); deferred
  ```

  So codes 1 and 3 are already correct on a symmetry-reduced
  mesh and need no work.  Code 2 needs the same treatment bond
  order and Q* received in Phase F.  Code 4 was blocked behind
  the same deferred D^l(R) representation matrices that block
  PDOS mode 3, and was in any case unaffordable (see the
  scaling note below) -- which is why DESIGN 11.2 has since
  withdrawn that cell rather than leaving it deferred.  With
  it gone, no offered POPTC decomposition depends on D^l(R) at
  all, so after O3 the partial optical properties have nothing
  outstanding against a reduced mesh.

  Code 3 is grouped by *type*, not by atom, and every comment
  that said otherwise has been corrected (see O5).  Three
  independent places agree on the reading: `pOptcIndex` is
  built from `cumulNumPartials(currentType)`, the partial count
  is `cumulNumPartials(numAtomTypes + 1)`, and
  `printSpectrumPOPTC` walks `numAtomTypes` and writes a
  `TYPE_1`/`TYPE_2` header.  Only the labels were wrong.  The
  wrong reading would have put code 3 in the unsafe column and
  bought it an unfolding correction it does not need.

  Two things make POPTC harder than PDOS, neither of which
  needs new infrastructure:

  1. The decomposed quantity carries *two* group indices (an
     initial-state group and a final-state group), so an
     operation permutes both at once -- the pair matrix is
     conjugated by the permutation rather than re-indexed
     along a single axis:
       M(a,b) at k_full = M(invAtomPerm(R,a), invAtomPerm(R,b))
                          at k_IBZ
     The existing `invAtomPerm` table supplies this; it is
     simply applied twice.
  2. **The partials-sum-to-total identity cannot be used to
     check this.**  That identity (`optc.F90`, the
     `Re*ReSum + Im*ImSum` construction) holds under *any*
     permutation of the two indices, because permuting the
     summands does not change their sum.  It is exactly blind
     to a missing or wrong unfolding, so a passing sum rule
     proves nothing here.  Check instead against a structure
     with symmetry-equivalent-but-inequivalently-oriented
     atoms, comparing a full-mesh run against an IBZ-reduced
     run of the same system; those must agree per atom.

  Do this after O1 and after the `optc.F90` correctness fixes
  have landed, so the baseline being compared against is
  trustworthy.

- [x] O7. Settle the POPTC decomposition set and numbering on
  DESIGN 11.  DONE 2026-08-06.  The scheme was specified first;
  this entry was the work of making the code match it, and all
  four steps below have landed.  Verified live on KNbO3: every
  offered cell was run, and the renumbering was shown to move no
  numbers.  See "How this was verified" at the end of the entry.

  DESIGN 11 defines the offered set as a two by two grid,
  grouping (type, atom) against resolution (total, nl),
  numbered with grouping as the major key:

  ```
  0 = none      1 = type,total    2 = type,nl
                3 = atom,total    4 = atom,nl
  ```

  Relative to what `optc.F90` implements today, cell by cell:

  ```
  cell            code now   code after
  ---------------------------------------------
  (type, total)      1          1     unchanged
  (atom, total)      2          3     renumbered
  (type, nl)         3          2     renumbered
  (atom, nlm)        4          --    withdrawn
  (atom, nl)        --          4     new code
  ```

  So codes 2 and 3 exchange numbers, code 4 is withdrawn and
  its number reused for a cell that does not exist yet in any
  form.  Renumbering is safe because POPTC is new enough that
  no stored input file or script outside this repository
  carries a detail code.

  Note the reuse of 4 is the one hazard in the change: an old
  input file naming code 4 would be silently reinterpreted
  from an unaffordable request into an expensive but runnable
  one, rather than failing.  That is acceptable only because
  no such file exists outside this repository; check that
  assumption still holds before starting.

  The withdrawal is worth stating in one place, since it looks
  like a loss and is not.  The nlm cell could not be run at
  any size that mattered -- the partial count is the whole
  valence dimension and the stored quantity is its square --
  and it was also the only POPTC cell that needed the deferred
  D^l(R) matrices.  Dropping it takes POPTC off that
  dependency entirely, so after O3 the partial optical
  properties are fully correct on a reduced mesh with nothing
  outstanding.

  The pieces, in chain order:
    1. **DONE** (`ff6c1f0`, extended by the 2026-08-05
       `/refine`).  PSEUDOCODE 7a's guard is now the
       threshold `>= 3`, and PSEUDOCODE 18 specifies the
       index construction for all four cells including the
       new one.  18.1 also names `segmentBase` and
       `slotsPerSegment` as outputs that outlive the routine,
       because 7a's `partialPerm` cannot be built without
       them.  Everything from step 2 down is untouched.
    2. **DONE**.  `optc.F90`: renumber the branches, add the
       `(atom, nl)` index construction, remove the nlm branch
       and the now-dead `QN_mLetter` tables in both `optc.F90`
       and `optcPrint.F90`.  The four per-code branches became
       the single parameterized walk of PSEUDOCODE 18.2, so the
       grid of DESIGN 11 is now visible in the code as two
       parameters rather than four blocks.  All four of the
       traps below were handled; each is recorded with what it
       became.  They are, as warned, silent wrong answers
       rather than compile errors:

       a. The star-average scratch slab is allocated
          `pairSlabSym(numAtomSites,numAtomSites)`.  It must
          become `sumNumPartials` squared, as PSEUDOCODE 7a
          says.  The two are equal only for the atom-total
          cell, which is the only corrected cell today; under
          the new code 4 the current bound is too small.
       b. The code-1 `partialsIndex` count is a run-length
          walk over `pOptcIndex` after the site loop.
          PSEUDOCODE 18.2 replaces it with an increment per
          assigned basis function, which drops the walk's
          unstated dependence on all atoms of a type being
          contiguous in the basis ordering.  Delete the walk;
          do not merely renumber the branch it sits in.
       c. `cumulNumPartials` is what PSEUDOCODE 18 calls
          `segmentBase`.  Rename it, and add the companion
          `slotsPerSegment`, so that the two levels can be
          read side by side.  Both must survive to wherever
          `partialPerm` is built.
       d. `partialPerm` itself does not exist yet in any
          form.  It is new work, not a rename of `atomPerm`;
          PSEUDOCODE 7a gives the build.  Built as specified,
          with one placement difference worth knowing: 7a notes
          the table could be built once per run, and it is
          instead rebuilt per call alongside the rest of the
          decomposition index, which is itself rebuilt per
          call.  Making this one table persistent would have
          been an odd asymmetry and would have needed a release
          site in `imago.F90`.  The cost is one entry per
          operation per partial.
    3. **DONE**.  `optcPrint.F90`: renumber the printing
       branches and their labels.  The branches are also
       reordered in the file to read 1, 2, 3, 4, since the
       whole point of the numbering is that a reader can see
       the threshold.  One thing this step turned up that the
       entry did not anticipate: the atom-grouped branch named
       only the element, so three oxygens all printed
       `ELEMENT_1_NAME O` and were distinguishable only by
       sequence number.  PSEUDOCODE 18.4 says an atom-grouped
       partial names its site, so the site number now goes into
       the existing name field (`o3`, and `o3_2p` for the nl
       resolved cell).  No header line was added, so the
       positional read in `processPOPTC.py` -- which takes the
       three lines following `ELEMENT_1_NAME` -- is unaffected.
    4. **DONE**.  Last, the user-facing legend, once it is only
       describing what exists.  Four places carry it, not the
       two that this entry originally listed, and all four
       disagreed with the code on the nlm cell:

       - `src/scripts/makeinput.py`, the string written into
         every `imago.dat` (`POPTC 0N;1t;2a;3enl;4enlm`).
       - `src/scripts/makeinputrc.py`, the comment on
         `detail_code_poptc`.
       - `src/imago/input.f90`, the declaration comment on
         `detailCodePOPTC`, which carries the same legend on
         the Fortran side.
       - `.imago/makeinputrc.py`, the installed resource
         control copy, which is what a live run actually
         reads.

       Note that changing `makeinput.py` requires a reinstall
       before generated inputs pick it up.

  **How this was verified**, 2026-08-06, in
  `jobs/knbo3/o7_poptc_renumber` (gitignored).  Inputs were
  regenerated from the same skeleton and the same `makeinput.py`
  arguments as the O2 runs, and checked byte-for-byte against
  them: every input file is identical except the one changed
  POPTC line.  The `full` run again takes its unfolded reference
  from an operation list trimmed to the identity.

  1. **The renumbering moves no numbers.**  The atom-total cell
     was run under its new number 3 and compared against the
     stored O2 run under its old number 2.  All nine `.raw`
     spectra and the KKC control file are byte-identical, on
     both the reduced and the full mesh -- 130026 data rows
     each.  This is the check that matters most, because a
     renumbering that quietly changed an index would otherwise
     look like a successful run.
  2. **The IBZ unfolding still holds under the new number.**
     `compare_poptc.py` reproduces the O2 result to every digit
     that entry recorded: worst relative disagreement over the
     25 atom pairs 1.22e-08, the per-axis sensitivity controls
     at 1.08, 1.29 and 1.45, and the oxygen orbit spread
     5.79e-17 reduced against 5.79e-10 full.
  3. **Every offered cell was run**, by `check_cells.py`.  Codes
     1, 2 and 4 give 10, 577 and 1297 units, which are 3, 24 and
     36 partials squared plus the total; their KKC factors sum
     to 1 to within the seven digit print precision; and their
     partials reconstruct the total.  The KKC sum is the direct
     test of the counting in trap (b) above, since it is one
     exactly when every basis function landed in one partial.
  4. **`partialPerm` is right, not just present.**  Under code 4
     the three symmetry-equivalent oxygens must carry identical
     spectra for each of their six QN_nl partials, and they
     agree to between 1e-38 and 5e-10 relative.  That is the
     code 4 analogue of the oxygen check that made the O2 result
     believable, and it is the only check here that would fail
     if the slot re-basing were wrong.  The partials involved
     peak at 0.002 to 0.5 percent of the total, so they are
     small but genuinely nonzero -- the agreement is not a
     zero-against-zero pass.

  **A cost finding, and it is not where DESIGN 11.4 looks.**  The
  Fortran stage of the code 4 run finished in about two minutes
  in 300 MB.  The job then spent an hour in post-processing and
  hit its wall clock limit.  `processPOPTC.py` invokes
  `makePDOS.py` and `imagoKKc` once per partial PAIR, and each
  `makePDOS.py` re-reads the whole raw file, which is itself
  quadratic in the partial count -- so the post-processing is
  quartic where the calculation is quadratic.  Code 2 took 56
  minutes for 576 pairs; code 4 needs about three hours for
  1296.  This is pre-existing and untouched by O7, but the new
  atom-nl cell is what makes it acute, and DESIGN 11.4 discusses
  storage only.  The code 4 verification above used the
  completed Fortran outputs recovered from scratch (`fort.250`
  is the eps2 raw file, `fort.209` the KKC control file), since
  the derived spectra come from `imagoKKc`, which O7 did not
  touch.  A full code 4 run with its post-processing has still
  never completed.  Worth folding into O8, which is the entry
  for projecting cost before a run starts.

- [ ] O8. Estimate the cost of a requested decomposition at
  input parse time and refuse what cannot fit.  Deferred
  deliberately on 2026-08-05 rather than built for POPTC
  alone.

  The immediate motivation is that POPTC stores a pair
  matrix, so its `(atom, nl)` cell grows as the square of the
  site count times the radial functions per site and reaches
  tens of gigabytes at a few tens of atoms (DESIGN 11.4).  A
  request that cannot fit is presently discovered when the
  allocation fails, not when it is made.

  **Storage is not the binding cost, though, which O7 found
  by running the cell.**  `processPOPTC.py` invokes
  `makePDOS.py` and `imagoKKc` once per partial PAIR, and
  each `makePDOS.py` re-reads the whole raw file, which is
  itself quadratic in the partial count -- so post-processing
  is quartic where the calculation is quadratic.  On the five
  atom KNbO3 cell the `(atom, nl)` Fortran stage took two
  minutes in 300 MB while its post-processing needs about
  three hours, and `(type, nl)` took 56 minutes.  So a
  parse-time projection that models only memory would pass
  exactly the requests that are in practice unrunnable.
  DESIGN 11.4 now records both costs.

  Note these are two different fixes wearing one entry.
  Projecting the cost is this task.  Making the
  post-processing not quartic is a separate change to
  `processPOPTC.py` -- one pass over the raw file that
  extracts every pair, rather than one pass per pair -- and
  it is worth doing whether or not the projection is built.

  It is shelved rather than done because the same question
  applies to the partial DOS, to the transition pair storage,
  and to the eigenvector matrices, and a facility built once
  for one quantity would have to be rebuilt.  It belongs with
  the resource and cost guidance of DESIGN 8, which already
  models run cost against problem size.  Until then the user
  is responsible for choosing an affordable decomposition,
  and DESIGN 11.4 says so.

- [ ] O9. Give the optical properties a LAT integration
  pathway alongside the existing Gaussian one.  **Specified
  in DESIGN 12**, written 2026-08-06; ARCHITECTURE's O_Optc
  entry and dependency subtree were updated with it.  Code
  against that section rather than against this entry.

  **Do this before O3.**  That is the whole reason the design
  section was written now rather than later.  O3 has to
  rotate the Cartesian components of the momentum operator,
  and PSEUDOCODE 7a already records that doing so means
  lifting the star average up to the complex matrix element.
  Under LAT the star average does not move, it disappears --
  the corner assembly visits full-mesh points directly, so
  there is nothing to redistribute -- and the rotation
  belongs at that same corner assembly.  Settling the
  integration question first means writing that code once
  instead of writing it, then rewriting it.  LAT does not
  SOLVE O3; the components mix under a point operation
  however the zone is integrated.  It decides only where the
  rotation goes.

  **No new input option.**  `kPointIntgCode` already exists,
  is already exposed as `-scfkpint` / `-pscfkpint` /
  `-kpint`, and is already honoured by `computeDOS`,
  `computeBond`, `valeCharge` and the SCF occupation path.
  The optical properties are simply the one consumer that
  ignores it.  Keeping it that way avoids an option-contract
  change and its reach into the cache key.

  The pieces, in chain order:
    1. **DONE.**  DESIGN 12 (this section) and the
       ARCHITECTURE entries above it.
    2. **DONE.**  PSEUDOCODE 19, which follows section 8's
       two-pass PDOS structure with the band-energy
       DIFFERENCE in place of the band energy and the squared
       matrix element in place of the Mulliken projection.
       The sort permutation is shown carrying the matrix
       element with it (DESIGN 12.4a) -- the mistake that
       yields a plausible wrong spectrum rather than an
       obviously broken one.

       Writing it turned up a structural requirement DESIGN
       12 had missed, and DESIGN 12.4 was corrected before
       the pseudocode was written against it.  The Gaussian
       path stores `transitionProb` under a pair index that
       `computePairs` has SORTED BY TRANSITION ENERGY, which
       discards the band identity; the pair count and band
       ranges also vary per k-point, since
       `firstOccupiedState` and its companions are
       dimensioned `(numKPoints, spin)`.  A tetrahedron needs
       the same band pair at all four corners, so the LAT
       path cannot reuse that array at all.  It needs a
       re-indexing pass producing `(component, i, j, kIBZ)`.
       That pass is new work, not a rename, and it is the
       largest single piece of this task.
    3. **DONE 2026-08-06.**  `optc.F90`: extract the
       `conjWaveMomSum` construction from `computePairs`
       into its own routine, and the same for the POPTC
       variant, so both pathways call it rather than
       duplicating the one calculation whose errors are
       hardest to see.  `buildConjWaveMomSum` and
       `buildConjWaveMomSumPOPTC`.

       Not quite a pure transcription, and the difference is
       worth recording.  The POPTC build walked sites, then
       states within a site, to arrive at each basis
       function, rewriting `numStatesAtom` as it went.  That
       nesting enumerates exactly `1..valeDim`, so it
       collapses to a direct walk and the rewrites are
       redundant with what the index construction already
       stored.  The undecomposed build WAS transcribed
       unchanged.

       Both routines negate the upper triangle of
       `valeValeMMGamma` in place on the Gamma build, so
       each may be called only once per READ of that matrix.
       The read is the unit, not the k-point: a Gamma build
       has only the zone-centre point, yet a spin-polarized
       run calls the routine twice, once per spin, and is
       correct because `computeTransitions` re-reads the
       momentum matrix at the top of every spin and k-point
       iteration.  What would break it is a caller that
       reads once and calls more than once -- a restored
       serial-XYZ path looping the three Cartesian
       components around one read would do exactly that, and
       would negate the triangle back with no symptom.  Noted
       at both routines, and a constraint the step 4 producer
       has to respect, since it is a new caller.

       **Verified by A/B against the pre-refactor binary.**
       Detail codes 1 and 3 reproduce the stored O7 runs
       byte for byte, all eleven output files each, which
       covers `computePOPTCPairs` and therefore the loop
       collapse above.  Nothing stored exercised
       `computePairs`, since every earlier run was a POPTC
       run, so detail code 0 was run twice against identical
       inputs -- once on each binary -- and its ten total
       spectrum files are byte identical.  Job directory
       `jobs/knbo3/o9_refactor` (gitignored).
    4. **DONE 2026-08-06.**  `optc.F90`: the band-pair
       producers of PSEUDOCODE 19.2.  `selectBandedPairs`
       fixes the union ranges and the pruning mask;
       `computeTransProbBanded` fills one k-point's slice of
       `(dim3, kIBZ, i, j, spin)`; and
       `computeTransProbPOPTCBanded` fills the decomposed
       store, which carries the partial pair ahead of all of
       that.  Both are dispatched from `computeTransitions`
       on `kPointIntgCode`, and
       `computeElectronPopulation_LAT` is now called from
       `subroutine optc`, because an optics-only run never
       enters `subroutine bond` where it was built.

       **A prerequisite refactor came with it.**  The
       decomposition index of PSEUDOCODE 18 was constructed
       inside `computePOPTCPairs`, once per k-point, and the
       tetrahedron store cannot be sized without the partial
       count it yields -- which is needed BEFORE the k-point
       loop starts.  So the construction moved out to
       `buildPOPTCIndex`, called once, with
       `cleanUpPOPTCIndex` releasing it after the loop: the
       routine that owns the loop owns the lifetime, rather
       than a producer inside it having to guess whether it
       is the last to run.  This also stopped rebuilding an
       invariant index at every k-point, and let
       `numStatesAtom` go, which step 3 had already left
       written but never read.  The KKC factor write moved
       with it and no longer needs its `currentKPoint == 1`
       test, since being written once is now a consequence
       of the caller rather than something a test arranges.

       The hoist was regression-tested on its own before the
       new producer was added, and again afterwards: detail
       codes 0, 1 and 3 are byte identical across all output
       files both times, the KKC control file included.

       **A guard was added and must be removed at step 5.**
       Selecting the tetrahedron pathway now stops the run
       with a message.  Until the accumulation exists the
       producer fills `transProbBanded` while the Gaussian
       accumulator still reads `transitionProb` and
       `transCounter`, which this producer deliberately does
       not fill -- so the run completed normally and wrote a
       spectrum that was identically zero.  That was measured,
       not predicted.  Silently returning zeros is the O4
       failure mode and is worse than failing, because zeros
       are indistinguishable from a material that does not
       absorb.  `computeDOS` refuses its own unsupported
       combination the same way.

       The verification scripts were hardened at the same
       time and for the same reason.  Both divided by a peak
       height, so a zero spectrum would have reported perfect
       agreement rather than no agreement:
       `compare_poptc.py` now exits if a total spectrum is
       zero and returns NaN rather than 0.0 for a dead pair,
       and `check_cells.py` fails on a zero total.  Both now
       print the peak and the count of dead pairs before
       quoting any agreement figure.  Re-run against the
       stored evidence: peaks 4.85e+01, zero dead pairs, so
       none of the earlier claims rested on empty data.

       Three things inside it: the band
       range must be the UNION over k-points, since a per-k
       range leaves holes at exactly the k-points a Fermi
       surface passes through; the transition-energy cutoff
       must NOT filter here, because a pair can fail at one
       corner and pass at three; and the pass must call
       `computeElectronPopulation_LAT` itself, because that
       array is built in `subroutine bond` and an
       optics-only run never enters `bond` at all.

       The index order is chosen against the loop that reads
       it and is not free to tidy -- see DESIGN 12.4 and the
       comment in PSEUDOCODE 19.2.
    5. **DONE 2026-08-06** (`70eea90`).  `optcPrint.F90` and
       `imago.F90`: the restructuring of DESIGN 12.2, plus
       both LAT accumulators.  `optcCond` and
       `optcCondPOPTC` are at module scope,
       `printOptcResults` split into `computeOptcSpectra`
       and `printOptcSpectra`, `subroutine optc` calls both
       where `subroutine dos` makes the same choice, and
       `getOptcCond` and its partner became
       `accumulateOptcCond` and `accumulateOptcCondPOPTC`
       with `_LAT` counterparts.  The LAT factor is built in
       `computeOptcSpectra`.  The energy loop is bounded by
       index range from the sorted corner differences, which
       PSEUDOCODE 19.2.2 requires rather than suggests.

       Two lifetime bugs were found by running it, both
       mine.  `pairIsWanted` was released by
       `computeTransitions` although the accumulation runs
       after that returns and reads it.  And
       `transitionProbPOPTC` was released on the detail code
       alone, which stopped being equivalent to "was it
       allocated" the moment a second pathway existed.  Both
       are now owned by `subroutine optc` and guarded on the
       allocation.
    6. **DONE 2026-08-06.**  The PSEUDOCODE 7a star-average
       block is guarded on `kPointIntgCode == 0`.  It stays
       for the Gaussian path, which still visits IBZ points
       and still needs it.

  **WHERE THIS STOPS, and what to pick up next.**  The total
  spectra work on the tetrahedron pathway end to end.  The
  DECOMPOSED tetrahedron combination is REFUSED by a guard in
  `computeOptcSpectra` until 2026-08-07, because it wrote a
  plausible spectrum whose per-atom partials disagreed by
  about 0.7 relative where symmetry-equivalent atoms must be
  identical, and plausible wrong numbers are worse than a
  refusal.  The guard is now removed, the defect below having
  been found and fixed.

  **The remaining defect: FOUND and FIXED 2026-08-07.**
  `accumulateOptcCondPOPTC_LAT` read a table that had already
  been released, so the corner permutation never happened at
  all.

  `partialPerm` is built in `buildPOPTCIndex` and released by
  `cleanUpPOPTCIndex`, which `computeTransitions` calls at
  its own end (`optc.F90:1005`).  The tetrahedron
  accumulation runs afterwards, from `computeOptcSpectra`.
  So by the time `optcPrint.F90:673` tests

  ```fortran
  if ((detailCodePOPTC >= 3) .and. (allocated(partialPerm)))
  ```

  the answer is false on every pass and control falls to the
  else branch, which deposits the matrix element with no
  permutation.  The Gaussian path is untouched because it
  applies the same table from inside `computePOPTCPairs`,
  during the k-point loop, while the table is still alive.

  This accounts for both measurements.  On the reduced mesh
  the permutation is what unfolds each corner, so skipping it
  wrecks the per-atom values: 0.68.  On the unreduced control
  there is only the identity operation, so nothing is lost
  and the number falls to 0.106 -- which is the C149 floor,
  reached by a route that never touched `partialPerm`.  The
  two numbers were never measuring the same thing.

  **The specification gap is identifiable, and it is the one
  CLAUDE.md warns about.**  PSEUDOCODE 19.4 says
  "`partialPerm` is built by section 18 and is unchanged".
  That names where the table comes from and never says who
  releases it or when.  The seam-inventory rule asks for all
  four -- where it comes from, who allocates it, who loads
  it, and WHEN -- and the one item left out is the one that
  broke.  Repair 19.2.1's inventory to carry the lifetime
  before touching the code.

  **The fix, as applied.**  The whole `cleanUpPOPTCIndex` call
  moved out of `computeTransitions` and into `subroutine optc`
  after `printOptcSpectra`, following the precedent step 5 set
  for `pairIsWanted`: the lifetime belongs to the routine that
  owns the phase, not to the loop that filled the array.  The
  refusal guard in `computeOptcSpectra` came out with it.

  **Measured 2026-08-07, both runs from one binary.**  The
  earlier reference runs were made at 16:41 and 16:48 on
  Aug 6, an hour BEFORE step 5 was committed at 17:42, so they
  came from a work-in-progress build and are not a control for
  anything built later.  Re-measured against a control run
  today (`jobs/knbo3/o9_lifetime`, gitignored):

  ```
  oxygen orbit spread within a run, three equivalent atoms
    reduced mesh, before          6.80e-01
    reduced mesh, after           6.50e-02
    unreduced control, today      8.10e-02
  reduced against unreduced, worst atom pair
                                  5.76e-01
    total spectrum                8.91e-03
  ```

  The permutation now runs, and the reduced run's asymmetry is
  no longer eight times the unreduced floor but slightly BELOW
  it.  Below is the expected direction, not a surprise: the
  reduced run reconstructs 64 corners from 4 by symmetry,
  which star-averages, and star-averaging is exactly the
  symmetrization C149 remedy 2 describes.

  **The target this entry used to state is not reachable, and
  that is C149's doing.**  It asked for the reduced run to
  reproduce the unreduced one.  Those are the SAME quadrature
  only when the decomposition is point-group invariant, which
  C149 established it is not: the star members carry genuinely
  different tetrahedron weights, so reconstructing them by
  symmetry is a different calculation from visiting them.  The
  5.76e-01 residual is of the same order as the asymmetry
  itself and is consistent with that reading.  **So the
  definitive test of the permutation has to wait for C149's
  four-diagonal decomposition, after which the two runs should
  agree exactly, and the comparison becomes worth running.**

  **The total spectrum agrees, and the 8.91e-03 figure was
  measuring the wrong thing.**  That number is a worst case
  over every energy point, and looking at eps2 -- which is
  what Imago writes, rather than ELF or eps1, which are
  post-processed from it -- shows where it lives:

  ```
  totalEps2 peak       reduced   4.653716e+01 at 4.55 eV
                       unreduced 4.653707e+01 at 4.55 eV
                       agreement 2e-06
  integral over the whole spectrum       agreement 1.95e-05
  worst single energy point, at 36.21 eV          5.6e-02
  ```

  The worst point is a van Hove spike a hundred times its own
  neighbours, at 36 eV, far above anything optical.  The
  tetrahedron method produces genuine discontinuities there,
  so an eigenvalue difference of 1e-8 between a k-point read
  from its IBZ representative and one diagonalised directly
  moves finite weight across a bin edge.  Nothing is lost: the
  integrated oscillator strength matches to 2e-05.  This is a
  property of sharp features under tetrahedron integration,
  not a defect, and the earlier suspicion of band connectivity
  at degeneracies is not needed to explain it.

  Evidence.  `jobs/knbo3/o9_lifetime` (gitignored) holds
  today's controlled pair plus two cross-checks that separate
  the fix from the change of binary.  `jobs/knbo3/o9_step5`
  holds the earlier work: `g0`/`g1`/`g3` the Gaussian
  regression, `lat0`/`lat3` the tetrahedron runs, `lat3_full`
  the old unreduced control, `lat0_g`/`lat3_g` the guard
  checks.  Treat everything in `o9_step5` as pre-step-5-commit.

  **Gaussian regression: RUN and CLEAN 2026-08-07**
  (`jobs/knbo3/o9_gauss_regress`).  All three detail codes, on
  eps2, compared where the spectrum exceeds one percent of its
  peak:

  ```
  totalEps2 peak, baseline and today   4.846996e+01 at 3.09 eV
  largest difference above the 1% floor          1.0000e-06
  ```

  Identical to every printed digit at the peak, and the
  largest difference anywhere worth reading is one unit in the
  last printed digit of a number of order fifty.  The Gaussian
  pathway did not move.

  **Two traps this regression walked into, both worth
  remembering.**  A whole-file `cmp` reports "differs" for all
  three cases, because a broadened spectrum runs over forty
  orders of magnitude and its far tail is exp(-large), where a
  negligible shift swings the value by a large FRACTION of a
  number that is a billionth of the peak.  Compare where the
  spectrum is large, or the answer is noise.  And compare
  eps2: ELF, eps1, the absorption and the refractive index are
  all derived from it by post-processing, so a disagreement
  seen in them has been through a Kramers-Kronig transform
  first and is not evidence about the calculation.  The
  helper that does this correctly is
  `jobs/knbo3/o9_gauss_regress/peak_compare.py`.

  **Scope: gapped systems first.**  DESIGN 12.4(c) is the
  reason.  Occupied versus unoccupied is a property of a
  CORNER, not of a tetrahedron, so near a Fermi surface the
  transition pair is not well defined across the tetrahedron
  and the contribution needs an `f_i (1 - f_j)` corner
  weighting.  That is sketched in the design, not specified.
  Implement and validate a gapped system, then take metals as
  a separate increment.

  **Two things to test directly rather than assume.**  The
  degenerate-corner guards, because parallel bands make the
  energy difference flat by construction and parallel bands
  are exactly what produce the sharp structure optical
  spectra are computed to show -- so the degenerate branch is
  the physically interesting case here rather than a rare
  edge (DESIGN 12.4d).  And whether `imagoKKc` is indifferent
  to how eps2 was integrated; it should be, but its
  quadrature already has known faults near sharp features
  (O6), which is where LAT output differs most from Gaussian.

  **Validation target.**  A gapped cubic system where the two
  pathways must agree in the converged limit, run against the
  same mesh ladder.  Hold the MEANING of `sigmaOPTC` fixed
  rather than its value: DESIGN 12.5 explains that the
  parameter does two jobs under Gaussian broadening and only
  one under LAT, so equal sigma is not equal comparison.  A
  disagreement that persists with mesh density is the
  informative outcome.

- [x] O3. Decide whether the x, y, and z resolved columns of
  the optical output are meaningful on a symmetry-reduced
  k-point mesh.  This is independent of POPTC and affects the
  *total* spectra that Imago already produces.

  **DONE 2026-08-08.**  DESIGN 13, PSEUDOCODE 21, then code
  across both integration pathways and both the total and
  decomposed stores.  The producers now keep the COMPLEX
  matrix element and the occupancy weight beside it, the
  tetrahedron deposit rotates at the corner fetch, and the
  Gaussian deposit contracts against a star average of the
  rotation products built once per irreducible k-point.
  Measured on cubic KNbO3, the reduced run's three columns
  went from 52.13 / 63.81 / 23.67 to 46.551 / 46.530 /
  46.530 against an unreduced target of 46.543 / 46.536 /
  46.533, while the isotropic column did not move by a
  single bit.  For the partials, the three symmetry
  equivalent oxygens now each carry their small value on
  their OWN axis and are permutations of one another; before,
  all three put it on z and two were indistinguishable.
  Direction codes 0 and 1 are supported end to end; code 2
  is refused pending O11.
  **Sequencing: do O9 first** -- under a LAT integration
  pathway the fix below lands at tetrahedron corner assembly
  rather than in the star-average block, so settling that
  first means writing this once.  See O9 and DESIGN 12.6.
  The momentum operator is a vector: under a point group
  operation its Cartesian components mix, P_i(Rk) = sum_j
  R_ij P_j(k).  `getOptcCond` accumulates
  `transitionProb(:,j,i,h) * kPointFactor(i)` over the IBZ
  points only, so every member of a k-point's star is credited
  with the *representative's* orientation, scaled by the star
  multiplicity carried in `kPointWeight`, with no rotation of
  the components.
  The isotropic average is safe: summing x, y and z is a trace
  and is invariant under the rotation, so the "total" column
  that `printSpectrum` and `printSpectrumPOPTC` write (the
  sum over the three components divided by three) is correct.
  The three individual columns are not, unless the mesh was
  never reduced.

  **Measured directly 2026-08-07, with a control that settles
  it.**  The O9 pair in `jobs/knbo3/o9_lifetime` runs the same
  cubic KNbO3 cell twice, reduced and unreduced, so the second
  needs no unfolding at all and shows what the answer should
  be.  Peak of eps2, by column:

  ```
                        x        y        z      isotropic
  unreduced, 64 k-pts  46.562   46.564   46.485    46.537
  reduced,    4 k-pts  52.131   63.807   65.294    46.537
  ```

  The unreduced run comes out isotropic on its own, to four
  figures, exactly as a cubic crystal demands.  The reduced
  run's three columns disagree with each other by up to 25
  percent while its isotropic column matches the unreduced one
  to 2e-06.  That is this defect, measured rather than argued,
  and it also shows the damage is confined to the per-axis
  columns and does not leak into the total.  Note the earlier
  wording said the columns were safe on a cubic crystal; that
  is wrong, and cubic is where it is easiest to see, because
  the three columns must be equal and visibly are not.

  **This is the same missing machinery as the PDOS mode 3
  restriction, and saying so changes what should be built.**
  DESIGN 1.4 refuses `detailCodePDOS == 3` (per atom, per
  QN_nlm) on the tetrahedron path because it "requires D^l(R)
  rotation matrices".  The three Cartesian components of a
  vector ARE the l = 1 representation, so the optical columns
  are the l = 1 instance of exactly that gap.  The unfolding
  built in Phase F handles the SITE index and nothing handles
  the component index; both entries are the second half of one
  piece of work -- apply the rotation representation to the
  non-site indices during unfolding -- and l = 1 is its cheap
  end, since D^1 is just R itself.  Design them together.

  **What is missing in the code, concretely.**  The rotations
  exist only in FRACTIONAL abc form: `convAbcPointOps` as read
  from the kpoint file, and `abcRealPointOps` conjugated into
  the loaded direct basis by `computeRealPointOps` (DESIGN
  2.7).  There is no Cartesian form anywhere in `src/`.
  Rotating a momentum vector needs R in Cartesian form,
  `L R_abc L^-1` with the real lattice vectors as columns
  (`O_Lattice`'s `realVectors`, whose columns are the
  vectors) -- the same conjugation `computeRealPointOps`
  already performs, into one more basis.

  **That last sentence used to end "so the work is one new
  array plus applying it to the three-component slab at
  deposit time".  That is wrong, and here is why.**  Found
  2026-08-07 by reading `computePairs` rather than reasoning
  about it.  The squared modulus is formed the instant the
  matrix element exists (`optc.F90:1399`):

  ```fortran
  valeValeXMom(k) = sum(valeVale(:,i,1) &
        & * conjWaveMomSum(:,finalStateIndex,k))
  transitionProbTemp(k,transPairCount) = ( &
        & real(valeValeXMom(k),double)**2 &
        & + aimag(valeValeXMom(k))**2) &
        & * initStateFactor*finStateFactor
  ```

  **A squared modulus cannot be rotated.**  Under an operation
  R the components mix as M'^c = sum_d R_cd M^d, so

  ```
  |M'^c|^2 = sum_{d,e} R_cd R_ce M^d conjg(M^e)
  ```

  which needs the OFF-DIAGONAL products.  The code keeps only
  the three diagonal entries of a rank-two tensor, so by the
  time anything could rotate, the information required has
  been discarded.  Building the Cartesian rotations is still
  necessary; it is nowhere near sufficient.

  **DECIDED 2026-08-07: keep the complex matrix element.**
  Store M^c as three complex numbers rather than three squared
  moduli, rotate at the deposit, and square there.  Correct
  for every crystal system and both integration pathways.
  Costs 2x memory on the transition stores, including
  `transProbPOPTCBanded`, already the largest array in the
  calculation, and touches both producers.

  **What is computable today, and what is not.**  Exactly one
  combination survives the error: the SUM of the three
  directional spectra, because rotating a vector never changes
  the sum of the squares of its components.  Everything else
  in the directional breakdown is a redistribution error.  So:

  - The isotropic column is ALWAYS correct, on any mesh, for
    any crystal.  That is why this has survived unnoticed --
    it is the column nearly everyone reads.
  - A cubic crystal is fully recoverable, and not by any
    clever averaging.  Symmetry forces the three directions
    equal, so there is one unknown and the reliable sum
    already gives it.  "Averaging the three columns over the
    point group" there amounts to printing the isotropic value
    three times.
  - Nothing else is recoverable.  Tetragonal, hexagonal and
    trigonal crystals have two independent directional values;
    orthorhombic has three.  One trustworthy number cannot
    determine two or three.

  **Orthorhombic is the trap.**  Its operations carry each axis
  onto plus or minus ITSELF and never onto another axis, so
  averaging over the point group changes nothing at all,
  leaves the three columns exactly as wrong as they were, and
  gives no sign that it did nothing.  Do not offer group
  averaging as a partial remedy for this defect; it is a no-op
  precisely where it would be most tempting.

  **The workaround that works today** is to not reduce the
  mesh: with every k-point computed directly there is no
  unfolding and nothing to rotate.  That is what produced the
  clean 48.47 / 48.47 / 48.47 measured on cubic KNbO3.  Worth
  knowing before judging urgency: symmetry reduction saves
  most in cubic crystals, where directional spectra carry no
  information beyond the isotropic one, and least in
  low-symmetry crystals, where they are physically
  interesting.  A monoclinic cell reduces by about four.  So
  the workaround is cheapest exactly where it is needed.

  **One consequence is a gain, not a cost.**  Imago computes
  three numbers per transition, the diagonal directions.  A
  dielectric response is a three-by-three tensor whose
  off-diagonal parts are physically real for monoclinic and
  triclinic crystals and are not computed at all today.
  Keeping the complex matrix elements makes them available
  from the same quantities, so this is the only route that
  lets Imago express something it currently cannot.

  **Chain state: DESIGN 13 and PSEUDOCODE 21 WRITTEN
  2026-08-07.**  O3 sits in this section, which is outside the
  document chain, so the work started at DESIGN.  Those two
  sections now carry the whole argument and this entry should
  not be treated as the specification.  Code is next, and
  nothing under `src/` should be touched without reading
  PSEUDOCODE 21 first -- particularly 21.5, which is where
  the Gaussian pathway differs from every intuition built on
  the tetrahedron one.

  Three things DESIGN 13 settles that are not obvious from
  the above:

  - **The Cartesian axis is independent of the atom
    decomposition**, and the output makes that easy to miss.
    Every unit of a partial file, the undecomposed one and
    all 25 atom pairs alike, carries `COL_LABELS 4` and
    `TOTAL x y z`.  "TOTAL" there means direction-AVERAGED,
    not undecomposed.  The defect costs the x, y and z
    columns of every unit and none of the isotropic ones --
    including the partials', which needs its own orthogonality
    argument because a partial stores a cross-term rather than
    a modulus.
  - **Anything directional costs the same to store.**  One
    real for isotropic only, three complex for the diagonal,
    and three complex for the full tensor.  So the storage
    decision is binary and the diagonal-versus-tensor choice
    costs only accumulation time and output width.  An
    isotropic-only mode is a THIRD of today's storage, not a
    compromise.
  - **The Gaussian totals pathway has no star loop to put a
    rotation in.**  It accumulates over irreducible points
    with the multiplicity carried in `kPointWeight`.  DESIGN
    13.5 precomputes a star-summed rotation per irreducible
    k-point instead of adding the loop, which keeps that
    pathway's cost where it is.

  **Decided with the user 2026-08-07.**  Three direction
  levels (isotropic / diagonal / full symmetric tensor),
  controlled from `OPTC_INPUT_DATA` beside `detailCodePOPTC`
  as a third axis on section 11's grid, with SEPARATE fields
  for the totals and the partials -- because
  `transProbPOPTCBanded` grows as the square of the atom count
  and is already the binding array, while the undecomposed
  store is small.

  Design the eventual generalization together with the PDOS
  mode 3 restriction of DESIGN 1.4: the Cartesian components
  are the l = 1 case of the same missing machinery.

  Note also that DESIGN 2.6 names `xyzPointOps` and
  `xyzFracTrans` among the arrays the SYBD branch skips
  allocating.  Neither identifier exists in the source.  Fix
  that prose when this section is written.
  Decide between rotating the components during accumulation
  and documenting the per-axis columns as valid only for
  unreduced meshes.  Until then treat anisotropic per-axis
  eps2, conductivity, n, k, R and alpha as unverified.

- [ ] O4. Repair or remove the serial XYZ path.  `imago.py`
  exposes `serialxyz` as a user setting and passes it through
  to `serialXYZ` in `commandLine.f90`, but the branch it
  selects in `computeTransitions` is entirely commented out.
  A run with the flag set therefore computes no transitions
  at all, prints zero-valued spectra, and then fails in
  cleanup trying to deallocate a `transitionProbPOPTC` that
  was never allocated.  Either restore the branch (its intent
  was to do the three Cartesian components one at a time to
  reduce peak memory, which is directly relevant to the POPTC
  scaling problem) or remove the option so it cannot be
  selected.  Silently producing zeros is the worst of the
  three outcomes.

- [x] O5. Correctness fixes along the partial optical
  properties path.  DONE 2026-08-04.  These are the fixes O2
  waits on: until they land, a full-mesh run and a reduced
  run cannot be compared, because neither one is right.
  Recompiled clean.

  **The one that was silently wrong, not loudly wrong.**
  `finalStateIndex` indexes `conjWaveMomSum`, which is filled
  for *every* final state in the `firstFin` to `lastFin`
  range.  It was a counter incremented only on *accepted*
  pairs.  With thermal smearing a state can be both initial
  and final, and such a pair is skipped -- but its slot in
  `conjWaveMomSum` still exists, so from the first skip
  onward the counter read a different final state's momentum
  sum, for the rest of that initial state, with no symptom.
  It is now derived, `j - firstFin + 1`.  Both copies of the
  transition loop had it: `computePairs` and
  `computePOPTCPairs`.

  **Job IDs 106 and 107 were crossed.**  The `doOPTC` codes
  and the job ID number the last two optical properties in
  opposite order, so 106 (non-linear) was setting code 3
  (sigma(E)) and 107 the reverse.  Both SCF and PSCF.  The
  mapping is now correct and the crossover is commented at
  both sites, since it looks like a typo either way round.

  **Non-linear optical properties now stop rather than
  pretend.**  They have an input block (`NLOP_INPUT_DATA`)
  and a job ID that reaches `getEnergyStatistics`, but no
  routine anywhere computes them -- there is no counterpart
  to `computePairs` for the second-order response.  Falling
  through emitted whichever spectrum the surrounding code
  happened to produce, labelled as a non-linear result.

  Also: `maxPairs` is initialized before being built up with
  `max()`, so the result no longer depends on how a compiler
  pre-fills module storage; the detail-code-1 basis-function
  counting loop no longer forms the out-of-range subscript
  `pOptcIndex(0)` on its first iteration; `transitionProb` is
  released for partial runs too (it is allocated and used
  unconditionally, so the old branch leaked it whenever a
  decomposition was requested); and `valeValeXMom` is
  released alongside `conjWaveMomSum`, which it never was.

  **Two spellings that meant the post-processing simply did
  not run.**  `processPOPTC.py` invoked `makePDOS` and
  `imagoKkc`; the installed names are `makePDOS.py` and
  `imagoKKc`, so on a case-sensitive filesystem neither was
  ever found.  `imago.py` called `processPOPTC` (no suffix)
  and discarded its output, which is how the whole thing
  stayed hidden -- the total spectra still appeared and only
  the partial files quietly went missing.  It now calls
  `processPOPTC.py -s <channel>` and writes the result into
  the runtime log.  Every comment naming the executable has
  been normalized to `imagoKKc`.

  **One more Perl-to-Python port defect.**  `copy_data`
  stripped two leading columns from each `imagoKKc` output
  line.  The Perl original indexed from 2 because Perl's
  `split(/\s+/)` leaves an empty leading token on these
  Fortran-formatted lines and Python's does not, so the port
  was discarding the first real spectral column of every
  partial.  Now strips one.

  **Comment-only, but the point of O2:** code 3 was labelled
  "each QN_nl resolved atom" in four places in `optc.F90` and
  as "Decompose by atom and QN_nl" in `optcPrint.F90`, while
  the code groups by *type*.  Corrected, with the reason the
  distinction matters recorded at the index construction:
  a type-level sum is invariant under the operations used to
  reduce the k-point mesh and an atom-level one is not.

  **Three things noted and deliberately not changed**, each
  because touching it buys nothing and costs a re-verified
  build.  `cumulNumPartials` is never read for detail code 1,
  and the running sum built there adds `i` rather than 1 --
  inert, now commented as such rather than repaired, since
  what it *ought* to hold is undecided.  For code 3 the same
  array is allocated to `numAtomSites + 1` while only
  `numAtomTypes + 1` entries are used; harmless, since the
  site count is always the larger.  And the program unit
  inside `imagoKKc.f90` is still spelled `program imagoKkc`,
  which affects nothing (CMake's target name sets the
  executable name) but should be renamed the next time that
  file is opened for real work.

- [x] O6. Repair the integration in `kramersKronig`.  DONE
  2026-08-04.  Opened out of the O1 reading and closed the same
  day: deciding that the `1/3` in `multFactor` belongs to
  Simpson's rule means the sum it multiplies has to actually be
  a Simpson sum, and reading it closely to check that turned up
  five separate faults, two of them more serious than the one
  that prompted the look.  Line numbers below are as the file
  stood at commit `3bb73f2`, before the repair.

  **How this was measured, since none of it is visible in a
  single run.**  The routine integrates a straight-line
  interpolation of eps2 between the computed energy points, and
  that integral can be written in closed form, so the yardstick
  used here is an exact formula rather than a finer version of
  the same quadrature.  (An earlier attempt used a finer grid
  and was discarded: its own error near the pole was larger
  than the effects being measured, which made a refinement
  study read as though the code stopped converging.)  A Python
  copy of the routine, defect for defect, reproduces the
  compiled program to six figures, so each fault could be
  switched off on its own and its cost read directly.  The test
  spectrum is silicon-like: absorption beginning at a 1.1 eV
  gap, two peaks, 201 energy points to 30 eV.

  **Fault 1, the worst one: the last point of the range was
  evaluated at the wrong energy.**  Line 517 read
  `original_e=energy(length)` where every other point in the
  sum uses `energy(i)`, the energy the eps1 value is being
  computed for.  The consequence is not a small inaccuracy.
  That node sits exactly one fine step below the top of the
  range, so the difference in its denominator was always that
  one step, making the node evaluate to about
  `-eps2(top)/(2h)`.  The `h` in that expression then cancelled
  against the `h` the whole sum is multiplied by, leaving a
  constant `-eps2(top)/(3*pi)` subtracted from **every** eps1
  value.  Being independent of the grid, it was the one error
  that survived any amount of refinement -- refining to a grain
  of 320 left it untouched at 0.067.  Predicted -0.06366,
  measured -0.06386.  It vanishes only when the spectrum is
  carried far enough out that eps2 has decayed to nothing,
  which is why it has never been caught: a well-converged
  spectrum hides it completely, and a truncated one shifts by
  about 0.4 percent of eps1(0).

  **Fault 2: the first point of the range was read but never
  written.**  `makeFineGrainEnergy` sets `fine_energy(1)`
  exactly equal to `energy(1)`, and line 482 compared it
  against `energy(1)` as well, so the guard on line 483 asked
  whether zero exceeds 1e-5 and answered no on every pass of
  every iteration.  The assignment on line 484 therefore never
  executed -- yet line 535 read `integrand(:,1)` into the sum.
  That is a read of memory that was allocated and never
  written.  Confirmed by filling the array with -12345 before
  use, which moved eps1(0) from 16.954 to -22.276, matching the
  predicted shift.  It has been harmless in practice only
  because a fresh allocation usually hands back zeroed memory,
  and zero happens to be the right contribution for a material
  whose energy range starts below its gap.  For a metal the
  right value is not zero, though even there the term is worth
  only about 5e-5.  The danger was never the size of the error;
  it was that the answer depended on memory nobody had set.

  **Fault 3: the Simpson weights were the wrong way round.**
  Counting the first node as number one, Simpson's rule weights
  the even-numbered nodes by four and the odd-numbered interior
  ones by two.  The test on line 503 sent even-numbered nodes
  to `evenSum`, which line 535 multiplied by two, and odd ones
  to `oddSum`, which it multiplied by four.  Exactly doubling
  the error of the integration: measured largest error 0.193
  against 0.097 for the corrected weighting, on a spectrum with
  no truncation, and the same factor of two at every grid
  refinement tested.

  **Fault 4, recorded but NOT repaired: the number of nodes is
  even.**  Simpson's rule needs an odd number, so that the
  points pair up into complete spans.  The sum runs over
  `numValues - grain` nodes, which is `grain*(length-1)` and
  therefore even for the default grain of 10.  Repairing this
  means changing how the fine grid is built, not adjusting a
  weight, and it is why the corrected weighting still converges
  only in proportion to the step size rather than far faster as
  a correct Simpson rule would.  Left alone deliberately: the
  gain is accuracy the calculation does not currently need, and
  the change is to a data structure rather than an expression.

  **Fault 5: two accumulators computed and never read.**
  `totalSum` and `totalSumi` were built up on lines 473, 486,
  489, 510, 511, 521 and 524 and never used.  Deleted.

  **What the repair is worth, compiled program against the
  exact formula, on a spectrum truncated while eps2 is still
  0.60:** eps1(0) moves from 16.95412 to 17.01786 against an
  exact 17.01812, so its error falls from 0.064 to 0.00026.
  Across the spectrum the largest error falls from 0.258 to
  0.098 and the average error from -0.067 to -0.002.  Note what
  the remaining 0.098 is: it is the ordinary error of a
  step-size-limited rule near the pole, it shrinks with the
  grid, and it is no longer a constant bias.

  **This changes every optical spectrum Imago produces.**  The
  shift is largest for spectra cut off while absorption is
  still appreciable, and negligible for spectra carried out to
  where it has died away.  Anyone comparing new output against
  a previously published figure should expect a small upward
  move in eps1 and in everything derived from it.

  Unrelated but in the same expression, and cheap to fix
  whenever this is opened: `valeDimIndex**2` in the
  `POPTC_KKC_FACTOR` write in `optc.F90` is evaluated in
  default integer, so a valence basis above about 46000
  functions overflows it.  Remote, but silent if reached.

- [ ] O10. Settle whether the eigenvector readers can write
  past the end of `valeVale` on a spin-polarized run.
  **Observed while tracing the O9 seams, NOT verified either
  way, and the expectation on the day it was raised was that
  it does not happen.**  Recorded because the reasoning that
  makes it safe is not written anywhere, so the next reader
  has to re-derive it.

  What was seen.  Both readers write the spin index into the
  third dimension of the eigenvector array:
  `readDataSCF` at `secularEqn.F90:1143` and `readDataPSCF`
  at `1282` (and `1293` for Gamma) both target
  `valeVale(:,:numStates,h)`, with `h` running `1..spin`.
  Three callers allocate that array with a third extent of
  exactly ONE rather than `spin`:

    - `optc.F90:638` and `:645`, in `computeTransitions`
    - `bond.F90:154` and `:160`
    - `bond3C.F90:142` and `:148`

  Read literally, a run with `spin == 2` reaches `h = 2`
  against an extent of 1.  Note that the secular equation
  itself allocates the same array as
  `(valeDim, valeDim, spin)` (`secularEqn.F90:105`, `:405`),
  so the array is reshaped between stages, which is what
  makes this hard to see by inspection.

  Why it may well be fine.  There may be a guard, or a
  reallocation, or the spin-polarized post-SCF path may not
  reach these callers at all.  Any of those would settle it.
  The point of the entry is that none of them is written
  down at the allocation, so the safety is currently
  inferred rather than stated.

  How to settle it cheaply.  Run one spin-polarized post-SCF
  optical calculation under the existing `gfortran-asan` or
  `_0d_asan` build.  Bounds checking answers it in one run
  and needs no reasoning.  Every KNbO3 run in `jobs/` is
  `spin == 1`, which is why nothing so far would have shown
  it.

  If it turns out to be safe, say so AT the three
  allocations, naming what makes it safe.  If it is not,
  the fix is presumably to allocate with `spin`, but check
  first whether the callers actually want per-spin
  residency or whether the reader should be writing to slot
  1 -- the arrays are read one k-point at a time and
  consumed immediately, so a single slot may be the
  intent and the reader's `h` the mistake.

  Touches the same call path as O9 step 4, which adds
  another consumer to it.

- [x] O11. Decide what the derived spectra mean for the
  off-diagonal tensor entries, so that optical direction
  code 2 can be enabled.

  **DONE 2026-08-08.  Code 2 is a strict SUPERSET of code
  1.**  It emits everything code 1 emits, plus eps2 and eps1
  for the three off-diagonal entries.  The five quantities
  built from a scalar dielectric function -- the energy loss
  function, refractive index, extinction coefficient,
  reflectivity and absorption -- keep the code 1 width,
  because none of them has a meaning applied to an
  off-diagonal entry.

  ```
    eps2, eps1              xx yy zz xy xz yz
    ELF, n, k, R, alpha     total, x, y, z
  ```

  The per-axis five stay because code 1 already emits them
  for every crystal including the monoclinic ones, where
  they rest on x, y and z being principal axes -- exactly
  what a non-zero off-diagonal entry denies.  Code 2 does
  not make that worse; it makes it VISIBLE, since comparing
  `eps_xy` against `eps_xx` measures how far that assumption
  is from holding.  See DESIGN 13.7.

  Verified on cubic KNbO3: the code 2 diagonal reproduces
  code 1 bit for bit in all six derived files, the
  off-diagonal eps2 and eps1 come out at 1e-15 to 1e-16 as
  cubic symmetry requires, and code 1 is untouched.

  One real defect surfaced only once eps1 carried six
  columns.  The additive term of the dispersion relation is
  a KRONECKER DELTA, `eps1_ij = delta_ij + (2/pi) P Int`,
  and it was being added to every column, leaving each
  off-diagonal eps1 at exactly one where it belongs at zero.
  A uniform offset across the whole spectrum reads as a
  plausible baseline rather than as an error, and codes 0
  and 1 could never have shown it because every column they
  carry is diagonal.

- [ ] O15. Report the optical response along the PRINCIPAL
  axes of the dielectric tensor.  Deferred from O11 rather
  than refused: with the six component tensor now available
  at direction code 2, the physically complete answer for a
  monoclinic or triclinic crystal is to diagonalize
  `eps(omega)` at each frequency and compute the refractive
  index, extinction coefficient, reflectivity and absorption
  from the three principal values.

  It is real work with real subtlety, which is why it is its
  own task.  The tensor is complex symmetric, so the
  diagonalizing transformation is complex-orthogonal rather
  than unitary and the usual Hermitian eigensolvers do not
  apply.  The principal axes rotate with frequency in
  monoclinic and triclinic cells -- one axis is fixed by
  symmetry in monoclinic, the other two turn in a plane --
  so the eigenvalue branches have to be tracked across the
  energy grid to stay continuous, and a naive per-frequency
  sort will swap them at every near-degeneracy.

  Worth doing when a study needs principal-axis optics on a
  low-symmetry cell.  Until then code 2's diagonal columns
  carry the same approximation code 1 always has, and its
  off-diagonal columns say how good it is.

- [x] O12. Rename `optcPrint.F90` to `optcSpectra.F90` and
  the module `O_OptcPrint` to `O_OptcSpectra`.  The file's
  two entry points are `computeOptcSpectra` and
  `printOptcSpectra`, and after O3 the bulk of it is
  accumulation, star-rotation averaging and symmetrization
  rather than printing, so the name understated it.

  **DONE 2026-08-08.**  Renamed under `git mv` so the
  history follows the file, with the module name, the two
  CMake source lists, the `use` in `imago.F90`, and the live
  references in ARCHITECTURE, DESIGN and PSEUDOCODE all
  moved with it.  Output verified byte identical across the
  rename.

  **Earlier entries in this file still say `optcPrint.F90`,
  and that is deliberate.**  They record work done when the
  file carried that name, as do the commit messages, so
  rewriting them would make the record disagree with the
  history it describes.  A reader meeting the old name in a
  completed entry should read it as this file.

  Stale `o_optcprint.mod` files were left behind in every
  build tree.  They are generated and harmless, but a module
  file for a module that no longer exists is exactly the
  kind of thing that later produces a baffling build, so
  they were removed rather than left to age.

- [ ] O13. Stop a job run from an unexpected directory from
  taking the ROOT of `$IMAGO_TEMP` as its scratch.  A job
  under the usual tree gets a scratch path mirroring its own
  location, so two jobs never collide.  A job run from
  somewhere else -- observed 2026-08-08 from a directory
  under `/tmp` -- resolves instead to `$IMAGO_TEMP` itself,
  which every such job then shares.  It overwrote the
  `fort.*` files and an SCF HDF5 file left there by an
  earlier run.  Nothing warned, and the run completed
  normally.  Decide whether to derive a unique path, refuse
  to run, or say something loudly; silently sharing scratch
  is the one option to rule out.

- [x] O14. Decide what `imagoKKc` should do when its output
  files already exist.  It opened all eight with
  `status="new"`, so a run that died partway left them
  behind and the NEXT run failed at its first sequence with
  a bare non-zero exit.  Observed 2026-08-08: after an
  unrelated crash, every following attempt failed until the
  stale `fort.500` through `fort.570` were removed by hand,
  and nothing in the message pointed at the cause.

  **DONE 2026-08-08.**  PSEUDOCODE 22 written first, then
  the code.  The twenty-four OUTPUT opens became
  `status="replace"`; the three INPUT opens keep
  `status="old"` and a comment says why, because opening a
  missing input as anything else would CREATE it empty and
  the program would then read a spectrum of zeros and write
  derived spectra of zeros without failing anywhere -- a
  worse defect than the one being fixed, one edit away.

  Replacing silently would have traded a loud wrong
  behaviour for a quiet one, so `reportStaleOutputs`
  inquires the eight before opening them and writes ONE line
  giving the count when any existed.  A clean run prints
  nothing.

  All four checks of PSEUDOCODE 22.4 pass: a clean run is
  silent, a run over eight stale files now succeeds where it
  used to fail and reports "replaced 8", a partial case
  reports the right smaller count, and a missing input still
  fails at the open with `Cannot open file 'fort.450'` and
  creates nothing.

  The same `status="new"` pattern exists in
  `contract/printResults.f90` (3), `contract/chargeDensity.f90`
  (1) and `atomSCF/checkConvg.f90` (2).  Whether any of them
  can be reached the same way was NOT investigated; this
  entry was deliberately scoped to `imagoKKc`.

- [ ] O16. Tell a user when `imago.dat` predates the reader
  rather than failing with a parse error.  O3 added two lines
  to `OPTC_INPUT_DATA` (the direction codes), so every input
  file generated before 2026-08-08 is now short by two lines.
  The reader walks off the end of the block and hits
  `NLOP_INPUT_DATA` where it expects an integer, and what the
  user sees is:

  ```
  At line 349 of file readDataSerial.f90 (unit = 5, file = 'fort.5')
  Fortran runtime error: Bad integer for item 1 in list input
  ```

  Nothing in that says "your input file is from an older
  version, re-run makeinput.py", which is the entire content
  of the problem.  Hit 2026-08-09 on a job directory three
  days old; the fix was to regenerate the input, and finding
  that out took longer than doing it.

  This will recur every time a block gains a field, so the
  answer is not to special-case these two lines.  Options: a
  format version stamp in `imago.dat` that the reader checks
  first, or a reader that names the block and field it was
  reading when a conversion fails.  The second is more work
  and helps every future case, including hand-edited files.

- [ ] O17. Code the near-edge spectrum by the two-state method
  (BUG-043).  The specification is PSEUDOCODE 80, which
  implements DESIGN 49; both were checked with `/refine` on
  2027-01-01 and nothing is coded.  Done when the ten
  acceptance items of PSEUDOCODE 80.7 pass in
  `jobs/claude/xanes/`.  The runs need k-point files cut to
  the identity until BUG-042 is decided (DESIGN 49.7).  Two
  measurements follow from it and are reported with it: the
  effect of the choice of initial state (80.7 item 3), and
  the full mesh against the mesh reduced by the perfect
  crystal's operations on the spectrum itself, which BUG-042
  has so far only on a stand-in.
  Status 2027-01-01: coded, and nine of the ten items pass
  (the record is the "Verified" part of BUG-043).  Item 9 has
  passed only on the silicon crystal, whose 2p states are
  degenerate.  On quartz with a silicon target the cycle of
  the core-hole state does not converge
  (`jobs/claude/xanes/nx_qsi/si1_2`), which is a question of
  the cycle and not of this work; the item waits on it or on
  another cell whose core states of one shell are split.  The
  mesh comparison on the spectrum is not yet made.

- [ ] O18. Compare the k-points themselves when a near-edge
  transition call opens the ground state's post-SCF file.
  The check of PSEUDOCODE 80.5 compares the three counts of
  the mesh and the number of k-points, and cannot see a
  changed shift or a changed list (DESIGN 49.5, "What the
  check of the k-points does not see").  It needs the
  k-points stored in the post-SCF file; whether they are
  already there has not been looked at.  Not needed for O17:
  the case arises only when the k-point file is changed
  between two requests in one directory whose scratch is
  kept.

