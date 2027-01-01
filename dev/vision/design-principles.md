## Design Principles

1. **Eigenvalue symmetry != eigenvector symmetry.** Point-group
   operations guarantee e_n(k) = e_n(Rk), but eigenvectors at Rk
   are related to those at k by a basis transformation that mixes
   orbital coefficients. Any integration scheme that weights
   eigenvector-dependent quantities by IBZ star multiplicity alone
   is incorrect. This was confirmed empirically: bond orders for
   symmetry-equivalent O atoms in KNbO3 disagreed under IBZ
   reduction but agreed with the full mesh.
2. **Full mesh for post-processing.** Use the IBZ for the expensive
   SCF diagonalization, but reconstruct the full BZ mesh before
   computing partial properties. For eigenvalue-only quantities
   (TDOS), unfolding eigenvalues by symmetry suffices. For
   eigenvector-dependent quantities, either use the full mesh
   directly or apply atom-permutation corrections.
3. **Phased implementation.** Implement LAT TDOS first (eigenvalues
   only), validate against Gaussian-broadened results at high
   k-point density, then extend to integrated partial properties
   via electronPopulation_LAT, then to energy-resolved
   PDOS with cornerIntgWt_LAT, and then to the optical
   properties, whose integrand is a joint density of states over
   band PAIRS rather than a density of states over bands. Each
   phase must be validated before proceeding to the next.
4. **Stable potential representation, flexible container.** The
   per-potential numerical representation (the existing radial /
   Gaussian-fit form) is preserved. How potentials are stored,
   labeled, and combined into a starting potential is open to
   redesign -- one file per (element, label) pair, one file per
   element containing many labeled potentials, or other
   arrangements as needed. Downstream consumers see only the
   assembled starting potential, not how it was retrieved or
   composed, so the labeling scheme and retrieval logic can grow
   more sophisticated (e.g., interpolation across nearby labels
   when no exact match exists) without disturbing callers.
5. **Curation and regeneration are both part of the deliverable.**
   The value of the improved-potential prong depends directly on
   the breadth and quality of the reference solids used to
   generate the database. A documented curation strategy -- which
   structures, why, and how to extend the set as new chemistries
   are encountered -- is required from the start, not added as an
   afterthought. The database itself must be regeneratable from
   the curated set, not a hand-edited artifact, so that adding
   entries or rebuilding after a code change is a scriptable
   operation rather than a manual exercise.
6. **Cost discipline at SCF setup.** Any prediction or lookup
   performed at SCF initialization must remain cheap relative to
   the SCF iterations it is meant to shorten or replace. This
   bounds how elaborate the environment-keyed prediction step can
   grow, and guards against over-engineering the prediction layer
   for marginal accuracy gains.
7. **Iteration count is the headline metric.** Every reference
   calculation that contributes to the database records its SCF
   iteration count. Across a representative benchmark, runs that
   start from improved initial potentials should take at least
   20% fewer iterations on average than runs starting from the
   original isolated-atom potentials. The original potentials are
   kept in the database precisely so this comparison can be made
   on the same code path, with only the starting potential
   changed.
8. **Decouple adapter from orchestrator.** The ASE Calculator
   adapts imago to the materials-simulation community; Parsl
   orchestrates calculations on the cluster. These two layers are
   independent. Replacing either should not require changing the
   other, and new adapters (other ASE-compatible calculators) or
   new orchestrators (Snakemake on top, or a different dispatch
   backend) can slot in along well-defined seams.
9. **General-purpose orchestration.** Workflow tools are chosen
   so that the skills students acquire while developing or running
   Imago transfer beyond computational materials. Domain-specific
   machinery lives at the adapter layer (ASE); the flight layer
   (Parsl) is ordinary scientific Python. A student who leaves
   the field carries portable workflow skills rather than
   Imago-specific muscle memory.
10. **Complete-and-report at the flight level.** A single
    failed calculation never fails an entire flight by default.
    Per-job failures are recorded and surfaced; the flight
    driver script decides whether the aggregate outcome is
    acceptable for its scientific purpose. This applies whether
    the cause is convergence non-attainment, cluster-side job
    loss, or post-processing error.
11. **Experience as a curated artifact, not tribal knowledge.**
    Hard-won operating knowledge -- which k-point density a
    family of oxides converges at, which supercell size a defect
    chemistry needs, which initial potential worked for which
    coordination environment -- belongs in a checked-in, schema-
    governed, regeneratable database, not embedded in scripts or
    held in researchers' heads.  Tools consult that database to
    predict; flights verify the prediction; the verified
    result feeds back into the database through a deliberate
    curation step.  This applies equally to the initial-
    potential database (Goal 3) and the historical-guidance
    database (Goal 5); both share the same curate/regenerate/
    consult discipline.  The implication for code: scripts must
    never silently encode "experience" as hardcoded constants;
    anything tunable enough to need empirical justification
    belongs in a database that future readers can audit and
    future flights can update.
12. **The flight layer stays dumb; description lives in
    Python.**  The kaleidoscope dispatcher is thin: it drives
    a flat list of independent `CalcUnit` records.  It
    does not interpret per-calculation options, has no notion
    of "this calc depends on that calc," and does not grow a
    flight description language (no flight DSL, no
    YAML/TOML workflow grammar, no DAG engine).  Higher-order
    flight shape -- multi-axis sweeps, dependent phases,
    per-unit internal iteration -- lives in ordinary client-
    side Python that *builds* the flat list before handing it
    off, or in custom wingbeats that own the iteration for
    one unit.  This is the deliberate design choice that
    distinguishes kaleidoscope from workflow engines like
    Snakemake or LAMMPS' input language: by refusing to grow
    a domain language, kaleidoscope stays open to every
    flight shape its clients invent, and the skills a
    student picks up while building flights are ordinary
    Python rather than a one-off DSL.  Principle 9 says
    "domain-specific machinery lives at the adapter layer";
    Principle 12 says specifically what the flight layer
    refuses to absorb.
13. **Two axes of parallelism, never conflated.** Intra-
    problem (one large solve spread across many ranks) and
    inter-problem (many small solves, one rank-set each)
    are different problems with different bottlenecks and
    different ideal hardware shapes. A design that serves
    one must not silently assume the other. The resource-
    and-cost dataspace (Goal 6) records both ranks-per-run
    and runs-per-flight precisely because they trade
    against each other on a fixed core budget, and the
    flight layer must be able to request either shape.
14. **Device placement is empirical and per-kernel.**
    Whether a phase belongs on CPU or GPU is decided by
    measurement, not assumption. The cost of moving data
    across the CPU-GPU boundary can erase a kernel's
    on-device speedup, so a phase that is dense, regular,
    and single-precision-tolerant may win on GPU while a
    branchy, memory-bound, or latency-sensitive phase does
    not. The architecture exposes a placement boundary so
    individual kernels move between devices without
    rewrites, and the decision for each kernel is backed by
    the cost dataspace (Goal 6) rather than asserted up
    front. A stage-by-stage assessment of where offload
    would pay, reasoned from the measured time map, is in
    `dev/campaigns/performance.md` ("GPU prospects").
15. **Attribution is a non-negotiable, not a formality.** Imago
    cites the work it derives from, and it is built so that credit
    survives being passed on. Two obligations follow from that.
    Where an algorithm or dataset comes from published work, the
    source is cited in the code beside the thing it explains, so
    that a student reading cold can find the paper rather than
    guess at it. And where Imago itself is redistributed or built
    upon, its own credit travels with it: the license requires
    that NOTICE accompany any derivative work, which is why
    upstream sources belong there rather than in a comment a fork
    can quietly drop. Copyright ownership and authorship credit
    are distinct, and are recorded separately -- a uniform
    copyright holder in every file header, and per-author credit
    in the file itself and in CITATION.cff. Conflating the two is
    the common failure mode. This is the same obligation that
    governs a methods section, and the source is where students
    first learn that it applies to software as well as to prose.
16. **Where the answer is a judgment, report it and let the curator decide.**
    A tool that cannot settle a question from the data in front of it prints
    what it found, together with the facts a person needs in order to choose,
    and leaves the choosing to them. It does not encode a policy that guesses
    on their behalf. Principle 10 says a failed calculation is recorded and
    surfaced rather than failing a whole flight; this says the same of an
    ambiguity -- a stored result whose engine build has since moved on, a
    harvested record claiming a structure the database already holds. Each of
    those is a question with a human answer, and a branch that settles it
    silently is a decision nobody reviewed. What makes the unhurried answer
    affordable is what these databases actually hold. An initial potential is
    a starting point that every downstream SCF re-converges; a predicted
    k-point density is a starting point that the climb then verifies against
    its own two-sided test. A stale or imperfect stored value therefore costs
    iterations, not correctness -- which is exactly the condition under which
    elaborate automatic safeguards stop paying for themselves (Principle 6).
    Treating either database as though its numbers were final results buys
    caution nobody needed and complexity every later reader must still read.
    The implication for code: prefer a printed line to a branch; make the
    expensive action explicit, so that a re-run is requested rather than
    inferred; and record the facts a judgment would want -- which build
    produced a number, which mesh a record claims -- even where nothing
    compares them.
17. **The basis and the potential functions are a stable property
    of the element, not a setting of the calculation.** The atomic
    orbitals an element contributes, and the Gaussian functions
    that represent its potential and charge density (their
    exponents; the coefficients are found by each calculation), are
    made once by a stated procedure, stored, and then used unchanged
    from one calculation to the next. They are not adjusted to a material,
    to a property, or toward agreement with a measurement. A
    quantity that may be adjusted until a result looks right has
    become a fitting parameter, and a result obtained with it says
    as much about the adjustment as about the material. Stable does
    not mean frozen. The stored functions are expected to improve
    as better procedures are found, and a revision is welcome when
    three things hold. The reason is physical and applies to the
    elements in general, not to one system. The evidence comes from
    tests the revision could have failed -- a lower total energy, a
    better-conditioned overlap matrix, occupied energies that stop
    moving when the basis is enlarged -- and not from closer
    agreement with one experiment. And the revision is released as
    a new named version of the database, so that every result
    records which version produced it and an older result can be
    reproduced. A researcher may still depart from the stored
    functions, for instance to study the basis itself; that is a
    deliberate act, visible in the record of the run, and not a
    default. Comparison with experiment keeps its place: with the
    basis held fixed it measures what the method can and cannot do,
    and a deviation found that way points at missing physics. It is
    not a dial for the basis. The cost is accepted: for any single
    material a tuned basis would do somewhat better than the stored
    one.
18. **The basis must serve interpretation and spectra, not only
    energy.** A calculation is read in the language of chemistry
    (which orbitals of which atoms make up a band, how much charge
    an atom holds, how strong a bond is), and it is asked for
    spectra, whose transitions end in states that hold no electron
    in the ground state. A basis chosen for the lowest total energy
    alone can serve both badly, so three things are required of it.
    First, the smallest basis of an element is the atom's own
    occupied orbitals, obtained with the Hamiltonian the calculation
    itself uses. It is what the decomposition of a result into
    orbitals rests on, and no gain elsewhere is bought by changing
    it. Second, every function of the basis has one definite
    angular momentum, because the selection rules of a spectrum and
    the s, p, d and f character of a state are carried by that and
    by nothing else. Third, the functions added beyond the atom's
    own orbitals are there for what they let a material describe:
    the change in shape of the occupied orbitals on bonding, and
    the states above them that a spectrum reaches. They are judged
    by that, in materials, and not by whether each resembles a state
    of the free atom. Where an added function can be a real orbital
    of an atom in the condition an experiment creates (an atom that
    has lost charge, or has a hole in its core), that is a reason to
    prefer it. A procedure for making a basis is therefore tested on
    more than the total energy: on the energies of the lowest empty
    states, on a computed spectrum, and on whether the decomposition
    still reads sensibly. These are among the tests a revision could
    have failed that Principle 17 asks for. The cost is accepted: a
    basis built for energy alone would reach a given total energy
    with fewer functions.
19. **A clean break from what OLCAO left is allowed.** Imago is
    still in transition from OLCAO. Much of OLCAO is carried in it,
    and each inherited convention (a name, a file format, a default,
    the meaning of a basis level) is open to re-evaluation. Where
    one is found wanting, a clean break is allowed: the new form is
    defined and documented, and it need not agree with how the old
    one was read or used. Results made before a break are run again,
    not translated, and a database built before it is rebuilt. Two
    things are still owed. A new name is explained where a student
    will meet it, since the explanation is what replaces the
    familiarity that was given up. And a break is made by decision,
    down the document chain like any other change: this principle
    removes agreement with the past as a constraint on a design, and
    is not a licence to change what nobody has asked to change.
