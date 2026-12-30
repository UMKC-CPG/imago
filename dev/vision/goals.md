## Goals

1. **Implement LAT k-point integration.** Offer the Linear
   Analytic Tetrahedral method (Bloechl, Jepsen, & Andersen, PRB
   49, 16223, 1994) for Brillouin-zone integration alongside the
   existing Gaussian-broadening approach, selected per calculation
   rather than replacing it. LAT provides exact analytic
   integration within each tetrahedron, eliminating the arbitrary
   broadening parameter and improving accuracy at lower k-point
   densities.

   **Both methods are kept, deliberately.** Every quantity that
   has gained a LAT path retains its Gaussian one, and the choice
   is a user input. Two reasons, and the second is the one that is
   easy to lose sight of: existing work stays reproducible, and
   the two schemes fail differently, so a disagreement between
   them at the same mesh is diagnostic. Retiring the Gaussian path
   would discard that check. Where a quantity has no LAT path yet,
   that is unfinished work rather than a decision against it.
2. **Correct partial properties under IBZ reduction.** Ensure that
   eigenvector-dependent quantities (PDOS, bond order, effective
   charge, and the partial optical properties) are computed
   correctly when the k-point mesh is reduced to the irreducible
   Brillouin zone. The current approach of multiplying IBZ
   contributions by star multiplicity is incorrect for these
   quantities.
3. **Augment the initial SCF potential database.** Extend today's
   isolated-atom potential database with potentials taken from
   converged Imago calculations on a curated set of real solids
   (drawn from the Crystallography Open Database and/or the
   Materials Project). The original single-atom potentials are
   preserved -- both as a fallback when no improved potential is
   available, and as the baseline against which improvements are
   measured. The first deliverable is one improved potential per
   element. The database grows progressively, not exhaustively:
   new (element, environment) entries are added as evidence
   warrants, with no attempt to cover every combination. The
   schema and lookup interface must be designed from the outset
   to permit future keying by additional attributes -- local
   environment, expected charge state, coordination -- without
   disturbing callers. Two payoffs: faster SCF convergence on
   typical systems, and the ability to run useful non-SCF
   (single-pass) calculations whose results remain informative
   for many purposes.  A further payoff, realized once the seed
   exists: the database -- converged reference potentials plus the
   run records behind them -- becomes the substrate for
   systematically testing exchange-correlation functionals.  Wigner
   LDA is the most thoroughly tested functional in OLCAO and serves
   as the trusted baseline; the same flight machinery can later
   re-run the curated solids under other functionals and weigh
   their convergence and quality against that baseline.  A future
   integration of an external exchange-correlation library (libxc /
   xclib), should it prove feasible, would widen the functional set
   with higher confidence in each functional's correctness.
4. **Enable high-throughput Imago calculation flights.**
   Provide shared infrastructure for submitting, tracking, and
   harvesting batches of Imago calculations on an HPC cluster,
   so that scripts whose purpose is *what* to compute and *what*
   to learn -- initial-potential database build, convergence
   sweeps, validation harnesses, future ab-initio molecular
   dynamics, future high-throughput screening -- do not each
   reinvent *how* to submit and watch jobs. The infrastructure
   rests on three named layers. `imago.py` continues to run one
   Imago calculation per invocation, refactored to expose a
   callable Python API alongside its existing CLI entry point.
   An ASE Calculator wraps `imago.py` and adapts imago to the
   broader computational-materials community; committing to ASE
   yields LAMMPS interoperability, ab-initio molecular dynamics
   through ASE's MD integrators, trivial convergence-test loops,
   and acceptance by every downstream workflow tool that
   consumes ASE -- essentially for free. Parsl orchestrates
   calculations on SLURM as the v1 dispatch backend; its
   Python-as-workflow idiom handles both embarrassingly parallel
   sweeps (thousands of independent jobs) and tightly iterative
   inner loops (AIMD, adaptive convergence) under one mental
   model. **Snakemake may join later** as an outer orchestration
   layer if DAG-of-codes workflows -- e.g., SCF -> bands ->
   optics chains spanning many structures -- become a regular
   need; in that scenario the inner Parsl logic is unchanged
   and Snakemake is additive rather than a replacement.
   This dispatch must be portable and low-ceremony.  Imago
   will run on clusters operated by people outside the
   original group, so a user must never hand-write SLURM
   batch scripts: they describe their site once -- its
   queues, account, per-node cores and accelerators, and how
   a worker brings up the imago environment -- and choose a
   few per-run knobs, and the flight layer generates the
   scheduler submission, filling in defaults and surfacing
   suggestions for the handful of genuinely site- or
   run-specific decisions.  Two dispatch shapes must both be
   available, because they suit opposite regimes of the
   inter-problem axis (Goal 7): a single shared allocation
   that many small, similar calculations stream through (the
   convergence sweeps and database seeds), and one scheduler
   job per calculation for large or heterogeneous runs (the
   future MPI/GPU solves of differing size).  Neither needs
   nested batch files -- the nesting is of resources within
   an allocation, not of submissions -- and the per-
   calculation resource request (cores, ranks, threads,
   devices, walltime) is exactly what the resource-and-cost
   dataspace (Goal 6) predicts, so that sizing too becomes
   automatic rather than hand-guessed.
5. **Accumulate historical convergence guidance as a
   chemistry-and-physics dataspace.** Build a curated
   dataspace that records, for each converged calculation
   imago has run, the chemistry-and-structure signature of
   the system (element-group composition, lattice family,
   system type), the resulting electronic-structure
   character (band gap, spin polarization), and the
   convergence settings that worked (initially: the
   k-point density in points per unit reciprocal-cell
   volume; later: cell size, basis size, and other
   knobs).  A small regression / nearest-neighbor
   predictor learns from this dataspace: given a new
   system's signature, it predicts the converged
   operating point and an uncertainty.  New calculations
   then run a verification grid around the predicted
   point -- narrow when the predictor is confident, wide
   when it is not -- rather than scanning a convergence
   surface from scratch.  Each successful flight
   appends its result back into the dataspace (via a
   staging step that a curator promotes), so the
   artifact grows monotonically with use and the
   predictor gets better as it accumulates evidence.
   The dataspace makes the initial-potential-database
   build (Goal 3) faster because the producer becomes a
   predict-then-verify client of this prong rather than
   a guesser of settings, and it makes routine
   convergence work on new systems vastly cheaper than
   today's full-grid sweeps.
6. **Accumulate resource-and-cost guidance as a
   hardware-aware dataspace.** Build a second curated
   dataspace -- a sibling of Goal 5, sharing its library
   scaffolding but kept deliberately separate -- that
   records, for every imago run, how much it *cost*: the
   problem-size signature (atom count, electron count with
   the core/valence split that an orthogonalized method
   cares about, basis-function count, the wave-function
   representation -- 1-component Schrodinger versus
   4-component Dirac, which multiplies the secular
   dimension -- k-point count, and spin channels), the
   execution configuration it ran under
   (cores, nodes, cores-per-node, MPI ranks, OpenMP threads
   per rank, core/socket pinning -- captured as an
   extensible, registry-validated set so new knobs like
   GPUs or NUMA policies append rather than break the
   schema), the build and toolchain it was compiled with
   (compiler family and version, optimization level, and how
   the key libraries -- HDF5, ScaLAPACK, BLAS/LAPACK, MPI --
   were built, e.g. parallel versus serial or threaded versus
   sequential), recorded at a deliberately coarse granularity
   so build choices become a comparable feature rather than a
   source of fragmentation, while the full compile string is
   retained as provenance so a targeted study of one specific
   flag can still recover it; and the measured resources (peak
   memory, disk footprint, walltime, and optionally per-phase
   timings).
   The atomic record is a single *execution observation* --
   one run under one configuration -- never collapsed to a
   per-system summary, so the same artifact answers several
   questions.  Crucially, unlike the convergence dataspace,
   this data is hardware-specific and *not* portable across
   machines: a walltime measured on one cluster is
   misinformation on another.  The dataspace is therefore
   partitioned by a hardware fingerprint, and a
   physics-informed regressor (memory grows like the square
   of the secular dimension, the eigensolve like its cube)
   learns the cost surface within each fingerprint.  The
   near-term consumer is *provisioning*: given a chosen
   parallel configuration, predict the memory, disk, and
   walltime a run will need so the flight layer fills SLURM
   resource requests that neither overflow memory nor hit
   the walltime limit -- replacing today's hand-guessed
   requests and advancing the cost discipline of Principle
   6.  Because every observation records its full
   configuration, the same artifact later supports
   recommending the most efficient parallel configuration
   and pure scaling studies, with no schema change.  Like
   Goal 5, it grows monotonically through a staging step
   that a curator promotes.
7. **Parallelize across scales and devices, keeping every
   axis open.** Imago must scale along two orthogonal axes
   that serve different needs and must never be conflated.
   *Intra-problem* parallelism distributes a single large
   secular problem -- thousands or more basis functions --
   across many MPI ranks and nodes, so that a system too
   large for one node's memory still becomes tractable.
   *Inter-problem* parallelism runs many independent
   calculations at once; this is the kaleidoscope flight
   axis of Goal 4, and the two axes trade against each other
   on a fixed core budget. A third, cross-cutting concern is
   *device placement*: some phases of imago (dense integral
   assembly, the eigenvalue solve) may run best on GPU while
   others (branchy setup, I/O orchestration, latency-bound
   logic) stay on CPU. The architecture must let each phase
   run where it performs best rather than forcing one global
   device mode. The near-term deliverable follows the measured
   cost structure (ARCHITECTURE 6.8, 2026-08-18): distribute
   the three-centre integral stage and the secular solve -- MPI
   with the ELPA eigensolver -- while the inter-problem axis of
   Goal 4 continues alongside. The real-space-grid work
   measures at a few percent of a run and comes last, and GPU
   offload is a staged research target, validated one phase at
   a time, not a day-one commitment. A sibling branch (upolcao)
   already explored MPI parallelization of the common-ancestor
   OLCAO code; its design is mined as reference (ARCHITECTURE
   6.7), not merged, because the two codebases diverged from
   that shared ancestor and have drifted file by file.
   The parallel path is the default, not an option bolted on:
   the standard build links MPI and the ELPA eigensolver, and a
   serial build is kept only as an explicit fallback for a host
   that lacks the parallel libraries. This is affordable because
   the environments Imago targets for teaching and research -- a
   provisioned Ubuntu virtual machine or a teaching cluster --
   already carry the parallel stack, so a student never has to
   assemble it by hand and serial is the exception rather than
   the common case. The nanoHUB deployment is a separate,
   deferred question: its own parallelization must be
   investigated before its packaging is settled, and it does not
   constrain this default.
8. **Compute the electric polarization of periodic solids by
   the Berry-phase method.** Offer the macroscopic polarization
   of an insulating crystal as a standard property, computed by
   the modern theory of polarization (King-Smith & Vanderbilt,
   PRB 47, 1651, 1993; Vanderbilt & King-Smith, PRB 48, 4442,
   1993; Resta, Rev. Mod. Phys. 66, 899, 1994). The need for a
   special method is itself the physics lesson: under periodic
   boundary conditions the position operator has no well-defined
   expectation value, and the dipole moment of a unit cell
   depends on where the cell boundary is drawn. The electronic
   polarization is instead a geometric phase accumulated by the
   occupied states as the wave vector is carried along closed
   strings across the Brillouin zone. It is the quantity behind
   ferroelectricity, piezoelectricity, and the Born effective
   charges, and it matters at the interfaces and grain
   boundaries that Imago is routinely asked to model.

   **What the result is, and is not.** A polarization obtained
   this way is defined only up to a quantum -- one electron
   charge times a lattice vector, divided by the cell volume --
   so a single calculation yields one member of a lattice of
   equivalent values, and the observable is the *difference*
   between two structures connected by a continuous
   deformation. Imago reports the value together with the
   quantum and the ionic and electronic parts separately, so
   that a reader can form such differences without guessing
   which member was printed.

   **Why this is a goal and not a repair.** An implementation
   exists (`mtop.F90`, the `-mtop` and `-scfmtop` job types)
   that predates this document chain and does not give correct
   results. It is brought under the chain rather than patched:
   the method is specified from the theory and from the code it
   must attach to, and the existing implementation is read as
   evidence of intent, kept only where it is shown to agree
   with that specification. Three requirements are the starting
   position, stated here because the method fails silently when
   any is relaxed without care.
   First, the matrix of overlaps between basis functions at
   neighbouring wave vectors is not Hermitian, and no stage
   that builds, orthogonalizes, stores, or contracts it may
   assume that it is. Second, Imago is an all-electron code
   whose valence basis is orthogonalized to the core
   separately at every wave vector, so the orthogonalization
   of that matrix must use the core projection belonging to
   each of its two wave vectors, not one projection for both.
   Third, no polarization is reported as physics until the
   pieces have passed checks whose answers are known in
   advance: the overlap matrix recovering the ordinary overlap
   as the step shrinks to zero, a rigid translation of the
   whole crystal leaving the total unchanged, and a
   centrosymmetric crystal giving zero, each up to the quantum.
   The first deliverable covers insulators, with and without
   spin polarization; metals have no polarization of this kind
   and are refused rather than answered.

   **These requirements are open to adjustment as the work
   proceeds.** They describe the exact method, and the exact
   method may prove more expensive than a result needs. Where
   a reasonable approximation buys real efficiency -- in how
   the overlap matrix is assembled, in how the core projection
   is applied, or elsewhere -- it may replace the exact form.
   The condition is that the change is made deliberately: the
   approximation is named in DESIGN, its error is measured
   against the exact form on a system small enough to afford
   both, and the known-answer checks above still pass. An
   approximation adopted that way is a decision; the same
   shortcut left unexamined is the defect this goal exists to
   remove.
9. **Offer relativistic corrections in layers that the user
   chooses.** Heavy elements cannot be described without
   relativity, light ones do not need it, and the corrections
   differ greatly in what they cost and in what they change. A
   user should be able to state how much relativity a
   calculation includes, and a student should be able to turn
   the layers on one at a time and see what each one does. The
   layers, from least to most complete:

   - **None.** The Schroedinger equation, as Imago solves it by
     default.
   - **Scalar relativistic.** The two corrections that do not
     depend on the direction of the electron's spin: the
     mass-velocity term and the Darwin term (Zhong, Xu & Ching,
     PRB 41, 10545, 1990). The calculation keeps its present
     form and size. An implementation carried from OLCAO
     exists; it is brought under the chain and repaired
     (DESIGN 16).
   - **Spin-orbit coupling added to a spin-polarized
     calculation,** in the manner of the same paper: the
     spin-up and spin-down Hamiltonians are joined into one
     matrix of twice the size by a coupling whose strength for
     each atom and orbital type is a number supplied from
     outside -- taken from experiment, or computed by a
     separate atomic program such as GRASP2K. The basis for
     this layer may keep the two values of an orbital's total
     angular momentum, j = l - 1/2 and j = l + 1/2, as separate
     radial functions, which is the form a Dirac calculation of
     the atom gives them in.
   - **A basis with separate spin-up and spin-down functions,**
     so that the two spin directions are no longer forced to
     share one set of radial shapes.
   - **A four-component basis for the Dirac equation,** in
     which every effect above is included from the start
     rather than added as a correction.

   **The layers are options, not a ladder to be climbed once.**
   A later layer does not retire an earlier one. The cheap
   layers remain the right choice for most systems, and the
   comparison between layers is itself a result worth having.
   Whichever layer is chosen is stated in the output of the
   run, so that no result can be mistaken for one computed at
   a different level.

   **The choice of layer is the user's own choice, stated
   separately** from the choice of exchange-correlation
   functional, to which the scalar-relativistic layer is tied
   today. Separate does not mean unconstrained: not every
   functional can or should be used with every layer, and a
   combination that must not be used has to remain impossible
   to request (ARCHITECTURE 15.3).

   **Each layer names what it leaves out.** A calculation
   labelled relativistic invites the reader to assume more
   than was done. Every layer's design states plainly which
   parts of the calculation remain non-relativistic -- the
   core, the basis functions, the forces -- so that the label
   is never broader than the physics.

   **The atomic functions are made at the level of the layer.**
   The basis functions and the core orbitals that a layer uses
   come from an atomic calculation with the same relativistic
   effects as the layer and the same treatment of exchange and
   correlation as the engine. A core made one way and placed in
   a Hamiltonian built another way is not a small inconsistency:
   for silicon it changes the total energy by tens of
   millihartree. The programs that make the functions are
   therefore Imago's own, so that both conditions can be met for
   every element.

   The scalar-relativistic layer is the one being worked in the
   engine. The atomic programs that the later layers need are
   being worked beside it (ARCHITECTURE 17). The other layers
   are recorded so that nothing built now closes the way to
   them, and the engine's side of each will enter the chain
   through its own design when its turn comes.

10. **Compute the forces on the atoms and the stress on the cell
   as exact derivatives of the energy that the calculation
   reports.** The force on an atom is the negative of the rate
   at which the total energy changes as that atom is moved. The
   stress is the rate at which the total energy changes as the
   cell is strained, per unit volume. Imago reports a total
   energy today and neither of its derivatives. Where states are
   partly filled by thermal smearing, as in a metal, the quantity
   whose derivatives these are is the free energy: the energy
   less the smearing width times the entropy of the fillings.
   Such a run reports the free energy beside the energy and says
   that the force and the stress belong to it.

   **What the derivatives are for.** Everything that asks how a
   structure responds to being disturbed:
   - **Relaxation** of the atomic positions, and of the cell
     with them, to the arrangement of lowest energy.
   - **Molecular dynamics,** in which the forces move the atoms
     through time.
   - **Phonons and the dynamical matrix,** which are the change
     of the forces when an atom is displaced.
   - **Elastic coefficients,** which are the change of the
     stress when the cell is strained.
   - Other uses of the same two quantities as they arise.

   The last two are second derivatives of the energy. They are
   reached from the first derivatives -- by displacing or
   straining the structure and taking differences of forces and
   stresses -- so the quality of every item in the list rests
   on the quality of the force and the stress. Computing a
   second derivative directly, without differences, is to be
   explored once the force and the stress are in place. It is
   not part of the first work of this goal and nothing in that
   work is to stand in its way.

   **Exact means the derivative of the energy Imago actually
   computes.** That energy is not the energy of an ideal
   calculation. It is built from basis functions that are
   centred on the atoms and move with them, from valence
   functions made orthogonal to core functions that also move,
   from a charge density that has been fitted to a set of
   atom-centred Gaussians, and from an exchange-correlation
   energy evaluated through that fit. Each of those depends on
   where the atoms are, and each therefore contributes to the
   force. A force that leaves one of them out is the derivative
   of some other energy. Relaxation then stops at a structure
   that is not the minimum of the energy reported beside it,
   molecular dynamics does not conserve energy, and phonon
   frequencies -- which are small differences of forces --
   carry the inconsistency magnified.

   **A numerical mesh sets the limit of "exact".** Part of the
   energy, the exchange-correlation part, is a sum over a mesh
   of points that is attached to the atoms and moves with them.
   As an atom moves, points slide, and now and then one is
   gained or lost. The energy is therefore not perfectly smooth:
   it has small steps and kinks and a slow ripple, all of which
   shrink as the mesh is made finer. The force is the exact
   derivative of the energy between those steps and kinks. Their
   size, and the size of the ripple, are measured and stated, so
   that a user knows how fine a mesh a given precision of force
   requires.

   **The standing test is a finite difference of the energy.**
   Move one atom a small distance in each direction, compute
   the energy at both places, and divide the difference by the
   distance: that number is the force, obtained without any of
   the force code. Strain the cell the same way for the stress.
   Every contribution to the force enters the code together
   with this comparison, on structures chosen so that the
   contribution is not zero by symmetry, and the comparison is
   kept as a permanent test. Agreement is demanded to the
   accuracy that the difference itself can resolve, which the
   test must establish and state.

   **The fitted density is part of the energy, so it is part of
   the force.** The energy Imago reports is computed with the
   fitted density. The force that agrees with it is computed
   with the fitted density as well, including the terms that
   arise because the fitting functions ride on the atoms and
   because the fit changes when the atoms move. A force made
   from the density before fitting is the derivative of an
   energy that Imago does not compute. If it is offered, it is
   offered as a comparison that is labelled as such in the
   output, never as the force of the run.

   **The user chooses the precision.** A relaxation far from
   its minimum, a long molecular-dynamics run and a phonon
   calculation need very different accuracy and can afford very
   different cost. More than one way of computing the force may
   therefore be offered. The exact derivative is always among
   them. Any cheaper way states what it leaves out, has had its
   error measured against the exact one, and is named in the
   output so that no result can be mistaken for one of higher
   precision.

   **The force is computed once for each arrangement of the
   atoms.** It follows the converged electronic structure and
   is made from quantities that calculation already holds; it
   is never repeated inside the self-consistent cycle. It uses
   the same integral machinery and the same distribution of
   work across processes as the rest of the engine (Goal 7),
   not a second copy of either. Its cost beside the calculation
   it follows is to be measured and stated, not assumed small.

   **Relaxation comes first among the uses.** Moving the atoms
   from one arrangement to the next is the work of the ASE
   layer of Goal 4, whose optimizers and integrators take the
   forces and the stress from Imago. Molecular dynamics is
   reached the same way and is developed later.

   **The force covers every term of the energy, or the run says
   which it does not.** The relativistic layers of Goal 9 and
   the Hubbard U correction each add terms to the energy, and
   each of those terms has a derivative. The plain
   non-relativistic calculation comes first. Forces under the
   scalar-relativistic layer and under Hubbard U are part of
   this goal and follow it. Until a term's derivative exists,
   a run that includes the term and asks for forces is either
   refused or reports plainly that its forces are incomplete.

   **What exists is judged, not inherited.** Force code carried
   from OLCAO is present in the engine in two parts, and
   correctness and efficiency decide what is kept of each.
   - **The analytic derivatives of the Gaussian integrals,** and
     the generator that writes them, are kept. Compared with
     differences of the ordinary integrals at displaced centres,
     they are correct for every pair of angular momenta, and the
     derivatives they do not supply directly follow from them
     exactly.
   - **The assembly of those derivatives into forces** is
     replaced. It never ran, it weights the derivative of the
     overlap by the total energy where each state's own
     eigenvalue belongs, and it stores whole matrices from which
     the force on a single atom cannot be recovered.

   Nothing is kept only because it is already written. Until
   the new assembly exists, a run that asks for forces is
   refused.

11. **Treat a cell with net charge as a calculation in its own
   right, whose energy and whose levels are a stated, consistent
   pair.** A cell has net charge when the number of its
   electrons does not balance the charge of its nuclei. Imago
   has always accepted such a cell without knowing it: the
   number of electrons is an input that nothing compares with
   the nuclei. What it then reports has never been defined.

   **What charged cells are for.** A defect in a semiconductor
   or an insulator traps and releases carriers, and each of
   those events changes the charge of the defect by one
   electron. The energy at which it happens, measured from a
   band edge, is what deep level transient spectroscopy and its
   optical variants observe. Computing it needs the total energy
   of the same cell in two charge states and a level of the
   perfect crystal to measure from. The ionization of a
   molecule, and any other question about adding or removing an
   electron, needs the same two things. The comparison with
   such experiments is the reason for this goal. The quantities
   those experiments report beyond the level itself (rates of
   capture and emission, cross sections, optical thresholds)
   are not part of it and are to be taken up as goals of their
   own.

   **The user states the charge.** A charged cell is asked for
   by name, with its charge, where the input is made. It is
   never the side effect of an edited number. Every run reports
   the net charge of its cell, zero included, so that a charge
   nobody intended cannot pass unseen.

   **The cell is made neutral by a uniform background, and the
   output says so.** The sums over the lattice that give the
   electrostatic potential exist only for a neutral cell. A
   charged cell is completed by a uniform charge of the
   opposite sign spread through it. This is the standard
   treatment and it is the one Imago's sums already imply. The
   older practice of adding a fraction of charge to every
   nucleus is not adopted.

   **The energy and the levels are a pair.** Removing an
   electron from a state costs the energy of that state: the
   total energy changes by the level, where both are well
   defined. That holds only if the energy and the potential in
   the Hamiltonian count every interaction the same way and
   measure potential from the same zero. Which interactions the
   reported energy counts, and where the zero of the levels
   lies, are fixed, written down and printed. A user who
   compares two charge states, or a charged cell with the
   perfect crystal, is never left to guess a constant.

   **The standing test is the level against the difference of
   two energies.** Add or remove one electron, converge both
   cells, and compare the difference of their energies with
   the level the electron entered or left. The comparison is
   made in cells of more than one size and for states of more
   than one kind, and it is kept as a permanent test, in the
   way the finite difference of the energy is kept for the
   force (Goal 10).

   **The fitted density limits the accuracy, and the limit is
   measured.** The reported energy is computed with the density
   fitted to atom-centred Gaussians, corrected to hold the right
   number of electrons. That correction acts differently on
   states that the fit represents with different accuracy, and
   a difference between two charge states carries what is left.
   The same correction stands between the Hamiltonian and the
   energy in the force (Goal 10), and one remedy is to serve
   both. Until it is in place a run with net charge says that
   its energy differences are limited by it, and by how much.

   **The size of the cell is part of the answer.** A charge in
   a periodic cell meets its own images and the background.
   The energy therefore approaches that of an isolated charge
   only as the cell grows, in a known way. The run reports the
   quantities that the standard corrections need. Applying
   them, and combining energies of several runs into the energy
   of a defect, is the work of the Python layers (Goal 4), not
   of the engine.

   **An odd number of electrons needs spin.** A cell that gains
   or loses one electron generally holds an unpaired one. Such
   a run is made with spin polarization, or it says plainly
   that it was not.

   **The order of work.** The bookkeeping of the energy comes
   first, because every later step is checked against it. The
   statement of the charge in the input, the report in the
   output and the check of spin follow. The accuracy of the fit
   is taken up with the force work. Corrections for the size of
   the cell, and the question of how well the band gap itself
   is described, come after and may need goals of their own.

