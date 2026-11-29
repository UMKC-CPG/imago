### 7.1 Overview and Motivation

This section pins down the schema, data structures, and
algorithms for the historical-guidance dataspace introduced
in VISION Goal 5 and architected in ARCHITECTURE section 10.
The dataspace records, for each converged calculation imago
has run, a feature vector describing the system's chemistry
and structure, the electronic-structure character that
resulted (band gap, spin polarization), and the convergence
settings that worked (initially: k-point density).  A small
two-stage k-nearest-neighbor predictor learns from this
dataspace: given a new system's feature vector, it predicts
the converged operating point and an uncertainty.  New
calculations then run a verification grid around the
prediction whose width tracks the predictor's uncertainty.

**The motivating workflow.**  Today, converging a new
system means deciding on a set of candidate k-point
densities (say 5-7 values), running them all (with all
other knobs fixed at sensible guesses), inspecting the
resulting energy-vs-density curve, and picking the
cheapest density at which the energy has stopped moving.
If the curve has not converged at the top of the range,
the user extends the range and re-runs.  This is correct,
but wasteful: most systems within a chemical family
converge at similar densities, and a researcher who has
worked with the family for years carries that knowledge
in their head.  When a new student takes over -- or when
an automated pipeline (like the C48.3 initial-potential-
database build) tries to converge many systems unattended
-- the embodied knowledge is lost and the wasteful full
scan returns.

**Why a dataspace and a predictor, not a categorical
lookup.**  The first instinct is a categorical database
keyed on the system's elements, stoichiometry, or some
discrete classification (insulator / semiconductor /
metal).  We considered and rejected that shape (DESIGN
7.10).  The driver of converged k-density is *electronic-
structure character* -- gap width, spin polarization,
Fermi-surface complexity -- which is a continuous
quantity, not a category, and which depends on chemistry
in ways smooth enough that a regression / nearest-
neighbor predictor can learn it.  Binning gap into
discrete classes loses signal at the boundaries (a 0.1 eV
narrow-gap semiconductor binned as "metal" predicts wrong
densities); k-NN over a continuous feature space does not.

**The predict-then-verify workflow.**  Given a new
structure:

  1.  Compute the structure's feature vector: composition
      (atom-fraction weighted across 13 element groups),
      lattice family (one-hot, crystalline only), and the
      4-way system_type (crystalline / amorphous /
      nanostructure / molecular) declared by the user.
  2.  Query the predictor for the predicted converged
      k-density and an uncertainty measure (variance of
      the k nearest neighbors at each stage).
  3.  Build a verification grid around the predicted
      point.  Width scales inversely with the predictor's
      confidence: high confidence -> tight 3-point grid;
      low confidence -> wider 5-7 point grid; an
      under-trained predictor -> wide-grid fallback
      (7.9).
  4.  Dispatch the grid through kaleidoscope (DESIGN 6.2)
      using the flight-builder helper (DESIGN 6.2.8).
  5.  Harvest the converged grid point and the measured
      electronic-structure quantities back into the
      dataspace through staging + curator promotion
      (7.8).

**Why a separate artifact from the initial-potential
database (DESIGN 5).**  Both honor Principle 11
(experience as a curated artifact), and both share the
library/producer/consumer discipline.  But they store
different *kinds* of experience -- DESIGN 5 stores
numerical potential coefficients per element; DESIGN 7
stores convergence-settings advice plus the electronic-
structure character that produced it -- with different
lifetimes (DESIGN 5 grows entry-by-entry under
deliberate curation; DESIGN 7 accumulates from every
successful flight) and different consumers (DESIGN 5
feeds `makeinput.py`; DESIGN 7 feeds kaleidoscope's
flight builder).  The two artifacts share only the
curation discipline, not their contents.  Considered and
rejected: cross-referencing them via a `pot_label`
parameter (closed by decision, 7.10).

**Why a separate artifact from kaleidoscope itself.**
Kaleidoscope (DESIGN 6.2) is the dispatch layer that
runs flights; it is domain-agnostic.  The guidance
dataspace is domain-aware (it understands element
groups, lattice families, electronic-structure
characters).  Putting the dataspace inside kaleidoscope
would violate Principle 9 (kaleidoscope stays dumb) and
would couple two artifacts with very different rates of
change.  The clean separation: kaleidoscope dispatches;
the dataspace + predictor advise; the client glues them
together via the flight-builder helper (DESIGN 6.2.8).

**Why this accelerates the initial-potential-database
build (Goal 3).**  The C48.3 producer is itself a
kaleidoscope client.  It must converge SCF calculations
on many reference solids.  Without the dataspace, every
reference solid requires a from-scratch convergence
study, multiplying the cost of populating the potential
DB.  With a seeded dataspace, every reference solid in a
chemistry family the predictor has trained on inherits a
predicted operating point and needs only a small
verification grid.  The accelerator compounds: every
reference solid the producer converges contributes back
into the dataspace, sharpening the predictor for the
next.

