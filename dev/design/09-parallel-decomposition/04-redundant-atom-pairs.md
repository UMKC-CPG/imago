### 9.4 Work Assignment: Redundant Atom Pairs

A subtlety distinguishes *computing* the matrix from
*distributing* it. Each matrix block draws contributions
from atom-pair orbital interactions, and an atom pair's sub-
matrix generally will not align with block boundaries. Three
strategies were weighed in the sibling branch:

1. Each rank computes only the elements it owns. Rejected:
   an atom pair straddling a block boundary forces different
   ranks to compute different orbital-orbital interactions
   of the *same* pair, demanding intricate partial-
   computation logic.
2. Distribute atom pairs once, then communicate the stray
   elements each rank computed but does not own. Rejected:
   each pair is computed once, but the communication
   bookkeeping is again costly and error-prone.
3. **Adopted:** distribute atom pairs so each rank computes
   every element its own blocks need, accepting that a few
   atom pairs are computed by more than one rank. Each rank
   keeps the elements that fall in its blocks and discards
   the rest.

Strategy 3 trades a little redundant arithmetic for *no
communication and simple logic* during assembly -- the right
trade when integral evaluation is cheap relative to
interconnect cost. This decision is inherited from upolcao's
design and is the recommended starting point; it is revisited
only if profiling shows the redundant computation dominates.
Its place in the sequence: it serves the PAIR-level
refinement of the integral stage (9.5) and the assembly of
distributed H and S for the solve (9.6), not the first
implementation, which distributes whole terms.

