### 9.1 Overview and Motivation

This section pins down the data-distribution algorithms for
parallelizing a single imago calculation across MPI ranks --
the intra-problem axis of VISION Goal 7, architected in
ARCHITECTURE 6.5-6.8. Two decisions that earlier drafts left
open are now made and recorded here: the distributed
eigensolver is ELPA (ARCHITECTURE 6.6, ruled 2026-08-18 with
the toolchain verified), and the order of implementation
follows the measured cost structure of ARCHITECTURE 6.8
rather than the sibling branch's inherited ordering -- the
three-centre electronic-potential term distribution first
(9.5), the eigensolver boundary second (9.6), the grid
balancer (9.2) LAST, since the loops it serves are 1-3 % of
a medium run. The block-cyclic scheme (9.3) and the
redundant-pair work assignment (9.4) are kept: the solve
requires the first, and the second becomes the pair-level
refinement of the integral stage when rank counts exceed the
term count. Remaining open choices are collected in 9.8.

Two measured inputs anchor this section (dev/campaigns/performance.md
"Baseline", "Coarse time map", "PA1 cost distributions",
2026-08-18): (a) the three-centre stage and the secular
solve are 72-86 % of every run above toy size; (b) within
the three-centre stage, per-term costs vary only mildly
(max/mean 1.5-1.6, monotone in the alpha exponent), per-row
pair costs likewise (max/mean about 2), and the atom-pair
loop is only 16 % of the stage on a complex multi-k-point
cell -- the balance is the per-term core-orthogonalization
and write, which a term distribution carries with it for
free and a pair distribution would leave serial.

