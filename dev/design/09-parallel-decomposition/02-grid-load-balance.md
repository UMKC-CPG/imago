### 9.2 One-Dimensional Grid Load Balance

The real-space site loops in electrostatics and exchange-
correlation are independent per site, so they parallelize by
handing each rank a contiguous range of site indices and
reducing the partial results. Given a quantity `toBalance`
to divide among `mpiSize` ranks:

```
jobsPer   = toBalance / mpiSize       (integer divide)
remainder = mod(toBalance, mpiSize)
```

Each rank receives `jobsPer` sites, and the highest
`remainder` ranks each take one additional site so that no
work is dropped when the division is uneven. The rank then
loops over its `[initialIdx, finalIdx]` range and the
partials are combined with `MPI_REDUCE` under `MPI_SUM`.
This is the `loadBalMPI` algorithm from the sibling branch
and the lowest-risk parallelism imago can adopt. An earlier
draft called it the recommended first increment; the
2026-08-18 measurement demoted it to LAST (ARCHITECTURE 6.8:
the loops it serves are 1-3 % of a medium run). The
algorithm stands unchanged for when its turn comes, and it
doubles as the deal used for the term distribution of 9.5.
Its first exercise (re-ordered forward 2026-08-22; see 9.8)
is the once-per-run ELECTROSTATIC SETUP, whose site loops
accumulate into potDim-sized arrays small enough that the
reduction is trivial: every rank takes its contiguous site
range, partial accumulators are combined with `MPI_REDUCE`
under SUM on root, and root writes the datasets exactly as
today. The workers enter through the solve server's control
protocol (9.6's dispatch mechanism, one more code), which by
then is the standing pattern for waking them into any
distributed region.

