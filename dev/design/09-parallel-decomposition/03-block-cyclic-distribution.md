### 9.3 Block-Cyclic Matrix Distribution

The interaction-integral and Hamiltonian matrices are
distributed across a two-dimensional process grid in a
block-cyclic pattern -- the layout that distributed dense
linear algebra (ScaLAPACK, ELPA) requires for load balance.
The matrix is tiled into equal blocks, and the blocks are
dealt out to ranks cyclically in both dimensions so that, as
an elimination front sweeps the matrix, every rank stays
busy rather than idling once its corner is consumed. A naive
contiguous split would leave all but one rank idle near the
end of a factorization, which is why the cyclic deal is not
optional.

The process grid is chosen as close to square as the rank
count allows -- a perfect square when possible, otherwise
the most balanced integer factorization of the rank count --
because square grids minimize communication volume in the
factorization. Each rank allocates only its local portion of
the matrix and maintains a descriptor that maps local
(row, col) indices back to global matrix indices and forward
again. The `MatrixDescriptor` type and the most-square grid
helper from the sibling branch's `mpi.f90` are the concrete
starting point.

