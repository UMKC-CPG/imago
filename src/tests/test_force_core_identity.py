## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Test of the identity by which the force carries its density matrices
from the orthogonalized valence functions to all basis functions (DESIGN
42.6; PSEUDOCODE 73.6 and 73.11, check 3).

What is being tested
--------------------
The engine solves for the wave functions in valence functions that have
been made orthogonal to the core functions,

    v' = v - sum over core functions c of  c O(c,v)

where O is the overlap of the core functions with the valence functions.
In those functions the Hamiltonian and the overlap are

    H' = H_vv - O^H H_cv - H_vc O + O^H H_cc O
    S' = S_vv - O^H S_cv - S_vc O + O^H S_cc O

with H_vv, H_cv, ... the blocks of the matrices between the ORIGINAL
functions, and O itself the block S_cv.

The force needs the derivative of Tr(P' H') - Tr(W' S') with respect to
the position of an atom, at fixed P' (the density matrix) and W' (the
energy-weighted density matrix).  The integrals that are differentiated
are between the original functions, so formAllFunctionDensities of
forces.F90 rewrites that derivative as

    Tr(P dH) - Tr(Wtilde dS)

where P and W are P' and W' carried to all functions,

    P_vv = P'           P_vc = -P' O^H
    P_cv = -O P'        P_cc =  O P' O^H        (W likewise from W')

and Wtilde is W with one more matrix added to its valence-core block
(and the conjugate transpose of it to its core-valence block),

    G = P' (H_vc - O^H H_cc) - W' O^H (1 - S_cc)

which is there because O moves with the atoms too.

How
---
Nothing of the engine is run.  Random Hermitian matrices H(t) and S(t)
are made to depend on one parameter t, which stands for the position of
an atom; the left side is differenced numerically in t, and the right
side is formed from the formulas above, written here independently in
numpy.  The two must agree to rounding.  The test guards the algebra:
if a sign or a conjugate in those formulas were wrong the two sides
would differ at once.
"""

import numpy as np


def random_hermitian(generator, size):
    """A random Hermitian matrix of the given size, complex."""
    matrix = (generator.standard_normal((size, size))
              + 1j * generator.standard_normal((size, size)))
    return 0.5 * (matrix + matrix.conj().T)


def orthogonalized(matrix, core_vale_overlap, num_vale):
    """A matrix between all functions (valence first, core after) taken
    to the orthogonalized valence functions."""
    vale_vale = matrix[:num_vale, :num_vale]
    vale_core = matrix[:num_vale, num_vale:]
    core_vale = matrix[num_vale:, :num_vale]
    core_core = matrix[num_vale:, num_vale:]
    adjoint = core_vale_overlap.conj().T
    return (vale_vale - adjoint @ core_vale - vale_core @ core_vale_overlap
            + adjoint @ core_core @ core_vale_overlap)


def to_all_functions(vale_matrix, core_vale_overlap):
    """P (or W) between all functions from P' (or W')."""
    adjoint = core_vale_overlap.conj().T
    return np.block([
        [vale_matrix, -vale_matrix @ adjoint],
        [-core_vale_overlap @ vale_matrix,
         core_vale_overlap @ vale_matrix @ adjoint]])


def run_identity(seed, num_vale, num_core, include_coupling=True):
    """Both sides of the identity for one set of random matrices.
    Returns (left side by difference, right side by the formulas).  With
    include_coupling False the matrix G is left out of the right side,
    which is then wrong; the control test uses that."""
    generator = np.random.default_rng(seed)
    size = num_vale + num_core

    # H(t) = H0 + t H1 and S(t) = S0 + t S1.  S0 is near the identity,
    #   as an overlap matrix is, but its core-core block is NOT exactly
    #   the identity, so that the term with (1 - S_cc) is exercised.
    ham_0 = random_hermitian(generator, size)
    ham_1 = random_hermitian(generator, size)
    overlap_0 = np.eye(size) + 0.1 * random_hermitian(generator, size)
    overlap_1 = random_hermitian(generator, size)
    rho_vale = random_hermitian(generator, num_vale)         # P'
    energy_rho_vale = random_hermitian(generator, num_vale)  # W'

    def left_side(t):
        ham = ham_0 + t * ham_1
        overlap = overlap_0 + t * overlap_1
        core_vale_overlap = overlap[num_vale:, :num_vale]
        return (np.trace(rho_vale
                         @ orthogonalized(ham, core_vale_overlap, num_vale))
                - np.trace(energy_rho_vale
                           @ orthogonalized(overlap, core_vale_overlap,
                                            num_vale))).real

    # The left side: a five-point difference at t = 0.  The function is a
    #   cubic polynomial in t, for which this difference is exact but for
    #   rounding.
    step = 1.0e-2
    by_difference = (left_side(-2 * step) - 8 * left_side(-step)
                     + 8 * left_side(step) - left_side(2 * step)) \
        / (12 * step)

    # The right side, at t = 0.
    core_vale_overlap = overlap_0[num_vale:, :num_vale]
    adjoint = core_vale_overlap.conj().T
    rho_all = to_all_functions(rho_vale, core_vale_overlap)
    energy_rho_all = to_all_functions(energy_rho_vale, core_vale_overlap)
    ham_vale_core = ham_0[:num_vale, num_vale:]
    ham_core_core = ham_0[num_vale:, num_vale:]
    overlap_core_core = overlap_0[num_vale:, num_vale:]
    coupling = (rho_vale @ (ham_vale_core - adjoint @ ham_core_core)
                - energy_rho_vale @ adjoint
                @ (np.eye(num_core) - overlap_core_core))
    if include_coupling:
        energy_rho_all[:num_vale, num_vale:] += coupling
        energy_rho_all[num_vale:, :num_vale] += coupling.conj().T
    by_formula = (np.trace(rho_all @ ham_1)
                  - np.trace(energy_rho_all @ overlap_1)).real
    return by_difference, by_formula


def test_identity_on_random_matrices():
    """The two sides agree for several sizes, with and without core
    functions."""
    for seed, (num_vale, num_core) in enumerate(
            [(6, 2), (9, 4), (5, 5), (7, 0), (1, 1)]):
        by_difference, by_formula = run_identity(seed, num_vale, num_core)
        assert abs(by_difference - by_formula) < 1.0e-9 * max(
            1.0, abs(by_formula)), (num_vale, num_core, by_difference,
                                    by_formula)


def test_identity_fails_without_the_coupling():
    """A control: with the matrix G left out the two sides differ, so the
    test above is able to fail."""
    by_difference, without_coupling = run_identity(11, 6, 3,
                                                   include_coupling=False)
    assert abs(by_difference - without_coupling) > 1.0e-3
