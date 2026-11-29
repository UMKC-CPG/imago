## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the mass-velocity integral kernel, massVel2CIntg
(DESIGN 16.3 and 16.13 check 1; PSEUDOCODE 42.4).

What is being tested
--------------------
The scalar-relativistic Hamiltonian contains the mass-velocity term,
-(alpha^2/8) del^4, where alpha is the fine-structure constant.  The
engine computes the matrix element of del^4 between two atom-centred
Gaussian orbitals with the generated Fortran routine massVel2CIntg.
The auxiliary program massVelKernelTest calls that routine for four
geometries and every pair of angular momentum shells and prints every
element.  This file recomputes each element another way and compares.

How the reference is computed
-----------------------------
Two integrations by parts move half of the operator onto each
function:

    <A| del^4 |B>  =  <del^2 A | del^2 B>

Each basis function is a real solid harmonic H of degree l (a
homogeneous polynomial whose own Laplacian is zero) times a Gaussian
exp(-a r^2).  For such a function the Laplacian has a closed form:

    del^2 (H exp(-a r^2)) = H (4 a^2 r^2 - 2 a (2 l + 3)) exp(-a r^2)

So the reference is the integral over all space of a polynomial times
the product of two Gaussians.  The product of two Gaussians is one
Gaussian centred between the two sites, and a Gauss-Hermite rule
centred there integrates a polynomial times that Gaussian exactly
when it has enough points.  Nothing in the reference shares code, a
compiler or a derivation with the kernel.  This is called the
"symmetric" form below, because half of the operator acts on each
function.

A second form of the reference, and why it exists
-------------------------------------------------
The symmetric form is exact on paper but not in double precision when
one exponent is very large.  Its factor 4 a^2 r^2 - 2 a (2 l + 3) is
then the difference of two numbers of order a, and digits are lost.
For exponents of 1e6 and 0.2 the symmetric reference was good to only
nine digits, while the kernel itself agreed with a 40-digit
calculation to 6e-16.  The reference was at fault, not the kernel.

The cure is to let the whole operator act on one function, the one
with the SMALLER exponent, where the same factors are small.  Applying
the Laplacian formula above twice gives

    del^4 (H exp(-b r^2)) = H exp(-b r^2) *
        (16 b^4 r^4 - 16 b^3 (2 l + 5) r^2 + 4 b^2 (2 l + 3)(2 l + 5))

and <A| del^4 |B> is the integral of the plain function A against
that.  This is the "one-sided" form.  The two forms are compared with
each other where both are accurate, so that neither is trusted alone.

The program is started the one way ARCHITECTURE 13 allows: a list
argument vector, shell=False written out, and a program name that is
a constant of this module.  If the program has not been built and
installed, the tests are SKIPPED with a reason that says so.
"""

import os
import subprocess

import numpy as np
import pytest

pytestmark = pytest.mark.unit


# The one program this module is allowed to start.
KERNEL_TEST_PROGRAM = "massVelKernelTest"

# alpha^2 / 8 in Hartree atomic units, with alpha the fine-structure
#   constant.  The same number as pauliPrefactor in src/constants.f90,
#   written here independently on purpose.
FINE_STRUCTURE = 7.2973525693e-3
PAULI_PREFACTOR = FINE_STRUCTURE ** 2 / 8.0

# Points per axis of the Gauss-Hermite rule.  A rule of n points is
#   exact for polynomials up to degree 2n - 1.  The integrand's degree
#   along one axis is at most (3 + 2) + (3 + 2) = 10: an f function
#   (degree 3) times the quadratic factor of its Laplacian, twice.
QUADRATURE_POINTS = 14

# Agreement required, as a fraction of the largest element of the
#   reference matrix for the geometry.
RELATIVE_TOLERANCE = 1.0e-12

# The number of real solid harmonics from s up to and including each
#   shell (s, p, d, f).
NUM_HARMONICS = (1, 4, 9, 16)

# The switch value that asks the kernel for f with f, which returns
#   the whole 16 by 16 matrix: bit 3 for the first function plus
#   bit 3 of the upper four bits for the second.
FULL_SWITCH = 8 + 128

## The sixteen real solid harmonics, as (degree, function), in the
##   order of the header comment of massvel2CIntg:
##    1 s      2 x        3 y        4 z
##    5 xy     6 xz       7 yz       8 xx-yy     9 2zz-xx-yy
##   10 xyz   11 xxz-yyz 12 xxx-3yyx 13 3xxy-yyy
##   14 2zzz-3xxz-3yyz   15 4zzx-xxx-yyx        16 4zzy-xxy-yyy
SOLID_HARMONICS = (
    (0, lambda x, y, z: np.ones_like(x)),
    (1, lambda x, y, z: x),
    (1, lambda x, y, z: y),
    (1, lambda x, y, z: z),
    (2, lambda x, y, z: x * y),
    (2, lambda x, y, z: x * z),
    (2, lambda x, y, z: y * z),
    (2, lambda x, y, z: x * x - y * y),
    (2, lambda x, y, z: 2 * z * z - x * x - y * y),
    (3, lambda x, y, z: x * y * z),
    (3, lambda x, y, z: x * x * z - y * y * z),
    (3, lambda x, y, z: x ** 3 - 3 * y * y * x),
    (3, lambda x, y, z: 3 * x * x * y - y ** 3),
    (3, lambda x, y, z: 2 * z ** 3 - 3 * x * x * z - 3 * y * y * z),
    (3, lambda x, y, z: 4 * z * z * x - x ** 3 - y * y * x),
    (3, lambda x, y, z: 4 * z * z * y - x * x * y - y ** 3),
)

# The geometries, which must match those written into
#   massVelKernelTest.f90: (exponent A, exponent B, site A, site B).
_SITE_ONE = (0.10, -0.25, 0.30)
_SITE_TWO = (-0.40, 0.35, 0.55)
GEOMETRIES = {
    1: (0.9, 1.7, _SITE_ONE, _SITE_TWO),   # general position
    2: (1.7, 0.9, _SITE_TWO, _SITE_ONE),   # geometry 1 exchanged
    3: (0.9, 1.7, _SITE_ONE, _SITE_ONE),   # both on one site
    4: (1.0e6, 0.2, _SITE_ONE, _SITE_TWO), # narrow with broad
}


def _program_path():
    """Return the full path of the installed kernel test program, or
    None if it cannot be found.

    The directory of installed programs is $IMAGO_BIN when that is
    set and $IMAGO_DIR/bin otherwise, the same rule imago.py uses.
    """
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, KERNEL_TEST_PROGRAM)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


@pytest.fixture(scope="module")
def kernel_elements():
    """Run the kernel test program once and return its output as a
    dictionary: (geometry, switch) -> matrix, each matrix 16 by 16 with
    the elements that were not requested left at zero."""
    program_path = _program_path()
    if program_path is None:
        pytest.skip(
            f"{KERNEL_TEST_PROGRAM} is not installed in $IMAGO_BIN or "
            "$IMAGO_DIR/bin; build and install the auxiliary programs "
            "to run the mass-velocity kernel tests.")
    completed = subprocess.run(
        [program_path], shell=False, capture_output=True, text=True,
        check=True)
    matrices = {}
    for line in completed.stdout.splitlines():
        fields = line.split()
        geometry, switch = int(fields[0]), int(fields[1])
        row, column = int(fields[2]), int(fields[3])
        matrix = matrices.setdefault((geometry, switch),
                                     np.zeros((16, 16)))
        matrix[row - 1, column - 1] = float(fields[4])
    return matrices


def _laplacian_factor(exponent, degree, dx, dy, dz):
    """The factor that multiplies H exp(-a r^2) in its own Laplacian:
    4 a^2 r^2 - 2 a (2 l + 3)."""
    radius_squared = dx * dx + dy * dy + dz * dz
    return (4.0 * exponent ** 2 * radius_squared
            - 2.0 * exponent * (2 * degree + 3))


def _fourth_order_factor(exponent, degree, dx, dy, dz):
    """The factor that multiplies H exp(-b r^2) in del^4 of itself:
    16 b^4 r^4 - 16 b^3 (2 l + 5) r^2 + 4 b^2 (2 l + 3)(2 l + 5)."""
    radius_squared = dx * dx + dy * dy + dz * dz
    return (16.0 * exponent ** 4 * radius_squared ** 2
            - 16.0 * exponent ** 3 * (2 * degree + 5) * radius_squared
            + 4.0 * exponent ** 2 * (2 * degree + 3) * (2 * degree + 5))


def reference_matrix(geometry, form="symmetric"):
    """Compute +(alpha^2/8) <A| del^4 |B> for all sixteen by sixteen
    pairs of solid harmonics at one geometry, by Gauss-Hermite
    quadrature.

    form="symmetric" integrates <del^2 A | del^2 B>.
    form="one-sided" lets all of del^4 act on whichever function has
    the smaller exponent, which stays accurate when the other
    exponent is very large (see the module docstring).
    """
    if form not in ("symmetric", "one-sided"):
        raise ValueError(f"unknown reference form: {form}")
    exponent_a, exponent_b, site_a, site_b = GEOMETRIES[geometry]
    site_a, site_b = np.array(site_a), np.array(site_b)

    # The product of the two Gaussians is a single Gaussian with the
    #   summed exponent, centred at the weighted mean of the two sites,
    #   times a constant that falls off with their separation.
    exponent_sum = exponent_a + exponent_b
    centre = (exponent_a * site_a + exponent_b * site_b) / exponent_sum
    separation_factor = np.exp(-exponent_a * exponent_b / exponent_sum
                               * np.sum((site_a - site_b) ** 2))

    # Gauss-Hermite nodes are for the weight exp(-t^2).  Substituting
    #   t = sqrt(exponent_sum) (x - centre) scales the nodes and gives
    #   one factor of 1/sqrt(exponent_sum) per axis.
    nodes, weights = np.polynomial.hermite.hermgauss(QUADRATURE_POINTS)
    axis_points = [centre[axis] + nodes / np.sqrt(exponent_sum)
                   for axis in range(3)]
    grid_x, grid_y, grid_z = np.meshgrid(*axis_points, indexing="ij")
    grid_weights = (weights[:, None, None] * weights[None, :, None]
                    * weights[None, None, :]
                    / exponent_sum ** 1.5 * separation_factor)

    # Positions measured from each of the two sites.
    from_a = (grid_x - site_a[0], grid_y - site_a[1], grid_z - site_a[2])
    from_b = (grid_x - site_b[0], grid_y - site_b[1], grid_z - site_b[2])

    # Choose the polynomial factor that accompanies each function.  In
    #   the symmetric form each carries the factor of one Laplacian.
    #   In the one-sided form the function with the smaller exponent
    #   carries the whole fourth-order factor and the other carries
    #   none.
    def no_factor(exponent, degree, dx, dy, dz):
        return 1.0

    if form == "symmetric":
        factor_a, factor_b = _laplacian_factor, _laplacian_factor
    elif exponent_b <= exponent_a:
        factor_a, factor_b = no_factor, _fourth_order_factor
    else:
        factor_a, factor_b = _fourth_order_factor, no_factor

    reference = np.zeros((16, 16))
    for row, (degree_a, harmonic_a) in enumerate(SOLID_HARMONICS):
        operated_a = harmonic_a(*from_a) * factor_a(
            exponent_a, degree_a, *from_a)
        for column, (degree_b, harmonic_b) in enumerate(SOLID_HARMONICS):
            operated_b = harmonic_b(*from_b) * factor_b(
                exponent_b, degree_b, *from_b)
            reference[row, column] = PAULI_PREFACTOR * np.sum(
                grid_weights * operated_a * operated_b)
    return reference


def _largest_relative_difference(matrix, reference):
    """The largest element-wise difference, as a fraction of the
    largest element of the reference."""
    return np.abs(matrix - reference).max() / np.abs(reference).max()


@pytest.mark.parametrize("form", ["symmetric", "one-sided"])
def test_general_position_matches_quadrature(kernel_elements, form):
    """All 256 elements for two sites in general position agree with
    the independent quadrature, in both forms of the reference.  The
    two forms are derived differently, so their agreeing with the
    kernel and with each other is what makes either trustworthy."""
    difference = _largest_relative_difference(
        kernel_elements[(1, FULL_SWITCH)], reference_matrix(1, form))
    assert difference < RELATIVE_TOLERANCE


def test_exchange_of_centres_gives_transpose(kernel_elements):
    """del^4 is Hermitian: exchanging the two functions transposes the
    matrix.  A kernel that treated its two arguments unequally in
    error would fail here even if a reference were unavailable."""
    forward = kernel_elements[(1, FULL_SWITCH)]
    exchanged = kernel_elements[(2, FULL_SWITCH)]
    difference = _largest_relative_difference(exchanged.T, forward)
    assert difference < RELATIVE_TOLERANCE


def test_every_shell_branch_matches_full_matrix(kernel_elements):
    """Each pair of shells is a separate branch of generated code in
    the kernel.  Every branch must return the same numbers as the
    corresponding block of the f-with-f matrix."""
    full = kernel_elements[(1, FULL_SWITCH)]
    scale = np.abs(full).max()
    for shell_a in range(4):
        for shell_b in range(4):
            switch = (1 << shell_a) + (16 << shell_b)
            rows, columns = NUM_HARMONICS[shell_a], NUM_HARMONICS[shell_b]
            block = kernel_elements[(1, switch)][:rows, :columns]
            difference = np.abs(block - full[:rows, :columns]).max()
            assert difference / scale < RELATIVE_TOLERANCE, (
                f"shell pair ({shell_a}, {shell_b}), switch {switch}")


def test_same_site_matches_quadrature(kernel_elements):
    """Both functions on one site: the case that gives the largest
    contributions in a real calculation."""
    difference = _largest_relative_difference(
        kernel_elements[(3, FULL_SWITCH)], reference_matrix(3))
    assert difference < RELATIVE_TOLERANCE


def test_narrow_with_broad_matches_quadrature(kernel_elements):
    """A very narrow Gaussian (exponent 1e6) paired with a broad one
    (0.2), as the basis of a heavy element pairs them.  Only the
    one-sided reference is accurate enough here; the symmetric one
    loses seven digits to cancellation (module docstring), and the
    tolerance is not to be loosened to accommodate it."""
    difference = _largest_relative_difference(
        kernel_elements[(4, FULL_SWITCH)],
        reference_matrix(4, "one-sided"))
    assert difference < RELATIVE_TOLERANCE
