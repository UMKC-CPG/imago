## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the Darwin correction module, O_Darwin
(DESIGN 16.4 to 16.6 and 16.13 checks 4 and 5; PSEUDOCODE 42.10).

What is being tested
--------------------
The scalar-relativistic Hamiltonian adds to the potential energy V the
Darwin term, +(alpha^2/8) del^2 V.  The engine builds that addition
one potential type at a time, as coefficients on the type's Gaussians
exp(-a_j r^2), in three parts:

    nuclear               +(alpha^2/8) 4 pi Z delta(r), with the delta
                          function replaced by the type's sharpest
                          Gaussian scaled to unit volume
    Coulomb               -(alpha^2/8) 4 pi rho(r), exact in the
                          Gaussian representation
    exchange-correlation  (alpha^2/8) times the Laplacian of the fitted
                          potential, projected back onto the Gaussians

The auxiliary program darwinTest reads one potential type from standard
input, calls the module, and prints what came back.  This file supplies
inputs with known answers and compares.

The quantity most tests compare
-------------------------------
What the Hamiltonian needs from the Darwin term is its integral
against products of orbitals, not its value at a point.  The tests
therefore compare

    T(b) = integral over all space of exp(-b r^2) * (the correction)

for a range of exponents b.  For a correction given as coefficients
d_j this is a closed-form sum, sum_j d_j (pi / (a_j + b))^(3/2).

Why the "true" value never differentiates anything
--------------------------------------------------
For the exchange-correlation part the truth is the integral of
exp(-b r^2) against the Laplacian of the potential.  Two integrations
by parts move the Laplacian onto the Gaussian, whose Laplacian is
known exactly:

    integral of exp(-b r^2) * del^2 V
        = integral of V * (4 b^2 r^2 - 6 b) exp(-b r^2)

The right side uses the numerical potential itself, so no derivative
of numerical data is ever taken.

A known limit, and how these tests record it
--------------------------------------------
The exchange-correlation part is only as good as the fitted potential
near the nucleus, and that depends on how many Gaussians the element's
potential has and how closely their exponents are spaced.  Lead (42
Gaussians, neighbouring exponents a factor of 1.6 apart) is accurate
to a fraction of a percent.  Oxygen, carbon and hydrogen (16, 16 and
6 Gaussians, factors of 2.7 to 5.5 apart) are not: the Laplacian of
the fit is itself wrong against narrow test functions, and nothing
done after the fit can repair that.  The engine computes the part for
every element regardless, by a decision recorded in DESIGN 16.15, and
DESIGN 16.5 holds the measurements.

Three tests carry that record:

  * lead is held to a strict 2 % of the truth;
  * oxygen is given the same strict test and is EXPECTED TO FAIL it.
    The expectation is strict, so if oxygen ever passes the run
    reports an error.  That is deliberate.  It means an improvement
    to the form of the potential cannot go unnoticed: when it
    happens, change the oxygen case into an ordinary passing one;
  * for four elements the error is measured as a fraction of the
    nuclear part of the Darwin term, which is what matters to a
    calculation, and held below about twice the value found.  Those
    bounds guard against the error growing.  They are not statements
    that the error is acceptable.

To see where a fit stops being good enough, run this file with the
printed output shown (pytest -s).  The four-element test prints, for
every test exponent, the true integral and the ratios to it of the
fit alone and of the projection.  A ratio of 1 is perfect.  The
exponent at which the "fit alone" column leaves 1 is the tightness
of test function beyond which that element's potential cannot be
trusted, and it is the number to watch when the potential's form is
being improved.

The control
-----------
The engine used to obtain the exchange-correlation part by evaluating
the Laplacian on a radial grid and fitting it.  That method is
reproduced here and must FAIL the comparison that the module passes.
A test that cannot fail tests nothing; the control is what shows this
one can.

The program is started the one way ARCHITECTURE 13 allows: a list
argument vector, shell=False written out, a program name that is a
constant of this module, and the data for the program written to a
file and passed as its standard input.  If the program has not been
built and installed, the tests are SKIPPED with a reason that says so.
"""

import os
import subprocess

import numpy as np
import pytest

pytestmark = pytest.mark.unit


# The one program this module is allowed to start.
DARWIN_TEST_PROGRAM = "darwinTest"

# alpha^2 / 8 in Hartree atomic units.  The same number as
#   pauliPrefactor in src/constants.f90, written here independently.
FINE_STRUCTURE = 7.2973525693e-3
PAULI_PREFACTOR = FINE_STRUCTURE ** 2 / 8.0

# Agreement required between the projected exchange-correlation part
#   and the truth, as a fraction of the truth.  The experiment recorded
#   in DESIGN 16.5 found 0.6 % for lead.  This is NOT to be loosened to
#   make a failure pass.
REAL_POTENTIAL_TOLERANCE = 0.02

# The control must miss by more than this many times the tolerance.
CONTROL_FAILURE_FACTOR = 10.0

## Upper bounds on the largest error of the exchange-correlation part
##   as a fraction of the nuclear part of the Darwin term, by element.
##   Each is about twice the value measured on 2026-11-29 (DESIGN 16.5):
##
##     element   measured    bound
##     pb        0.00009     0.0002
##     o         0.0074      0.015
##     c         0.029       0.06
##     h         0.083       0.17
##
##   They guard against the error GROWING.  They are not statements
##   that the error is acceptable, and they are not to be raised to
##   make a failure pass.  If the potential's form is improved they
##   should be LOWERED to about twice the new measurements.
WHOLE_TERM_ERROR_BOUND = {"pb": 2.0e-4, "o": 0.015, "c": 0.06, "h": 0.17}


# ------------------------------------------------------------------ #
#                 Running the program and reading it                  #
# ------------------------------------------------------------------ #

def _program_path():
    """Return the full path of the installed Darwin test program, or
    None if it cannot be found.  The directory of installed programs
    is $IMAGO_BIN when set and $IMAGO_DIR/bin otherwise."""
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, DARWIN_TEST_PROGRAM)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


@pytest.fixture(scope="module")
def darwin_program():
    """The path of the Darwin test program; skips the module's tests,
    visibly, when the program is not installed."""
    program_path = _program_path()
    if program_path is None:
        pytest.skip(
            f"{DARWIN_TEST_PROGRAM} is not installed in $IMAGO_BIN or "
            "$IMAGO_DIR/bin; build and install the auxiliary programs "
            "to run the Darwin module tests.")
    return program_path


def _number_line(values):
    """One line of input: numbers written with 17 significant digits,
    each rebuilt from a float so that only numbers can appear."""
    return " ".join(repr(float(value)) for value in values) + "\n"


def run_darwin(program_path, work_directory, alphas, nuc_charge,
               core_rho, vale_rho, exch_corr_by_spin):
    """Run darwinTest for one potential type and return its output as
    a dictionary keyed by the labels the program prints."""
    num_terms = len(alphas)
    num_spin = len(exch_corr_by_spin)
    input_path = os.path.join(work_directory, "darwin_test_input.dat")
    with open(input_path, "w") as input_file:
        input_file.write(
            f"{int(num_terms)} {float(nuc_charge)!r} {int(num_spin)}\n")
        input_file.write(_number_line(alphas))
        input_file.write(_number_line(core_rho))
        input_file.write(_number_line(vale_rho))
        for exch_corr in exch_corr_by_spin:
            input_file.write(_number_line(exch_corr))

    with open(input_path, "r") as input_file:
        completed = subprocess.run(
            [program_path], shell=False, stdin=input_file,
            capture_output=True, text=True, check=True)

    # The output is a sequence of blocks: a label line, then numbers.
    blocks = {}
    current_label = None
    for line in completed.stdout.splitlines():
        fields = line.split()
        if not fields:
            continue
        try:
            value = float(fields[0])
        except ValueError:
            current_label = " ".join(fields)
            blocks[current_label] = []
            continue
        blocks[current_label].append(value)
    return {label: np.array(values) for label, values in blocks.items()}


# ------------------------------------------------------------------ #
#                       Arithmetic of the tests                       #
# ------------------------------------------------------------------ #

def geometric_exponents(smallest, largest, count):
    """The exponents of a potential type: a geometric series from the
    smallest to the largest, as the engine builds them."""
    return smallest * (largest / smallest) ** (
        np.arange(count) / (count - 1))


def integral_against_gaussian(coeffs, alphas, test_exponent):
    """T(b): the integral over all space of exp(-b r^2) against a sum
    of Gaussians with the given coefficients."""
    return np.sum(coeffs * (np.pi / (alphas + test_exponent)) ** 1.5)


def no_charge(alphas):
    """A density of zero, for tests that do not concern the Coulomb
    part."""
    return np.zeros(len(alphas))


# ------------------------------------------------------------------ #
#                Lead and oxygen from the atomic databases            #
# ------------------------------------------------------------------ #

def _potential_file_lines(element, data_directory):
    """The lines of an element's entry in the potential database."""
    pot_path = os.path.join(data_directory, "atomicPDB", element, "pot1")
    with open(pot_path, "r") as pot_file:
        return [line.strip() for line in pot_file]


def _potential_exponents(element, data_directory):
    """Read the number of potential Gaussians of an element and their
    smallest and largest exponents from the potential database, and
    return the geometric series."""
    lines = _potential_file_lines(element, data_directory)
    count = int(lines[lines.index("NUM_ALPHAS") + 1])
    smallest, largest = (float(text) for text in
                         lines[lines.index("ALPHAS") + 1].split())
    return geometric_exponents(smallest, largest, count)


def _nuclear_charge(element, data_directory):
    """Read the nuclear charge of an element from the potential
    database.  It is the first number on the line that follows the
    label NUCLEAR_CHARGE__ALPHA."""
    lines = _potential_file_lines(element, data_directory)
    return float(
        lines[lines.index("NUCLEAR_CHARGE__ALPHA") + 1].split()[0])


def _atomic_exchange_potential(element, data_directory):
    """Return (radius, exchange potential, volume weight) on the
    atom's own radial mesh.

    The basis database stores, for each radius, 4 pi r^2 times the
    electron density of the isolated atom in its second column (it
    integrates to the number of electrons).  The local exchange
    potential of that density is -(3 rho / pi)^(1/3).  It stands in
    for the exchange-correlation potential: it has the same cusp at
    the nucleus and the same shell structure, which is what makes
    the fit near the nucleus imperfect.
    """
    rho_path = os.path.join(data_directory, "atomicBDB", element,
                            "numericalRho.dat")
    table = np.loadtxt(rho_path)
    radius = table[:, 0]
    density = table[:, 1] / (4.0 * np.pi * radius ** 2)
    occupied = density > 1.0e-12
    radius, density = radius[occupied], density[occupied]
    exchange_potential = -(3.0 * density / np.pi) ** (1.0 / 3.0)
    volume_weight = 4.0 * np.pi * radius ** 2 * np.gradient(radius)
    return radius, exchange_potential, volume_weight


def _fit_with_gaussians(radius, values, volume_weight, alphas):
    """Fit numerical values with the given Gaussians by least squares
    weighted by volume, and return the coefficients.  Each column is
    scaled to unit length first, which keeps the least-squares solve
    well behaved when neighbouring Gaussians look alike."""
    gaussians = np.exp(-np.outer(radius ** 2, alphas))
    column_length = np.sqrt(
        (gaussians ** 2 * volume_weight[:, None]).sum(axis=0))
    design = gaussians / column_length * np.sqrt(volume_weight)[:, None]
    scaled, *_ = np.linalg.lstsq(
        design, values * np.sqrt(volume_weight), rcond=1.0e-13)
    return scaled / column_length


def _true_integral(radius, potential, volume_weight, test_exponent):
    """The Darwin integral T(b) of the numerical potential, by the
    integration by parts described in the module docstring."""
    laplacian_of_gaussian = (
        (4.0 * test_exponent ** 2 * radius ** 2 - 6.0 * test_exponent)
        * np.exp(-test_exponent * radius ** 2))
    return PAULI_PREFACTOR * np.sum(
        potential * laplacian_of_gaussian * volume_weight)


def _test_exponents(alphas):
    """Exponents b from 0.3 upward in steps of a factor of 3, kept
    below 1e6 and inside the element's own range of exponents."""
    exponents = []
    exponent = 0.3
    while exponent <= min(1.0e6, alphas[-1]):
        if exponent >= alphas[0]:
            exponents.append(exponent)
        exponent *= 3.0
    return exponents


@pytest.fixture(scope="module")
def atomic_case():
    """A factory: atomic_case('pb') returns the element's potential
    exponents, its numerical exchange potential on the atomic mesh,
    and the Gaussian fit of that potential.  Skips when the databases
    are not available."""
    data_directory = os.environ.get("IMAGO_DATA")
    if not data_directory:
        pytest.skip("IMAGO_DATA is not set; the atomic databases are "
                    "needed for the real-potential Darwin tests.")
    cache = {}

    def build(element):
        if element not in cache:
            alphas = _potential_exponents(element, data_directory)
            radius, potential, volume_weight = _atomic_exchange_potential(
                element, data_directory)
            fit_coeffs = _fit_with_gaussians(
                radius, potential, volume_weight, alphas)
            cache[element] = (alphas, radius, potential, volume_weight,
                              fit_coeffs)
        return cache[element]

    # The nuclear charge is looked up separately, by the one test that
    #   needs it, so that the tuple the other tests unpack stays as it
    #   is.
    build.nuclear_charge = lambda element: _nuclear_charge(
        element, data_directory)
    return build


def _integral_of_fit_alone(fit_coeffs, alphas, test_exponent):
    """T(b) for the exact Laplacian of the Gaussian fit, with no
    projection: for each fitted Gaussian the integral of exp(-b r^2)
    against its Laplacian is -6 a b / (a + b) * (pi / (a + b))^(3/2).
    Comparing this with the truth shows how good the FIT is, apart
    from anything the module does with it."""
    return PAULI_PREFACTOR * np.sum(
        fit_coeffs * (-6.0 * alphas * test_exponent
                      / (alphas + test_exponent))
        * (np.pi / (alphas + test_exponent)) ** 1.5)


def _largest_relative_error(coeffs, alphas, radius, potential,
                            volume_weight):
    """The largest |T_from_coefficients(b) / T_true(b) - 1| over the
    test exponents."""
    errors = []
    for test_exponent in _test_exponents(alphas):
        truth = _true_integral(radius, potential, volume_weight,
                               test_exponent)
        found = integral_against_gaussian(coeffs, alphas, test_exponent)
        errors.append(abs(found / truth - 1.0))
    return max(errors)


def _grid_fit_of_laplacian(alphas, fit_coeffs):
    """The method the engine used to contain, reproduced as a control.

    Evaluate the Laplacian of the fitted potential on a radial grid of
    300 points reaching 4 Bohr, replace the value at r = 0 by a linear
    extrapolation from the next two points, and choose the Gaussian
    coefficients that best match the grid values.  The Laplacian and
    its sign are the correct ones, so that the only thing under test
    is the grid-and-fit procedure itself.
    """
    match_range, num_points, smallest_step = 4.0, 300, 1.0e-2
    growth = np.log(match_range / smallest_step + 1.0) / (num_points - 1)
    grid = smallest_step * (np.exp(np.arange(num_points) * growth) - 1.0)
    gauss_exponent = np.outer(grid ** 2, alphas)
    gaussians = np.exp(-gauss_exponent)

    laplacian = (np.where(gauss_exponent <= 50.0, gaussians, 0.0)
                 * (2.0 * alphas * (2.0 * gauss_exponent - 3.0))
                 ) @ fit_coeffs
    laplacian[0] = laplacian[1] - (laplacian[2] - laplacian[1]) / (
        grid[2] - grid[1]) * grid[1]

    # The normal equations, with the squared half-interval weights the
    #   removed routine used.
    weight_squared = (0.5 * np.diff(grid)) ** 2
    pair_sum = gaussians[:-1] + gaussians[1:]
    matrix = pair_sum.T @ (pair_sum * weight_squared[:, None])
    right_side = pair_sum.T @ (
        (laplacian[:-1] + laplacian[1:]) * weight_squared)
    return PAULI_PREFACTOR * np.linalg.solve(matrix, right_side)


# ------------------------------------------------------------------ #
#                              The tests                              #
# ------------------------------------------------------------------ #

def test_nuclear_part_is_a_unit_volume_gaussian(darwin_program, tmp_path):
    """The nuclear part sits on the sharpest Gaussian alone, with the
    coefficient that gives it the volume integral of the delta
    function it stands in for: (alpha^2/8) 4 pi Z."""
    alphas = geometric_exponents(0.2, 1.0e6, 12)
    nuc_charge = 26.0
    result = run_darwin(darwin_program, str(tmp_path), alphas, nuc_charge,
                        no_charge(alphas), no_charge(alphas),
                        [no_charge(alphas)])
    nuclear = result["darwinNuc"]

    assert np.all(nuclear[:-1] == 0.0)
    expected = (PAULI_PREFACTOR * 4.0 * np.pi * nuc_charge
                * (alphas[-1] / np.pi) ** 1.5)
    assert nuclear[-1] == pytest.approx(expected, rel=1.0e-13)
    assert nuclear[-1] > 0.0

    volume_integral = np.sum(nuclear * (np.pi / alphas) ** 1.5)
    assert volume_integral == pytest.approx(
        PAULI_PREFACTOR * 4.0 * np.pi * nuc_charge, rel=1.0e-13)


def test_coulomb_part_is_minus_four_pi_times_density(darwin_program,
                                                     tmp_path):
    """Poisson's equation gives the Coulomb part exactly: each
    coefficient is -(alpha^2/8) 4 pi times the density coefficient,
    so a positive density gives a negative correction.  The core and
    valence densities are treated alike."""
    alphas = geometric_exponents(0.2, 1.0e6, 12)
    core_rho = np.linspace(0.5, 6.0, 12)
    vale_rho = np.linspace(2.0, 0.1, 12)
    result = run_darwin(darwin_program, str(tmp_path), alphas, 8.0,
                        core_rho, vale_rho, [no_charge(alphas)])

    assert result["darwinCore"] == pytest.approx(
        -PAULI_PREFACTOR * 4.0 * np.pi * core_rho, rel=1.0e-13)
    assert result["darwinVale"] == pytest.approx(
        -PAULI_PREFACTOR * 4.0 * np.pi * vale_rho, rel=1.0e-13)
    assert np.all(result["darwinCore"] < 0.0)
    assert np.all(result["darwinVale"] < 0.0)


def test_exchange_part_of_one_gaussian(darwin_program, tmp_path):
    """A potential of ONE Gaussian has a Laplacian whose integral
    against exp(-b r^2) is known in closed form.  The projected
    correction must reproduce it at each of the type's own exponents,
    and it must be negative for a positive coefficient: the Laplacian
    of a Gaussian is negative at its centre.  This fixes both the
    sign and the operator (the Laplacian, not the radial second
    derivative, which would give a different number)."""
    alphas = geometric_exponents(0.3, 1.0e4, 12)
    chosen_term, coefficient = 5, 1.7
    exch_corr = np.zeros(12)
    exch_corr[chosen_term] = coefficient
    result = run_darwin(darwin_program, str(tmp_path), alphas, 1.0,
                        no_charge(alphas), no_charge(alphas), [exch_corr])
    assert result["info 1"][0] == 0

    chosen_alpha = alphas[chosen_term]
    expected = np.array([
        PAULI_PREFACTOR * coefficient
        * (-6.0 * chosen_alpha * test_exponent
           / (chosen_alpha + test_exponent))
        * (np.pi / (chosen_alpha + test_exponent)) ** 1.5
        for test_exponent in alphas])
    found = np.array([
        integral_against_gaussian(result["darwinExch 1"], alphas,
                                  test_exponent)
        for test_exponent in alphas])

    assert np.all(expected < 0.0)
    assert np.abs(found - expected).max() < 1.0e-8 * np.abs(expected).max()


@pytest.mark.parametrize("element", [
    "pb",
    pytest.param("o", marks=pytest.mark.xfail(
        strict=True,
        reason="Known limit (DESIGN 16.5): oxygen's 16-Gaussian "
               "potential is too coarse near the nucleus for the "
               "exchange-correlation Darwin part to be accurate.  If "
               "this starts to PASS, the potential's form has been "
               "improved: make oxygen an ordinary passing case and "
               "lower WHOLE_TERM_ERROR_BOUND.")),
])
def test_exchange_part_of_a_real_potential(darwin_program, tmp_path,
                                           atomic_case, element):
    """The exchange potential of a real atom, fitted with the
    element's own potential Gaussians, projected by the module, and
    compared with the truth obtained from the numerical potential
    without differentiating it.  Lead must agree to 2 %.  Oxygen is
    expected not to, and is marked so; see the module docstring."""
    alphas, radius, potential, volume_weight, fit_coeffs = atomic_case(
        element)
    result = run_darwin(darwin_program, str(tmp_path), alphas, 1.0,
                        no_charge(alphas), no_charge(alphas), [fit_coeffs])
    assert result["info 1"][0] == 0

    error = _largest_relative_error(result["darwinExch 1"], alphas,
                                    radius, potential, volume_weight)
    print(f"\n{element}: largest relative error of the projected "
          f"exchange part = {error:.3e}; projection mismatch = "
          f"{result['projectionMismatch 1'][0]:.3e}")
    assert error < REAL_POTENTIAL_TOLERANCE


@pytest.mark.parametrize("element", ["pb", "o", "c", "h"])
def test_exchange_error_against_whole_darwin_term(
        darwin_program, tmp_path, atomic_case, element):
    """How large a mistake in the whole Darwin term can the
    exchange-correlation part be responsible for?

    For each test exponent b the error of the projected exchange part
    is divided by the integral of the NUCLEAR part at the same b,
    with the nuclear part computed by the module for the element's
    own nuclear charge.  The nuclear part dominates the Darwin term,
    so this ratio is the error in the term as a whole.

    The largest ratio is held below a bound of about twice the value
    measured when the module was written.  The bound guards against
    the error growing; it does not say the error is acceptable.

    The test also prints the diagnostic table that DESIGN 16.5 points
    to: for each b, the true integral, and the ratios to it of the
    fit alone and of the projection.  Run with "pytest -s" to see it.
    """
    alphas, radius, potential, volume_weight, fit_coeffs = atomic_case(
        element)
    result = run_darwin(
        darwin_program, str(tmp_path), alphas,
        atomic_case.nuclear_charge(element), no_charge(alphas),
        no_charge(alphas), [fit_coeffs])
    assert result["info 1"][0] == 0

    print(f"\n{element}: {len(alphas)} Gaussians, neighbouring exponents "
          f"a factor of {alphas[1] / alphas[0]:.2f} apart, projection "
          f"mismatch {result['projectionMismatch 1'][0]:.3f}")
    print("        b      true integral   fit alone   projection"
          "   error / nuclear")
    largest_ratio = 0.0
    for test_exponent in _test_exponents(alphas):
        truth = _true_integral(radius, potential, volume_weight,
                               test_exponent)
        from_fit = _integral_of_fit_alone(fit_coeffs, alphas,
                                          test_exponent)
        from_projection = integral_against_gaussian(
            result["darwinExch 1"], alphas, test_exponent)
        nuclear = integral_against_gaussian(
            result["darwinNuc"], alphas, test_exponent)
        ratio = abs(from_projection - truth) / abs(nuclear)
        largest_ratio = max(largest_ratio, ratio)
        print(f"  {test_exponent:9.1e} {truth:14.4e} "
              f"{from_fit / truth:11.4f} {from_projection / truth:12.4f} "
              f"{ratio:14.2e}")
    print(f"  largest error as a fraction of the nuclear part: "
          f"{largest_ratio:.2e}  (bound "
          f"{WHOLE_TERM_ERROR_BOUND[element]:.1e})")
    assert largest_ratio < WHOLE_TERM_ERROR_BOUND[element]


def test_grid_fit_control_fails(atomic_case):
    """The control.  The grid evaluation and fit that the engine used
    to contain, given the correct sign and the correct Laplacian, must
    miss the truth for lead by far more than the tolerance the module
    is held to.  This is what shows that the comparison above is
    capable of failing."""
    alphas, radius, potential, volume_weight, fit_coeffs = atomic_case("pb")
    grid_fit_coeffs = _grid_fit_of_laplacian(alphas, fit_coeffs)
    error = _largest_relative_error(grid_fit_coeffs, alphas, radius,
                                    potential, volume_weight)
    print(f"\npb: largest relative error of the grid-fit control = "
          f"{error:.3e}")
    assert error > CONTROL_FAILURE_FACTOR * REAL_POTENTIAL_TOLERANCE


def test_two_equal_spins_give_equal_parts(darwin_program, tmp_path):
    """A spin-polarized call in which both spin directions carry the
    same exchange-correlation potential must return the same
    correction for both, identical to the unpolarized result.  Each
    spin direction is handled by its own call with its own
    coefficients; nothing is shared or halved between them."""
    alphas = geometric_exponents(0.3, 1.0e5, 14)
    exch_corr = -np.linspace(1.0, 30.0, 14)
    one_spin = run_darwin(darwin_program, str(tmp_path), alphas, 1.0,
                          no_charge(alphas), no_charge(alphas),
                          [exch_corr])
    two_spins = run_darwin(darwin_program, str(tmp_path), alphas, 1.0,
                           no_charge(alphas), no_charge(alphas),
                           [exch_corr, exch_corr])

    assert np.array_equal(two_spins["darwinExch 1"],
                          two_spins["darwinExch 2"])
    assert np.array_equal(two_spins["darwinExch 1"],
                          one_spin["darwinExch 1"])
    assert (two_spins["projectionMismatch 1"][0]
            == two_spins["projectionMismatch 2"][0])


def test_projection_mismatch_is_reported(darwin_program, tmp_path,
                                         atomic_case):
    """The built-in safeguard number is zero or more whenever the
    solve succeeds.  Its value for a one-Gaussian potential and for
    the two real atoms is printed, so that its ordinary size is on
    record before any threshold for it is discussed."""
    alphas = geometric_exponents(0.3, 1.0e4, 12)
    exch_corr = np.zeros(12)
    exch_corr[5] = 1.7
    result = run_darwin(darwin_program, str(tmp_path), alphas, 1.0,
                        no_charge(alphas), no_charge(alphas), [exch_corr])
    mismatches = {"one Gaussian": result["projectionMismatch 1"][0]}

    for element in ("pb", "o"):
        element_alphas, _, _, _, fit_coeffs = atomic_case(element)
        result = run_darwin(
            darwin_program, str(tmp_path), element_alphas, 1.0,
            no_charge(element_alphas), no_charge(element_alphas),
            [fit_coeffs])
        mismatches[element] = result["projectionMismatch 1"][0]

    print()
    for label, mismatch in mismatches.items():
        print(f"projection mismatch, {label}: {mismatch:.3e}")
        assert mismatch >= 0.0
