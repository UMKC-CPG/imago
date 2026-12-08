## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the Boys function table that the integral generator
writes into gaussIntegrals.f90 (DESIGN 24; PSEUDOCODE 50.3 and 50.9
check 1).

What is being tested
--------------------
The Boys function of order N is

    F_N(T) = integral from 0 to 1 of t^(2N) exp(-T t^2) dt

Every integral of the engine that contains a 1/r potential needs it.
The generator (osrecurintg.py, with osrecurintgana.py) computes a
table of its values in fifty-digit decimal arithmetic and writes the
table into the Fortran routine "boys" as constant data.  This file
checks that table, in Python alone, against values obtained in ways
that share nothing with the generator's own method:

  - at T = 0 the exact value 1/(2N+1);
  - for order 0, the closed form with the standard library's error
    function, F_0(T) = (1/2) sqrt(pi/T) erf(sqrt(T));
  - for every order, a direct numerical integration of the defining
    integral in fifty-digit arithmetic (a Gauss-Legendre rule whose
    points are found here, not taken from any library).

It also checks that the text written for each value is the nearest
double-precision number to that value, and the generator's count of
orders and its estimate of the truncation.

The compiled routine
--------------------
The second half of this file checks the Fortran routine itself
(PSEUDOCODE 50.9 check 2).  The auxiliary program boysKernelTest
calls "boys" for a list of chosen arguments and six hundred scattered
ones and prints every order it receives; it judges nothing.  Each
printed value is compared here with the series

    F_N(T) = exp(-T) * sum over k of (2T)^k / [(2N+1)...(2N+2k+1)]

summed for that order on its own in sixty-digit arithmetic.  Every
term of the series is positive, so it loses no digits, and it is good
for any T; the direct integration used for the table needs ever more
points as T grows and is used here only to confirm the series.

The program is run with an explicit argument vector, shell=False
written out, and a program name that is a constant of this module.
If the program has not been built and installed, those tests are
SKIPPED with a reason that says so.
"""

import decimal
import math
import os
import subprocess
import sys
from decimal import Decimal

import pytest

SCRIPTS_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts")
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

import osrecurintgana as ana  # noqa: E402

pytestmark = pytest.mark.unit


# The settings the committed gaussIntegrals.f90 is generated with.
MAX_LAM = 3
BOYS_STEP = Decimal("0.05")
BOYS_END = Decimal("36")
BOYS_POWERS = 6

# Agreement required of a tabulated value, as a fraction of the value.
#   A double-precision number is good to 1.1e-16; the reference methods
#   below are good to far better than that except the error function
#   of the standard library, which is itself a double-precision result.
TABLE_TOLERANCE = 2.0e-16
ERF_TOLERANCE = 1.0e-15

# Points of the Gauss-Legendre rule of the reference integration.  A
#   rule of n points is exact for polynomials of degree 2n - 1; the
#   integrand is smooth, and 60 points give more than thirty digits for
#   every T and order of the table.
QUADRATURE_POINTS = 60
REFERENCE_DIGITS = 50


@pytest.fixture(scope="module")
def boys_table():
    """The generator's table for the default settings, as numbers."""
    text_table = ana.compute_boys_table(MAX_LAM, BOYS_STEP, BOYS_END,
                                        BOYS_POWERS)
    return [[fortran_to_float(text) for text in row] for row in text_table]


def fortran_to_float(text):
    """Read a Fortran double-precision constant as a Python float."""
    return float(text.replace("d", "e"))


@pytest.fixture(scope="module")
def legendre_rule():
    """Points and weights of a Gauss-Legendre rule on (0, 1), as Decimals.

    The points are the roots of the Legendre polynomial of degree n,
    found by Newton's method from the usual cosine first guess, all in
    fifty-digit arithmetic.  They are then moved from (-1, 1) to (0, 1).
    """
    n = QUADRATURE_POINTS
    points = []
    weights = []
    with decimal.localcontext() as context:
        context.prec = REFERENCE_DIGITS + 10
        for root_index in range(1, n + 1):
            x = Decimal(math.cos(math.pi * (root_index - 0.25) / (n + 0.5)))
            for _ in range(100):
                # The three-term recurrence for P_n(x), and from it the
                #   derivative P_n'(x).
                previous, current = Decimal(1), x
                for degree in range(2, n + 1):
                    previous, current = current, (
                        (2 * degree - 1) * x * current
                        - (degree - 1) * previous) / degree
                derivative = n * (x * current - previous) / (x * x - 1)
                step = current / derivative
                x = x - step
                if (abs(step) < Decimal(10) ** (-(REFERENCE_DIGITS + 5))):
                    break
            weight = 2 / ((1 - x * x) * derivative * derivative)
            points.append((x + 1) / 2)
            weights.append(weight / 2)
    return points, weights


def reference_boys(order, T, legendre_rule):
    """F_order(T) by direct integration of its definition, as a Decimal."""
    points, weights = legendre_rule
    with decimal.localcontext() as context:
        context.prec = REFERENCE_DIGITS + 10
        total = Decimal(0)
        for (t, weight) in zip(points, weights):
            total += weight * t ** (2 * order) * (-T * t * t).exp()
        return total


def test_number_of_orders():
    """Two f functions and one derivative need orders 0 to 7."""
    assert ana.boys_num_orders(0) == 2
    assert ana.boys_num_orders(3) == 8
    assert ana.boys_num_orders(4) == 10


def test_table_shape(boys_table):
    """One row for each tabulated T; one value for each tabulated order."""
    assert len(boys_table) == 721
    for row in boys_table:
        assert len(row) == ana.boys_num_orders(MAX_LAM) + BOYS_POWERS


def test_values_at_zero(boys_table):
    """At T = 0 the integral is that of t^(2N) alone: 1/(2N+1)."""
    for (order, value) in enumerate(boys_table[0]):
        assert value == 1.0 / (2 * order + 1)


def test_order_zero_against_error_function(boys_table):
    """Order 0 at every tabulated T against the closed form with erf."""
    for (point, row) in enumerate(boys_table[1:], start=1):
        T = float(point * BOYS_STEP)
        closed_form = 0.5 * math.sqrt(math.pi / T) * math.erf(math.sqrt(T))
        assert row[0] == pytest.approx(closed_form, rel=ERF_TOLERANCE)


def test_every_order_against_integration(boys_table, legendre_rule):
    """Every order, at a spread of tabulated T, against the integral.

    The spread takes the first points, the last, and every seventeenth
    between (17 shares no factor with the step count, so the points do
    not fall on round values of T alone).
    """
    chosen_points = sorted(set(
        [1, 2, 3, 720] + list(range(0, 721, 17))))
    for point in chosen_points:
        T = point * BOYS_STEP
        for (order, value) in enumerate(boys_table[point]):
            reference = reference_boys(order, T, legendre_rule)
            relative_error = abs(Decimal(value) / reference - 1)
            assert relative_error < TABLE_TOLERANCE, (
                f"order {order} at T = {T}: table {value!r}, "
                f"reference {reference}")


def test_fortran_text_round_trip():
    """The text of a value reads back as the nearest double to it."""
    with decimal.localcontext() as context:
        context.prec = 50
        for value in (Decimal(1) / 3, Decimal(1) / 15, Decimal("0.05"),
                      Decimal(36), Decimal("8.3563666940639372e-13")):
            text = ana.boys_fortran_text(value)
            assert "d" in text and "e" not in text
            assert fortran_to_float(text) == float(value)
    assert ana.boys_fortran_text(Decimal(1) / 3) == "3.3333333333333331d-01"


def test_truncation_estimate():
    """(step/2)^(p+1) / (p+1)!; 1.2e-15 for the default settings."""
    assert ana.boys_truncation(BOYS_STEP, BOYS_POWERS) == pytest.approx(
        0.025 ** 7 / 5040.0)
    assert ana.boys_truncation(BOYS_STEP, BOYS_POWERS) < 1.3e-15
    assert ana.boys_truncation(Decimal("0.2"), 3) == pytest.approx(
        0.1 ** 4 / 24.0)


def test_other_settings_change_the_shape():
    """The table follows the settings and the angular momentum."""
    table = ana.compute_boys_table(2, Decimal("0.1"), Decimal("12"), 8)
    assert len(table) == 121
    assert len(table[0]) == ana.boys_num_orders(2) + 8
    # The last row is T = 12; its order 0 against the closed form.
    closed_form = 0.5 * math.sqrt(math.pi / 12.0) * math.erf(math.sqrt(12.0))
    assert fortran_to_float(table[120][0]) == pytest.approx(
        closed_form, rel=ERF_TOLERANCE)


# ---------------------------------------------------------------------
# The compiled routine (PSEUDOCODE 50.9 check 2).
# ---------------------------------------------------------------------

# The one program this module is allowed to start.
KERNEL_TEST_PROGRAM = "boysKernelTest"

# The number of orders the routine returns, and the number of arguments
#   the program calls it with (24 chosen and 600 scattered).
NUM_ORDERS = 8
NUM_ARGUMENTS = 24 + 600

# Agreement required of the compiled routine, as a fraction of the
#   value.  The routine's own truncation is 1.2e-15 and its arithmetic
#   adds a few rounding errors; 1e-14 leaves room for a different
#   compiler's arithmetic without admitting a real defect (the routine
#   this one replaced was wrong by 4e-9 to 1e-6).
ROUTINE_TOLERANCE = 1.0e-14

# Digits of the reference series.
SERIES_DIGITS = 60


def series_boys(order, T):
    """F_order(T) from the series, for that order alone, as a Decimal.

    T is a Decimal.  Every term is positive.  The ratio of one term to
    the one before is 2T/(2*order + 2k + 1), which falls below one half
    once k exceeds 2T, so the loop ends.
    """
    with decimal.localcontext() as context:
        context.prec = SERIES_DIGITS
        negligible = Decimal(10) ** (-(SERIES_DIGITS - 5))
        term = Decimal(1) / (2 * order + 1)
        total = term
        k = 0
        while True:
            k += 1
            term = term * 2 * T / (2 * order + 2 * k + 1)
            total += term
            if (term < total * negligible):
                break
        return (-T).exp() * total


def _program_path():
    """Return the full path of the installed test program, or None if
    it cannot be found.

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
def routine_values():
    """Run the test program once and return its output as a list of
    (T, order, value), with T and value the exact double-precision
    numbers the program printed."""
    program_path = _program_path()
    if program_path is None:
        pytest.skip(
            f"{KERNEL_TEST_PROGRAM} is not installed in $IMAGO_BIN or "
            "$IMAGO_DIR/bin; build and install the auxiliary programs "
            "to run the tests of the compiled Boys function routine.")
    completed = subprocess.run(
        [program_path], shell=False, capture_output=True, text=True,
        check=True)
    values = []
    for line in completed.stdout.splitlines():
        fields = line.split()
        values.append((float(fields[0]), int(fields[1]), float(fields[2])))
    return values


def test_series_reference_matches_integration(legendre_rule):
    """The reference of the routine tests against the integral itself,
    at arguments where the integration is known to be good."""
    for T in (Decimal("0.3"), Decimal("7.35"), Decimal("36")):
        for order in range(NUM_ORDERS):
            ratio = series_boys(order, T) / reference_boys(
                order, T, legendre_rule)
            assert abs(ratio - 1) < Decimal("1e-25")


def test_routine_returns_every_order(routine_values):
    """Eight orders for each argument, and none left unset.  (The
    program fills the array with -1 before each call.)"""
    assert len(routine_values) == NUM_ARGUMENTS * NUM_ORDERS
    for (T, order, value) in routine_values:
        assert value > 0.0, f"order {order} at T = {T!r} was not set"


def test_routine_at_zero(routine_values):
    """At T = 0 the routine returns 1/(2N+1) to the last bit or two."""
    at_zero = [(order, value) for (T, order, value) in routine_values
               if T == 0.0]
    assert len(at_zero) == NUM_ORDERS
    for (order, value) in at_zero:
        assert value == pytest.approx(1.0 / (2 * order + 1), rel=3.0e-16)


def test_routine_matches_series(routine_values):
    """Every printed value against the sixty-digit series."""
    worst = (Decimal(0), None, None)
    for (T, order, value) in routine_values:
        reference = series_boys(order, Decimal(T))
        relative_error = abs(Decimal(value) / reference - 1)
        if (relative_error > worst[0]):
            worst = (relative_error, T, order)
    assert worst[0] < ROUTINE_TOLERANCE, (
        f"largest relative error {worst[0]:.2e} at T = {worst[1]!r}, "
        f"order {worst[2]}")


def test_orders_decrease_with_order(routine_values):
    """For T > 0 the integrand of a higher order is smaller at every
    point, so F_0 > F_1 > ... > F_7: a check that needs no reference."""
    by_argument = {}
    for (T, order, value) in routine_values:
        by_argument.setdefault(T, {})[order] = value
    for (T, values) in by_argument.items():
        for order in range(NUM_ORDERS - 1):
            assert values[order] > values[order + 1], (
                f"T = {T!r}: order {order} is not above order {order + 1}")
