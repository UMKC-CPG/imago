## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for basisContract, the program that makes atomic basis
functions by solving the atom in a list of Gaussians (DESIGN 25;
PSEUDOCODE 51.12).

What basisContract does
-----------------------
It takes the potential of a neutral atom, already fitted with
Gaussians, and solves the one-electron equation of the atom in a
fixed list of Gaussian functions.  The solutions are the basis
functions.  The input value EQUATION chooses the equation:

    schroedinger   non-relativistic (what the older program
                   "contract" does)
    dirac          the Dirac equation; separate solutions for the two
                   values of the total angular momentum j of each
                   orbital
    scalar         relativistic, with the dependence on the direction
                   of the spin averaged out
    dirac_high_j   the Dirac equation for j = l + 1/2 only

What is tested here, and against what
-------------------------------------
Each check compares the program with something that shares as little
with it as possible.

  A  Every radial integral of the program against numerical
     integration.  (Made by the compiled program radialIntegralTest;
     this file judges the largest difference it reports.)
  B  The same integrals against the engine's own generated integral
     routines, called with every centre at one point.
  C  For silicon, EQUATION schroedinger against the program
     "contract" on the same input: the same energies and, up to the
     sign of each function, the same basis file.
  D  The limit of slow electrons.  The Dirac equation contains the
     speed of light c, and with c infinite it is the Schroedinger
     equation.  The difference between a relativistic energy and the
     Schroedinger energy is proportional to 1/c^2, so each doubling
     of c must make it four times smaller.  The input value
     LIGHT_SPEED_FACTOR, which multiplies c, exists for this test.
  E  One electron and a bare nucleus, for which the energies of the
     Dirac equation are known in closed form.

Why check D doubles c only up to a factor of 16
-----------------------------------------------
The matrix problem of the Dirac equation has, beside the solutions
wanted (energies near zero), an equal number of negative-energy
solutions near -2c^2, which is -37558 Hartree at the true speed of
light.  An eigenvalue routine finds every energy of a matrix to
about sixteen digits of the LARGEST one, so the wanted energies
carry an error near 4e-12 Hartree.  Multiply c by 100 and the
largest energy is ten thousand times greater, the error is 4e-8,
and the differences this check measures (as small as 1e-7 by then)
are lost in it.  Up to a factor of 16 they stay far above it.

How the programs are run
------------------------
This module starts three programs and no others; their names are
constants below, and a name is checked against that set before it is
joined to a directory.  Each is started with an explicit list of
arguments and shell=False written out.  basisContract and contract
read files of fixed names from the directory they are started in, so
every run gets a fresh directory from pytest and nothing is written
into the source tree or the installed database.

The programs are looked for in $IMAGO_BIN, or in $IMAGO_DIR/bin when
that is not set (the rule imago.py uses).  The silicon input is taken
from $IMAGO_DATA/atomicBDB/si.  A test whose program or input cannot
be found is SKIPPED with a reason that says which.
"""

import math
import os
import shutil
import subprocess
import sys
import tomllib

import pytest

# The one reader of basis files lives in basisQuality.py; these tests
#   read waveFn.dat through it and keep no reader of their own.
SCRIPTS_DIR = os.path.join(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__))), 'scripts')
if SCRIPTS_DIR not in sys.path:
    sys.path.insert(0, SCRIPTS_DIR)

import basisQuality  # noqa: E402

pytestmark = [pytest.mark.fortran, pytest.mark.integration]


# ---------------------------------------------------------------------
# The programs this module may start.
# ---------------------------------------------------------------------

INTEGRAL_TEST_PROGRAM = "radialIntegralTest"
BASIS_CONTRACT_PROGRAM = "basisContract"
CONTRACT_PROGRAM = "contract"
ALLOWED_PROGRAMS = frozenset(
    [INTEGRAL_TEST_PROGRAM, BASIS_CONTRACT_PROGRAM, CONTRACT_PROGRAM])

# The four equations, as basisContract.dat names them.
EQUATION_NAMES = ("schroedinger", "scalar", "dirac", "dirac_high_j")


# ---------------------------------------------------------------------
# Limits.  Each was set from the first run of the check (PSEUDOCODE
#   51.12 records the values that run gave).
# ---------------------------------------------------------------------

# Checks A and B: the summary lines of radialIntegralTest.  The first
#   covers every comparison with numerical integration; the second
#   those in which each function has a single term.  The first limit is
#   looser because a function of two terms changes sign, and between
#   very different exponents the positive and negative parts of its
#   integral nearly cancel, which costs both methods digits.  The third
#   line compares the kinetic energy made from two-term functions with
#   the same quantity made from one-term functions.
INTEGRAL_LIMITS = {
    "MAX_RELATIVE_DIFFERENCE_A": 1.0e-8,
    "MAX_RELATIVE_DIFFERENCE_A_ONE_TERM": 1.0e-12,
    "MAX_RELATIVE_DIFFERENCE_KINETIC_KAPPA": 1.0e-8,
    "MAX_RELATIVE_DIFFERENCE_B": 1.0e-13,
}

# Check C.  contract.out prints energies to six decimal places, and
#   waveFn.dat prints coefficients to eight digits.
ENERGY_PRINT_TOLERANCE = 1.0e-6
COEFFICIENT_TOLERANCE = 1.0e-7

# Check D: the factors on the speed of light, and the range allowed
#   for the fall of an energy difference at each doubling.
LIGHT_SPEED_FACTORS = (1, 2, 4, 8, 16)
QUARTERING_RANGE = (3.9, 4.1)

# Check E: the largest difference from the closed formula allowed, as
#   a fraction of the energy, by nuclear charge and orbital angular
#   momentum.  Hydrogen's d and f blocks are run but not judged: the
#   3d and 4f orbitals of hydrogen reach out to tens of Bohr, and the
#   smallest exponent of the list (0.01) cannot follow them.  Z = 26
#   judges the same blocks with a list that fits them.
HYDROGENIC_LIMITS = {
    26: {0: 1.0e-6, 1: 1.0e-6, 2: 1.0e-6, 3: 1.0e-6},
    1: {0: 1.0e-10, 1: 1.0e-6},
}
HYDROGENIC_NUM_GAUSSIANS = 40
HYDROGENIC_MIN_ALPHA = 0.01
HYDROGENIC_MAX_ALPHA = 1.0e8


# ---------------------------------------------------------------------
# Finding and starting the programs.
# ---------------------------------------------------------------------

def _program_path(program_name):
    """Return the full path of an installed program, or None.

    The name must be one of the constants of this module; anything
    else is a mistake in this file and raises.  The directory of
    installed programs is $IMAGO_BIN when that is set and
    $IMAGO_DIR/bin otherwise.
    """
    if program_name not in ALLOWED_PROGRAMS:
        raise ValueError(f"{program_name!r} is not a program of this module")
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, program_name)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


def _require_program(program_name):
    """Return the path of a program, or skip the test that asked."""
    program_path = _program_path(program_name)
    if program_path is None:
        pytest.skip(
            f"{program_name} is not installed in $IMAGO_BIN or "
            "$IMAGO_DIR/bin; build and install the programs of "
            "src/atomicBasis and src/contract to run these tests.")
    return program_path


def _silicon_input_directory():
    """Return the directory of the silicon input, or skip."""
    data_directory = os.environ.get("IMAGO_DATA")
    if not data_directory:
        pytest.skip("IMAGO_DATA is not set; the silicon input of the "
                    "basis database cannot be found.")
    silicon_directory = os.path.join(data_directory, "atomicBDB", "si")
    for file_name in ("contract1_si", "gauss.fit"):
        if not os.path.isfile(os.path.join(silicon_directory, file_name)):
            pytest.skip(f"{file_name} is not in {silicon_directory}; "
                        "unpack the basis database to run these tests.")
    return silicon_directory


def _run_in(run_directory, program_name, arguments=()):
    """Start one program in a directory and return what it printed.

    The program must end with a return code of zero; if it does not,
    the test fails and shows what the program wrote.
    """
    program_path = _require_program(program_name)
    completed = subprocess.run(
        [program_path, *arguments], shell=False, cwd=run_directory,
        capture_output=True, text=True)
    assert completed.returncode == 0, (
        f"{program_name} ended with code {completed.returncode} in "
        f"{run_directory}:\n{completed.stdout}\n{completed.stderr}")
    return completed.stdout


# ---------------------------------------------------------------------
# Writing basisContract.dat.
# ---------------------------------------------------------------------

def _read_labelled_values(file_path):
    """Read a file of label lines each followed by one value line.

    Returns a dictionary from label to the list of the words of its
    value line.  This is the layout of contract.dat.
    """
    with open(file_path, encoding="ascii") as input_file:
        lines = [line.strip() for line in input_file if line.strip()]
    assert len(lines) % 2 == 0, f"{file_path}: a label has no value line"
    return {lines[index]: lines[index + 1].split()
            for index in range(0, len(lines), 2)}


def _write_basis_contract_input(run_directory, element_name, equation,
                                light_speed_factor, core_counts,
                                vale_counts, num_gaussians, min_alpha,
                                max_alpha, atomic_number, nuclear_alpha,
                                gaussian_lists):
    """Write basisContract.dat into a run directory.

    Every number is written from a Python number, so the text of the
    file is built here and never copied from another file.

    core_counts      four counts, for s, p, d, f
    vale_counts      three lists of four counts: what the minimal
                     basis holds, what the full basis adds, and what
                     the extended basis adds
    gaussian_lists   four lists of 0 and 1, one entry for each
                     exponent; the list of an l with no orbital is
                     not written, as the program does not read it
    """
    assert equation in EQUATION_NAMES

    def counts_line(counts):
        return " ".join(str(int(count)) for count in counts)

    lines = [
        "ELEMENT_NAME", element_name,
        "EQUATION", equation,
        "NUCLEUS_MODEL", "point",
        "LIGHT_SPEED_FACTOR", repr(float(light_speed_factor)),
        "NUM_CORE_ORBITALS", counts_line(core_counts),
        "NUM_VALE_ORBITALS_MB", counts_line(vale_counts[0]),
        "NUM_VALE_ORBITALS_FB", counts_line(vale_counts[1]),
        "NUM_VALE_ORBITALS_EB", counts_line(vale_counts[2]),
        "MAX_NUM_GAUSSIANS", str(int(num_gaussians)),
        "MIN_MAX_ALPHAS",
        f"{float(min_alpha)!r} {float(max_alpha)!r}",
        "ATOMIC_NUMBER", repr(float(atomic_number)),
        "NUCLEAR_ALPHA", repr(float(nuclear_alpha)),
    ]
    for (angular_momentum, letter) in enumerate("SPDF"):
        total = core_counts[angular_momentum] + sum(
            counts[angular_momentum] for counts in vale_counts)
        if total > 0:
            lines.append(f"{letter}_GAUSSIAN_LIST")
            lines.append(counts_line(gaussian_lists[angular_momentum]))
    with open(os.path.join(run_directory, "basisContract.dat"), "w",
              encoding="ascii") as output_file:
        output_file.write("\n".join(lines) + "\n")


def _read_record(run_directory):
    """Read basisContract.toml, the record of one run."""
    with open(os.path.join(run_directory, "basisContract.toml"),
              "rb") as record_file:
        return tomllib.load(record_file)


def _orbital_key(solution):
    """The label one solution is compared under: n, l and twice j
    (zero when the equation has no j)."""
    return (solution["n"], solution["l"], solution["two_j"])


# ---------------------------------------------------------------------
# Silicon runs, shared by checks C and D.
# ---------------------------------------------------------------------

@pytest.fixture(scope="module")
def silicon_input():
    """The silicon input of the basis database, as numbers.

    Returns the keyword arguments of _write_basis_contract_input that
    describe the element, and the directory the files came from.
    """
    silicon_directory = _silicon_input_directory()
    values = _read_labelled_values(
        os.path.join(silicon_directory, "contract1_si"))
    core_counts = [int(word) for word in values["NUM_CORE_ORBITALS"]]
    vale_counts = [
        [int(word) for word in values["NUM_VALE_ORBITALS_MB"]],
        [int(word) for word in values["NUM_VALE_ORBITALS_FB"]],
        [int(word) for word in values["NUM_VALE_ORBITALS_EB"]],
    ]
    num_gaussians = int(values["MAX_NUM_GAUSSIANS"][0])
    gaussian_lists = []
    for letter in "SPDF":
        words = values.get(f"{letter}_GAUSSIAN_LIST")
        if words is None:
            gaussian_lists.append([0] * num_gaussians)
        else:
            gaussian_lists.append([int(word) for word in words])
    element = dict(
        element_name="si",
        core_counts=core_counts,
        vale_counts=vale_counts,
        num_gaussians=num_gaussians,
        min_alpha=float(values["MIN_MAX_ALPHAS"][0]),
        max_alpha=float(values["MIN_MAX_ALPHAS"][1]),
        atomic_number=float(values["ATOMIC_NUMBER"][0]),
        nuclear_alpha=float(values["NUCLEAR_ALPHA"][0]),
        gaussian_lists=gaussian_lists,
    )
    return element, silicon_directory


@pytest.fixture(scope="module")
def silicon_runs(silicon_input, tmp_path_factory):
    """Run basisContract for silicon with every equation at every
    factor on the speed of light, once each.

    Returns a dictionary from (equation, factor) to the directory of
    that run.  The Schroedinger equation does not contain the speed of
    light and is run at a factor of 1 only.
    """
    element, silicon_directory = silicon_input
    run_directories = {}
    for equation in EQUATION_NAMES:
        factors = (1,) if equation == "schroedinger" else LIGHT_SPEED_FACTORS
        for factor in factors:
            run_directory = tmp_path_factory.mktemp(
                f"si_{equation}_c{factor}")
            shutil.copy(os.path.join(silicon_directory, "gauss.fit"),
                        run_directory)
            _write_basis_contract_input(
                run_directory, equation=equation,
                light_speed_factor=factor, **element)
            _run_in(run_directory, BASIS_CONTRACT_PROGRAM)
            run_directories[(equation, factor)] = run_directory
    return run_directories


@pytest.fixture(scope="module")
def contract_run(silicon_input, tmp_path_factory):
    """Run the program contract on the silicon input, unchanged.

    Its one argument, "0", says that no plot files are wanted.
    """
    _, silicon_directory = silicon_input
    run_directory = tmp_path_factory.mktemp("si_contract")
    shutil.copy(os.path.join(silicon_directory, "gauss.fit"), run_directory)
    shutil.copy(os.path.join(silicon_directory, "contract1_si"),
                os.path.join(run_directory, "contract.dat"))
    _run_in(run_directory, CONTRACT_PROGRAM, ["0"])
    return run_directory


# ---------------------------------------------------------------------
# Checks A and B: the radial integrals.
# ---------------------------------------------------------------------

@pytest.fixture(scope="module")
def integral_test_output(tmp_path_factory):
    """Run radialIntegralTest once and return its lines."""
    run_directory = tmp_path_factory.mktemp("radial_integral_test")
    return _run_in(run_directory, INTEGRAL_TEST_PROGRAM).splitlines()


def test_integral_summary_lines_within_limits(integral_test_output):
    """Checks A and B: each of the four largest differences that the
    test program reports is below its limit."""
    summary = {}
    for line in integral_test_output:
        words = line.split()
        if words and words[0] in INTEGRAL_LIMITS:
            summary[words[0]] = float(words[1])
    assert set(summary) == set(INTEGRAL_LIMITS)
    for (name, limit) in INTEGRAL_LIMITS.items():
        assert summary[name] < limit, (
            f"{name} is {summary[name]:.3e}, limit {limit:.0e}")


def test_integral_test_made_every_comparison(integral_test_output):
    """The summary would also be small if comparisons were missing.

    Check A: 7 blocks (one j for s, two for each of p, d, f) times 25
    pairs of exponents times 8 kinds of integral.  The comparison of
    the kinetic energy between the two j: 3 values of l times 25
    pairs.  Check B: 4 values of l times 25 pairs times 4 kernels.
    """
    first_words = [line.split()[0] for line in integral_test_output
                   if line.split()]
    assert first_words.count("A") == 7 * 25 * 8
    assert first_words.count("K") == 3 * 25
    assert first_words.count("B") == 4 * 25 * 4


# ---------------------------------------------------------------------
# Check C: the Schroedinger equation against contract.
# ---------------------------------------------------------------------

def _read_contract_energies(run_directory):
    """Read the energies contract.out prints, as one list for each of
    s, p, d, f that the file has."""
    energies = {}
    current_letter = None
    with open(os.path.join(run_directory, "contract.out"),
              encoding="ascii") as log_file:
        for line in log_file:
            words = line.split()
            if (len(words) == 4 and words[0] == "Eigenvalues"
                    and words[3] == "states."):
                current_letter = words[2]
                energies[current_letter] = []
            elif current_letter is not None:
                try:
                    energies[current_letter].extend(
                        float(word) for word in words)
                except ValueError:
                    current_letter = None
    return energies


def _labels_and_whole_numbers(file_path):
    """Return every word of a basis file that is a label or a whole
    number, in order.

    The basis-file reader keeps what the engine uses.  A basis file
    also holds whole numbers the engine does not use (how many
    functions the smaller bases have; and, for each function, twice j,
    the number of states and the component number), and contract's
    file is the standard for those too.  This list holds them all, so
    two files can be required to agree on every one.
    """
    with open(file_path, encoding="ascii") as wave_file:
        return [word for word in wave_file.read().split()
                if not basisQuality.is_real_number(word)]


def test_schroedinger_energies_match_contract(silicon_runs, contract_run):
    """Check C: the energies of every orbital asked for agree with
    those contract prints, to the digits it prints."""
    contract_energies = _read_contract_energies(contract_run)
    record = _read_record(silicon_runs[("schroedinger", 1)])
    for (angular_momentum, letter) in enumerate("spdf"):
        ours = [solution["energy"] for solution in record["solution"]
                if solution["l"] == angular_momentum]
        theirs = contract_energies.get(letter, [])
        assert len(ours) == len(theirs)
        for (our_energy, their_energy) in zip(ours, theirs):
            assert our_energy == pytest.approx(
                their_energy, abs=ENERGY_PRINT_TOLERANCE)


def test_schroedinger_basis_file_matches_contract(silicon_runs,
                                                  contract_run):
    """Check C: waveFn.dat is contract's file, up to the sign of each
    function.

    contract leaves the sign of a function to the eigenvalue routine;
    basisContract makes every function positive next to the nucleus.
    Everything else in the two files must be the same.
    """
    our_path = os.path.join(silicon_runs[("schroedinger", 1)],
                            "waveFn.dat")
    their_path = os.path.join(contract_run, "waveFn.dat")
    # Both files are read by the one reader of basis files, which
    #   accepts a file only if the engine could read it.
    our_basis = basisQuality.read_basis_file(our_path)
    their_basis = basisQuality.read_basis_file(their_path)

    assert _labels_and_whole_numbers(our_path) == (
        _labels_and_whole_numbers(their_path))
    assert our_basis["counts"] == their_basis["counts"]
    assert list(our_basis["alphas"]) == list(their_basis["alphas"])
    assert len(our_basis["functions"]) == len(their_basis["functions"])
    for (our_function, their_function) in zip(our_basis["functions"],
                                              their_basis["functions"]):
        our_labels = (our_function["n"], our_function["l"],
                      our_function["role"], our_function["basis"])
        assert our_labels == (
            their_function["n"], their_function["l"],
            their_function["role"], their_function["basis"])
        ours = list(our_function["coefficients"])
        theirs = list(their_function["coefficients"])
        assert len(ours) == len(theirs)
        largest = max(abs(value) for value in theirs)
        # Take the sign from the largest coefficient, which cannot be
        #   confused by rounding.
        place = max(range(len(theirs)), key=lambda i: abs(theirs[i]))
        sign = 1.0 if ours[place] * theirs[place] > 0.0 else -1.0
        for (our_value, their_value) in zip(ours, theirs):
            assert abs(our_value - sign * their_value) <= (
                COEFFICIENT_TOLERANCE * largest), (
                f"function {our_labels}: {our_value!r} against "
                f"{their_value!r}")


def test_functions_are_positive_at_the_nucleus(silicon_runs):
    """The sign rule of DESIGN 25.8: next to the nucleus R(r) is r^l
    times the plain sum of a function's coefficients, and that sum is
    positive for every function of every basis file written."""
    for equation in ("schroedinger", "scalar", "dirac_high_j"):
        basis = basisQuality.read_basis_file(os.path.join(
            silicon_runs[(equation, 1)], "waveFn.dat"))
        assert basis["functions"]
        for function in basis["functions"]:
            assert sum(function["coefficients"]) > 0.0, (
                f"{equation}: n = {function['n']}, l = {function['l']}")


# ---------------------------------------------------------------------
# Which output files each kind of run writes (DESIGN 25.8).
# ---------------------------------------------------------------------

def test_basis_file_written_only_when_it_is_a_basis(silicon_runs):
    """waveFn.dat exists for the three equations that give one
    function for each orbital, at the true speed of light, and for
    nothing else: not for "dirac", whose functions the engine cannot
    read, and not when the speed of light has been changed, since such
    a run is a test and must not be mistaken for a basis."""
    for ((equation, factor), run_directory) in silicon_runs.items():
        expected = (equation != "dirac") and (factor == 1)
        written = os.path.isfile(os.path.join(run_directory, "waveFn.dat"))
        assert written == expected, f"{equation} at factor {factor}"


def test_record_holds_both_components_for_dirac_only(silicon_runs):
    """The record keeps the coefficients of the large and the small
    component for "dirac", the equation whose solutions cannot yet be
    written as a basis file."""
    for equation in EQUATION_NAMES:
        record = _read_record(silicon_runs[(equation, 1)])
        assert record["equation"] == equation
        for solution in record["solution"]:
            has_coefficients = ("large_coeffs" in solution
                                and "small_coeffs" in solution)
            assert has_coefficients == (equation == "dirac")
            if has_coefficients:
                assert len(solution["large_coeffs"]) == (
                    record["max_num_gaussians"])


def test_program_refuses_to_overwrite(silicon_runs):
    """A second run in a directory that already holds results stops
    with a return code that is not zero and changes nothing."""
    run_directory = silicon_runs[("scalar", 1)]
    record_path = os.path.join(run_directory, "basisContract.toml")
    with open(record_path, "rb") as record_file:
        before = record_file.read()
    completed = subprocess.run(
        [_require_program(BASIS_CONTRACT_PROGRAM)], shell=False,
        cwd=run_directory, capture_output=True, text=True)
    assert completed.returncode != 0
    with open(record_path, "rb") as record_file:
        assert record_file.read() == before


def test_gaussian_list_with_a_gap_is_refused(silicon_input,
                                             tmp_path_factory):
    """A list such as 1 0 1 1 is refused before anything is solved.

    The engine reads, for a function of angular momentum l, as many
    coefficients as l has exponents and takes them to belong to the
    first that many exponents of the list.  That holds only when the
    exponents an l uses are an unbroken run from the smallest; with a
    gap the engine would read the function wrongly and say nothing.
    The silicon d list uses the first twelve exponents; here its
    second entry is turned off, which leaves eleven with a gap.
    """
    element, silicon_directory = silicon_input
    gapped = dict(element)
    gapped["gaussian_lists"] = [list(one_list)
                                for one_list in element["gaussian_lists"]]
    assert gapped["gaussian_lists"][2][:3] == [1, 1, 1]
    gapped["gaussian_lists"][2][1] = 0

    run_directory = tmp_path_factory.mktemp("si_gap")
    shutil.copy(os.path.join(silicon_directory, "gauss.fit"), run_directory)
    _write_basis_contract_input(run_directory, equation="schroedinger",
                                light_speed_factor=1, **gapped)
    completed = subprocess.run(
        [_require_program(BASIS_CONTRACT_PROGRAM)], shell=False,
        cwd=run_directory, capture_output=True, text=True)
    assert completed.returncode != 0
    assert "gap" in completed.stderr
    assert not os.path.exists(os.path.join(run_directory, "waveFn.dat"))
    assert not os.path.exists(
        os.path.join(run_directory, "basisContract.toml"))


# ---------------------------------------------------------------------
# Relations among the equations that need no outside reference.
# ---------------------------------------------------------------------

def test_scalar_energy_is_the_average_of_the_two_j(silicon_runs):
    """The "scalar" equation averages over the two j of an orbital,
    each weighted by the number of states it holds (2j + 1).  To first
    order its energy is therefore the same weighted average of the two
    "dirac" energies.  The agreement is not exact (the average is
    taken of the equation, not of its solutions): for the silicon 2p
    orbital the two differ by 3e-5 Hartree where the two j are 0.024
    Hartree apart.  The tolerance is a hundredth of the splitting
    between the two j, which a wrong weighting would miss by far: the
    plain mean of the two energies is off by a sixth of it."""
    scalar = {_orbital_key(solution)[:2]: solution["energy"]
              for solution in _read_record(
                  silicon_runs[("scalar", 1)])["solution"]}
    dirac = {_orbital_key(solution): solution["energy"]
             for solution in _read_record(
                 silicon_runs[("dirac", 1)])["solution"]}
    checked = 0
    for ((n, l), scalar_energy) in scalar.items():
        if l == 0 or n > 3:
            continue
        low_j = dirac[(n, l, 2 * l - 1)]
        high_j = dirac[(n, l, 2 * l + 1)]
        average = (l * low_j + (l + 1) * high_j) / (2 * l + 1)
        assert abs(scalar_energy - average) < 1.0e-2 * abs(high_j - low_j)
        checked += 1
    assert checked >= 2


def test_s_orbitals_agree_among_relativistic_equations(silicon_runs):
    """An s orbital has only j = 1/2, so the three relativistic
    equations solve the same problem for it."""
    reference = None
    for equation in ("scalar", "dirac", "dirac_high_j"):
        energies = [solution["energy"] for solution in _read_record(
            silicon_runs[(equation, 1)])["solution"] if solution["l"] == 0]
        if reference is None:
            reference = energies
        assert energies == pytest.approx(reference, rel=1.0e-12)


def test_lower_j_is_more_tightly_bound(silicon_runs):
    """Of the two j of one orbital, j = l - 1/2 lies lower in energy
    and closer to the nucleus, and both carry a small component."""
    solutions = {_orbital_key(solution): solution for solution in
                 _read_record(silicon_runs[("dirac", 1)])["solution"]}
    for (n, l) in ((2, 1), (3, 1)):
        low_j = solutions[(n, l, 2 * l - 1)]
        high_j = solutions[(n, l, 2 * l + 1)]
        assert low_j["energy"] < high_j["energy"]
        assert low_j["mean_radius"] < high_j["mean_radius"]
        assert 0.0 < low_j["small_weight"] < 1.0e-2


def test_the_two_mean_radii(silicon_runs):
    """The record gives the mean radius of a solution twice: over its
    large and small parts together (mean_radius), and over its large
    part alone (mean_radius_large).  The second is the radius of the
    function that goes into the basis file, and the one to compare
    with atomRSCF's scalar atom, whose density is made from the large
    part alone.

    With the Schroedinger equation there is no small part and the two
    are one number.  With the relativistic equations they differ, by
    little, since the small part holds less than 1% of a silicon
    orbital (measured: 2.2e-4 of the radius at most, the 2p of
    j = 1/2).  In the orbitals that hold the electrons of the atom
    (the core and the minimal basis) the small part lies closer to
    the nucleus than the large part, so leaving it out moves the mean
    outward.  That is not so for every function: the unoccupied 3d of
    j = 5/2 goes the other way, by 5e-7."""
    for solution in _read_record(
            silicon_runs[("schroedinger", 1)])["solution"]:
        assert solution["mean_radius_large"] == pytest.approx(
            solution["mean_radius"], rel=1.0e-12)
    for equation in ("scalar", "dirac"):
        for solution in _read_record(
                silicon_runs[(equation, 1)])["solution"]:
            ratio = solution["mean_radius_large"] / solution["mean_radius"]
            which = (equation, solution["n"], solution["l"],
                     solution["two_j"])
            assert ratio != 1.0, which
            assert abs(ratio - 1.0) < 1.0e-3, which
            if solution["role"] in ("core", "minimal"):
                assert ratio > 1.0, which


# ---------------------------------------------------------------------
# Check D: the limit of slow electrons.
# ---------------------------------------------------------------------

@pytest.mark.parametrize("equation", ["scalar", "dirac", "dirac_high_j"])
def test_energy_difference_quarters_when_light_speed_doubles(
        silicon_runs, equation):
    """Check D: for every core and minimal-basis orbital, the
    difference from the Schroedinger energy falls by four at each
    doubling of the speed of light."""
    schroedinger = {
        _orbital_key(solution)[:2]: solution["energy"]
        for solution in _read_record(
            silicon_runs[("schroedinger", 1)])["solution"]}

    def differences(factor):
        record = _read_record(silicon_runs[(equation, factor)])
        assert record["light_speed_factor"] == float(factor)
        return {
            _orbital_key(solution):
                solution["energy"] - schroedinger[(solution["n"],
                                                   solution["l"])]
            for solution in record["solution"]
            if solution["role"] in ("core", "minimal")}

    previous = differences(LIGHT_SPEED_FACTORS[0])
    assert len(previous) >= 5
    for orbital_difference in previous.values():
        # Relativity binds every one of these orbitals more tightly.
        assert orbital_difference < 0.0
    for factor in LIGHT_SPEED_FACTORS[1:]:
        current = differences(factor)
        for (orbital, difference) in current.items():
            ratio = previous[orbital] / difference
            assert QUARTERING_RANGE[0] < ratio < QUARTERING_RANGE[1], (
                f"{equation}, orbital (n, l, 2j) = {orbital}, factor "
                f"{factor}: ratio {ratio:.4f}")
        previous = current


# ---------------------------------------------------------------------
# Check E: one electron and a bare nucleus.
# ---------------------------------------------------------------------

def exact_dirac_energy(atomic_number, light_speed, n, kappa):
    """The energy of one electron bound to a point nucleus, from the
    Dirac equation, measured from the rest energy, in Hartree:

        E = c^2 [ 1 / sqrt(1 + (Z/c)^2 / (n - |kappa| + g)^2)  -  1 ]
        g = sqrt(kappa^2 - (Z/c)^2)

    kappa is -(l + 1) for j = l + 1/2 and +l for j = l - 1/2.

    The bracket is not computed as written.  It is the difference of
    two numbers that agree to four digits for hydrogen and to more
    for a larger speed of light, and c^2 multiplies whatever rounding
    is left.  With x = (Z/c)^2 / (n - |kappa| + g)^2 and s = sqrt(1 +
    x), the bracket equals -x / (s (1 + s)) exactly, a form in which
    nothing cancels.
    """
    coupling = atomic_number / light_speed
    g = math.sqrt(kappa * kappa - coupling * coupling)
    x = (coupling / (n - abs(kappa) + g)) ** 2
    s = math.sqrt(1.0 + x)
    return light_speed ** 2 * (-x / (s * (1.0 + s)))


def test_exact_formula_reduces_to_the_schroedinger_energy():
    """A check of the reference itself: with the speed of light made
    very large the formula gives -Z^2 / (2 n^2)."""
    for (n, kappa) in ((1, -1), (2, 1), (3, -3)):
        assert exact_dirac_energy(3.0, 1.0e6, n, kappa) == pytest.approx(
            -9.0 / (2.0 * n * n), rel=1.0e-9)


@pytest.fixture(scope="module", params=sorted(HYDROGENIC_LIMITS))
def hydrogenic_record(request, tmp_path_factory):
    """Run "dirac" for one electron and a bare nucleus of the given
    charge: no cut-off on the nuclear attraction and no other
    potential, so that V is exactly -Z/r.  One orbital is asked for
    from each of s, p, d, f, which returns the lowest solution of each
    of the seven (l, j) blocks."""
    atomic_number = request.param
    run_directory = tmp_path_factory.mktemp(f"hydrogenic_z{atomic_number}")
    with open(os.path.join(run_directory, "gauss.fit"), "w",
              encoding="ascii") as fit_file:
        fit_file.write("0\n")
    _write_basis_contract_input(
        run_directory, element_name="xx", equation="dirac",
        light_speed_factor=1, core_counts=[0, 0, 0, 0],
        vale_counts=[[1, 1, 1, 1], [0, 0, 0, 0], [0, 0, 0, 0]],
        num_gaussians=HYDROGENIC_NUM_GAUSSIANS,
        min_alpha=HYDROGENIC_MIN_ALPHA, max_alpha=HYDROGENIC_MAX_ALPHA,
        atomic_number=atomic_number, nuclear_alpha=0.0,
        gaussian_lists=[[1] * HYDROGENIC_NUM_GAUSSIANS] * 4)
    _run_in(run_directory, BASIS_CONTRACT_PROGRAM)
    return atomic_number, _read_record(run_directory)


def test_one_electron_energies_match_the_exact_formula(hydrogenic_record):
    """Check E: the lowest energy of each (l, j) block against the
    closed formula, as a fraction of the energy."""
    atomic_number, record = hydrogenic_record
    limits = HYDROGENIC_LIMITS[atomic_number]
    assert record["num_potential_gaussians"] == 0
    assert len(record["solution"]) == 7
    judged = 0
    for solution in record["solution"]:
        l = solution["l"]
        if l not in limits:
            continue
        if solution["two_j"] == 2 * l + 1:
            kappa = -(l + 1)
        else:
            kappa = l
        exact = exact_dirac_energy(atomic_number, record["light_speed"],
                                   solution["n"], kappa)
        relative_difference = abs(solution["energy"] - exact) / abs(exact)
        assert relative_difference < limits[l], (
            f"Z = {atomic_number}, n = {solution['n']}, l = {l}, "
            f"2j = {solution['two_j']}: {solution['energy']!r} against "
            f"{exact!r}")
        judged += 1
    assert judged == (7 if len(limits) == 4 else 3)


def test_one_electron_j_partners_are_in_order(hydrogenic_record):
    """For every l of both nuclei, j = l - 1/2 lies below j = l + 1/2.
    This needs no formula, and it is judged for hydrogen's d and f
    blocks too, whose energies check E does not judge."""
    _, record = hydrogenic_record
    energies = {(solution["l"], solution["two_j"]): solution["energy"]
                for solution in record["solution"]}
    for l in (1, 2, 3):
        assert energies[(l, 2 * l - 1)] < energies[(l, 2 * l + 1)]
