#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""basisQuality.py -- Describe the radial functions of a basis.

What this program is for
------------------------
A basis for an element is a set of radial functions, each a sum of
Gaussians attached to an angular momentum. The programs that make a
basis can be entirely correct and still give poor functions: a
function of higher n that sits closer to the nucleus than one of lower
n, a function that cannot reach as far as the orbital it stands for,
or a function with bends that no orbital has. This program measures
such things, so that a basis is judged by stated numbers and not by
looking at a plot.

It makes no basis and changes none. It states measures and lists
*findings* (a measure that crossed a stated limit, with the limit
beside it). It gives no verdict: whether a finding matters is for the
reader. It looks at the functions of the free atom only; how a basis
behaves in a solid is the business of ``basis_gen.py``.

The function that is analysed
-----------------------------
A radial function of angular momentum l in a basis file is

    ##  R(r) = r^l * G(r),      G(r) = sum_k c_k exp(-a_k r^2)

with the integral of R^2 r^2 equal to 1. Everything here is said of

    ##  P(r) = r R(r) = r^(l+1) * G(r)

because P(r)^2 is the *radial probability density*: P(r)^2 dr is the
probability of finding the electron between r and r + dr, whatever
the direction. (R^2 itself is largest at the nucleus for every s
function and says little about where the electron is.) Radii are in
Bohr and energies in Hartree.

What is measured, for each function
-----------------------------------
  nodes        the radii where P changes sign, the share of the
               electron in each lobe between them, and how many are
               significant, beside the n - l - 1 an orbital has
  position     the *peak radius* (where P^2 is largest: the most
               probable distance) and the *mean radius* (the average
               distance); every other peak of P^2 as well
  extent       the radii that enclose 50%, 90% and 99% of the electron
  reach        the mean radius and the 99% radius as fractions of
               those of the widest single Gaussian the function's list
               of exponents allows; near 1 or above, it is pressed
               against the limit of its list
  tail         how fast P falls at the 90% and 99% radii, beside the
               rate a bound orbital of that energy would have
  bends        the radii where the curvature of P changes sign,
               beside the number an orbital has (see ``analyse_function``)
  health       the largest coefficient and the cancellation factor

and for the basis as a whole: whether the functions of one l move
outward as n rises, and the overlaps between them.

What it reads
-------------
  BASIS        a basis file as the engine reads it (``waveFn.dat`` or
               ``<element>.wf``), from contract, basisContract or
               interFit.py; or the ``basisContract.toml`` of a "dirac"
               run, for which no basis file exists and whose functions
               are the large components of each (n, l, j)
  a record     the ``basisContract.toml`` that goes with a basis file,
               if there is one: it supplies the energy of each function
  a reference  optionally, either a basis definition of the fitter
               (it names, orbital by orbital, the Grasp2K run each
               orbital is taken from), or a second basis file

What it writes, into the current directory
------------------------------------------
  <name>.txt   the table, also shown on the screen
  <name>.toml  every measure, the limits used, and the files read
  <name>.plot  with --plot: r and P(r) of every function, in columns
               (and <name>.reference.plot, on the reference's own
               grid, when the reference is Grasp2K)
<name> is ``basisQuality`` unless --name gives another. A file that
exists is never replaced.

This program starts no other program. What it reads, it reads as
numbers and labels; the TOML files are read with ``tomllib``.
"""

import argparse
import math
import os
import sys
import tomllib
from datetime import datetime

import numpy as np

import interFit
import org_radwavefn as orw


# ---------------------------------------------------------------------
# Constants of the basis file and of the report.
# ---------------------------------------------------------------------

# The labels of the basis file, in the order the engine reads them.
LABEL_NUM_ALPHA = "NUM_ALPHA_S_P_D_F"
LABEL_ALPHAS = "ALPHAS"
LABEL_NUM_CORE = "NUM_CORE_RADIAL_FNS"
LABEL_NUM_VALE = "NUM_VALE_RADIAL_FNS"
LABEL_FUNCTIONS = "NL_RADIAL_FUNCTIONS"

# The engine reads s, p, d and f functions only.
NUM_ANG_MOM = 4

# The name of each basis size, by its number in the file.
BASIS_NAMES = {1: "minimal", 2: "full", 3: "extended"}

# The basis size a role of a basisContract record stands for.
BASIS_OF_ROLE = {"core": 1, "minimal": 1, "full": 2, "extended": 3}

# The kinds of reference a report can have.
REFERENCE_KINDS = ("none", "definition", "basis")

# The names of the limits, in the order they are written.
LIMIT_KEYS = ("lobe_weight", "reach_limit", "bend_threshold", "points",
              "root_tolerance", "norm_tolerance", "cancellation_limit")

# The default stem of the files written.
DEFAULT_NAME = "basisQuality"

# The widest Gaussian has fallen to exp(-GRID_END_EXPONENT) of its
#   value at the nucleus where the search grid ends, and inside the
#   first point of the grid every Gaussian is 1 to six digits.
GRID_END_EXPONENT = 40.0
GRID_START_FACTOR = 1.0e-3


def record_command():
    """Append the command line of this run to the file ``command``.

    Called from the real entry point at the bottom of the file and not
    from main(), so that the words recorded are the ones this process
    was started with and so that a test calling main() directly leaves
    no stray ``command`` file behind.
    """
    with open("command", "a") as cmd:
        now = datetime.now()
        formatted_dt = now.strftime("%b. %d, %Y: %H:%M:%S")
        cmd.write(f"Date: {formatted_dt}\n")
        cmd.write("Cmnd:")
        for argument in sys.argv:
            cmd.write(f" {argument}")
        cmd.write("\n\n")


# --------------------------------------------------------------------- #
#                        Reading a basis file                            #
# --------------------------------------------------------------------- #

def is_whole_number(word):
    """Say whether a word is a whole number: digits, with an optional
    sign in front."""
    digits = word[1:] if word[:1] in "+-" else word
    return digits.isdigit()


def is_real_number(word):
    """Say whether a word is a real number as a basis file writes one.

    It must not be a whole number, it must hold a digit, and ``float``
    must accept it and return a finite value. (``float`` alone would
    also accept the words "nan" and "inf", which no file of numbers
    should hold.)
    """
    if is_whole_number(word) or not any(c.isdigit() for c in word):
        return False
    try:
        value = float(word)
    except ValueError:
        return False
    return math.isfinite(value)


class _Words:
    """The words of a file, handed out one at a time.

    Each word remembers the line it came from, so that every refusal
    can name the place. This small class exists only for
    ``read_basis_file``.
    """

    def __init__(self, path):
        self.path = path
        self.words = []
        with open(path, encoding="ascii", errors="replace") as handle:
            for line_number, line in enumerate(handle, start=1):
                for word in line.split():
                    self.words.append((word, line_number))
        self.cursor = 0

    def where(self):
        """Describe the place of the next word."""
        if self.cursor < len(self.words):
            return f"{self.path}, line {self.words[self.cursor][1]}"
        return f"{self.path}, at its end"

    def peek(self):
        """Return the next word without taking it, or None at the end."""
        if self.cursor < len(self.words):
            return self.words[self.cursor][0]
        return None

    def refuse(self, expected):
        """Stop, naming the place, what was expected and what is there."""
        found = self.peek()
        found_text = "the end of the file" if found is None else (
            f"'{found}'")
        raise ValueError(f"{self.where()}: expected {expected},"
                         f" found {found_text}")

    def label(self, label):
        """Take the next word, which must be the given label."""
        if self.peek() != label:
            self.refuse(f"the label {label}")
        self.cursor += 1

    def whole(self, what):
        """Take the next word as a whole number, rebuilt by ``int``."""
        word = self.peek()
        if word is None or not is_whole_number(word):
            self.refuse(f"a whole number ({what})")
        self.cursor += 1
        return int(word)

    def real(self, what):
        """Take the next word as a real number, rebuilt by ``float``."""
        word = self.peek()
        if word is None or not is_real_number(word):
            self.refuse(f"a real number ({what})")
        self.cursor += 1
        return float(word)


def read_basis_file(path):
    """Read a basis file in the form the engine reads.

    The layout (the engine's reader, ``readRadialFns`` in
    ``src/imago/atomicTypes.f90``, defines it):

    ##  NUM_ALPHA_S_P_D_F
    ##     N_s N_p N_d N_f              how many exponents each l uses
    ##  ALPHAS
    ##     the N_s exponents, ascending
    ##  NUM_CORE_RADIAL_FNS
    ##     count in MB, in FB, in EB
    ##  NL_RADIAL_FUNCTIONS             (absent when the count is 0)
    ##     the core functions
    ##  NUM_VALE_RADIAL_FNS
    ##     count in MB, in FB, in EB
    ##  NL_RADIAL_FUNCTIONS
    ##     the valence functions

    and each function is

    ##     (number of components)  (smallest basis holding it: 1, 2, 3)
    ##     n   l   2j   (number of states)   (component number)
    ##     N_l coefficients

    A function of angular momentum l has exactly N_l coefficients, and
    they belong to the FIRST N_l exponents of the list (the smallest
    ones). That is how the engine reads the file, and this reader
    refuses a file that cannot be read that way: one whose counts do
    not descend from s to f, or in which a function has more or fewer
    coefficients than the header gives its l.

    Returns a dict with

      ``path``       the file
      ``alphas``     the exponents, as an array
      ``counts``     [N_s, N_p, N_d, N_f]
      ``functions``  one dict for each function, in the order of the
                     file: ``n``, ``l``, ``two_j`` (always 0 here: a
                     basis file has one function for every j),
                     ``role`` ("core" or "valence"), ``basis`` (1, 2
                     or 3), ``exponents`` and ``coefficients`` (arrays
                     of equal length), and ``energy`` and
                     ``small_weight``, both None until a record
                     supplies them

    Every refusal raises ``ValueError`` naming the file, the line and
    what was expected there.
    """
    words = _Words(path)

    words.label(LABEL_NUM_ALPHA)
    counts = [words.whole("the number of exponents of one l")
              for _ in range(NUM_ANG_MOM)]
    if counts[0] < 1 or any(counts[index] < counts[index + 1]
                            for index in range(NUM_ANG_MOM - 1)):
        raise ValueError(
            f"{path}: the numbers of exponents {counts} must not rise"
            " from s to f, and s must have at least one; the engine"
            " reads no other kind of file")
    if counts[-1] < 0:
        raise ValueError(f"{path}: a number of exponents is negative")

    words.label(LABEL_ALPHAS)
    alphas = []
    while words.peek() is not None and is_real_number(words.peek()):
        alphas.append(words.real("an exponent"))
    if len(alphas) != counts[0]:
        raise ValueError(
            f"{path}: {len(alphas)} exponents are listed where the"
            f" header gives s {counts[0]}")
    if alphas[0] <= 0.0 or any(
            alphas[index] >= alphas[index + 1]
            for index in range(len(alphas) - 1)):
        raise ValueError(f"{path}: the exponents must be positive and"
                         " strictly ascending")
    alphas = np.array(alphas)

    def read_function(role):
        components = words.whole("the number of components")
        basis = words.whole("the number of the smallest basis")
        if components != 1:
            raise ValueError(
                f"{words.where()}: a function of {components}"
                " components; only one-component functions can be read")
        if basis not in BASIS_NAMES:
            raise ValueError(f"{words.where()}: the basis number"
                             f" {basis} is not 1, 2 or 3")
        principal = words.whole("n")
        ang_mom = words.whole("l")
        # Twice j, the number of states and the component number. The
        #   engine uses none of them, and every file written so far
        #   holds 2l for the first, which is not twice any j.
        for what in ("twice j", "the number of states",
                     "the component number"):
            words.whole(what)
        if not 0 <= ang_mom < NUM_ANG_MOM or principal <= ang_mom:
            raise ValueError(f"{words.where()}: n = {principal},"
                             f" l = {ang_mom} is not an orbital")
        if counts[ang_mom] == 0:
            raise ValueError(
                f"{words.where()}: a function of l = {ang_mom}, for"
                " which the header gives no exponent")
        coefficients = [words.real("a coefficient")
                        for _ in range(counts[ang_mom])]
        # A real number here would be one coefficient too many: the
        #   file was written with a different count than its header
        #   states, and the engine would misread it.
        if words.peek() is not None and is_real_number(words.peek()):
            words.refuse(
                "the next function or a label (this function has more"
                f" coefficients than the {counts[ang_mom]} the header"
                f" gives l = {ang_mom})")
        return {"n": principal, "l": ang_mom, "two_j": 0, "role": role,
                "basis": basis,
                "exponents": alphas[:counts[ang_mom]].copy(),
                "coefficients": np.array(coefficients),
                "energy": None, "small_weight": None}

    functions = []
    for (count_label, role) in ((LABEL_NUM_CORE, "core"),
                                (LABEL_NUM_VALE, "valence")):
        words.label(count_label)
        in_each_basis = [words.whole("a number of functions")
                         for _ in range(3)]
        # The third count, that of the extended basis, is the number
        #   of functions the file holds; the engine reads that many.
        if in_each_basis[2] < 0:
            raise ValueError(f"{path}: a number of functions is"
                             " negative")
        if in_each_basis[2] > 0:
            words.label(LABEL_FUNCTIONS)
            for _ in range(in_each_basis[2]):
                functions.append(read_function(role))

    if words.peek() is not None:
        words.refuse("the end of the file")
    seen = set()
    for function in functions:
        key = (function["n"], function["l"])
        if key in seen:
            raise ValueError(
                f"{path}: two functions with n = {key[0]},"
                f" l = {key[1]}")
        seen.add(key)
    if not functions:
        raise ValueError(f"{path}: the file holds no function")
    return {"path": path, "alphas": alphas, "counts": counts,
            "functions": functions, "equation": None}


# --------------------------------------------------------------------- #
#                   Reading a basisContract record                       #
# --------------------------------------------------------------------- #

def read_record(path):
    """Read a ``basisContract.toml`` record.

    A record made with the speed of light changed is the result of a
    test of the program (its functions are not those of any atom) and
    is refused.
    """
    with open(path, "rb") as handle:
        data = tomllib.load(handle)
    if data.get("program") != "basisContract":
        raise ValueError(f"{path} is not a record of basisContract")
    if float(data.get("light_speed_factor", 0.0)) != 1.0:
        raise ValueError(
            f"{path} was made with the speed of light changed; it is"
            " a test result and not a basis")
    if not isinstance(data.get("solution"), list) or not data["solution"]:
        raise ValueError(f"{path} holds no solution")
    return data


def attach_energies(basis, record, record_path):
    """Give each function of a basis file its energy from a record.

    The functions and the solutions are matched by (n, l). Each must
    have its partner: a function without a solution, or a solution
    without a function, means the record belongs to another basis.
    """
    if record["equation"] == "dirac":
        raise ValueError(
            f"{record_path} is the record of a 'dirac' run, for which"
            " no basis file exists; give that record alone, as BASIS")
    solutions = {}
    for solution in record["solution"]:
        solutions[(int(solution["n"]), int(solution["l"]))] = solution
    for function in basis["functions"]:
        key = (function["n"], function["l"])
        if key not in solutions:
            raise ValueError(
                f"{record_path} has no solution n = {key[0]},"
                f" l = {key[1]}, which {basis['path']} holds")
        solution = solutions.pop(key)
        function["energy"] = float(solution["energy"])
        function["small_weight"] = float(solution["small_weight"])
    if solutions:
        key = sorted(solutions)[0]
        raise ValueError(
            f"{record_path} has a solution n = {key[0]}, l = {key[1]}"
            f" that {basis['path']} does not hold")
    basis["equation"] = str(record["equation"])


def functions_of_dirac_record(record, record_path):
    """Build the functions of a 'dirac' record: one for each (n, l, j).

    The Dirac equation gives every orbital a large and a small
    component. The function analysed is the large component, which
    carries all but a small share of the electron; it is scaled to
    unit norm here so that every measure means what it means for the
    function of a basis file. The share held by the small component is
    carried along as the record gives it.

    The record lists a coefficient for every exponent of the element's
    list, with zeros for those an l does not use. The exponents a
    function uses are those up to its last coefficient that is not
    zero.
    """
    if record["equation"] != "dirac":
        raise ValueError(
            f"{record_path} is the record of a '{record['equation']}'"
            " run; give its basis file as BASIS and this file with"
            " --record")
    alphas = np.array([float(value) for value in record["alphas"]])
    functions = []
    seen = set()
    for solution in record["solution"]:
        ang_mom = int(solution["l"])
        large = np.array([float(value)
                          for value in solution["large_coeffs"]])
        nonzero = np.nonzero(large)[0]
        if len(nonzero) == 0:
            raise ValueError(f"{record_path}: a solution has no"
                             " coefficient that is not zero")
        used = int(nonzero[-1]) + 1
        exponents = alphas[:used].copy()
        coefficients = large[:used]
        coefficients = coefficients / math.sqrt(interFit.exact_norm(
            exponents, ang_mom + 1, coefficients))
        role = str(solution["role"])
        if role not in BASIS_OF_ROLE:
            raise ValueError(f"{record_path}: '{role}' is not a role")
        key = (int(solution["n"]), ang_mom, int(solution["two_j"]))
        if key in seen:
            raise ValueError(f"{record_path}: two solutions with"
                             f" (n, l, 2j) = {key}")
        seen.add(key)
        functions.append({
            "n": key[0], "l": ang_mom, "two_j": key[2],
            "role": "core" if role == "core" else "valence",
            "basis": BASIS_OF_ROLE[role],
            "exponents": exponents, "coefficients": coefficients,
            "energy": float(solution["energy"]),
            "small_weight": float(solution["small_weight"])})
    return {"path": record_path, "alphas": alphas, "counts": None,
            "functions": functions, "equation": "dirac"}


def function_label(function):
    """Name a function: "3p", or "3p-" for the j = l - 1/2 partner.

    The trailing "-" is the way Grasp2K and the reader of its orbitals
    write the lower of the two j, so a label made here matches theirs.
    A function with no j (``two_j`` of 0) has the plain name.
    """
    base = orw.format_label(function["n"], function["l"])
    if function["two_j"] != 0 and (
            function["two_j"] == 2 * function["l"] - 1):
        return base + "-"
    return base


# --------------------------------------------------------------------- #
#                            Closed forms                                #
# --------------------------------------------------------------------- #

def moment(power, exponent_sum):
    """Return the integral from 0 to infinity of r^power exp(-s r^2).

    ##  Gamma((power + 1)/2) / ( 2 s^((power + 1)/2) )
    """
    half = 0.5 * (power + 1)
    return math.gamma(half) / (2.0 * exponent_sum ** half)


def pair_integral(first, second, extra_power):
    """Return the integral of P_first * P_second * r^extra_power.

    Both functions must have the same l. Each is r^(l+1) times a sum
    of Gaussians, so the product of one term of each is a power of r
    times one Gaussian whose exponent is the sum of the two, and the
    integral is a double sum of ``moment``. With ``extra_power`` 0
    this is the overlap of the two functions (the norm, for a function
    with itself); with 1 and the same function twice it is the mean
    radius.
    """
    if first["l"] != second["l"]:
        raise ValueError("functions of different l have no radial"
                         " integral of this kind")
    power = 2 * (first["l"] + 1) + extra_power
    sums = (first["exponents"][:, None] + second["exponents"][None, :])
    half = 0.5 * (power + 1)
    table = math.gamma(half) / (2.0 * sums ** half)
    return float(first["coefficients"] @ table @ second["coefficients"])


def exact_norm(function):
    """Return the integral of P^2, by the fitter's own routine, so
    that the two programs cannot disagree about a norm."""
    return interFit.exact_norm(function["exponents"], function["l"] + 1,
                               function["coefficients"])


def evaluate(function, radii):
    """Return the function and what the searches need, at given radii.

    With m = l + 1, e_k = exp(-a_k r^2) and

    ##  G   = sum_k c_k e_k
    ##  G1  = sum_k c_k (-2 a_k r) e_k              (dG/dr)
    ##  G2  = sum_k c_k (4 a_k^2 r^2 - 2 a_k) e_k   (d2G/dr2)

    the function and its first two derivatives are

    ##  P   = r^m G
    ##  P'  = r^(m-1) B1 ,  B1 = m G + r G1
    ##  P'' = r^(m-2) B2 ,  B2 = m (m-1) G + 2 m r G1 + r^2 G2 .

    For r > 0 the sign of P is that of G, the sign of P' that of B1
    and the sign of P'' that of B2. The searches therefore look for
    sign changes of G, B1 and B2 and never divide by a power of r.

    Returns a dict of arrays: ``G``, ``B1``, ``B2``, ``P`` and ``P1``
    (dP/dr). ``radii`` may be a single number.
    """
    radii = np.atleast_1d(np.asarray(radii, dtype=float))
    exponents = function["exponents"]
    coefficients = function["coefficients"]
    power = function["l"] + 1
    gaussians = np.exp(-np.outer(radii**2, exponents))
    sum_0 = gaussians @ coefficients
    sum_1 = gaussians @ (coefficients * exponents)
    sum_2 = gaussians @ (coefficients * exponents**2)
    big_g = sum_0
    big_g1 = -2.0 * radii * sum_1
    big_g2 = 4.0 * radii**2 * sum_2 - 2.0 * sum_1
    b_1 = power * big_g + radii * big_g1
    b_2 = (power * (power - 1) * big_g + 2.0 * power * radii * big_g1
           + radii**2 * big_g2)
    return {"G": big_g, "B1": b_1, "B2": b_2,
            "P": radii**power * big_g,
            "P1": radii**(power - 1) * b_1}


# --------------------------------------------------------------------- #
#                 The grid and the enclosed probability                  #
# --------------------------------------------------------------------- #

def make_grid(function, points):
    """Return the search grid of a function: radii evenly spaced in
    the logarithm of r.

    It runs from 1e-3 / sqrt(a_max), inside which every Gaussian of
    the function is 1 to six digits, to sqrt(40 / a_min), where the
    widest Gaussian has fallen to exp(-40) of its value at the
    nucleus. a_min and a_max are the smallest and largest exponent the
    function itself uses.
    """
    smallest = function["exponents"][0]
    largest = function["exponents"][-1]
    first = GRID_START_FACTOR / math.sqrt(largest)
    last = math.sqrt(GRID_END_EXPONENT / smallest)
    return np.exp(np.linspace(math.log(first), math.log(last),
                              int(points)))


def running_integral(radii, values, slopes, power):
    """Return the integral from 0 to each grid point of a function
    whose values and whose slopes (d/dr) on the grid are given.

    The grid is evenly spaced in t = ln r, with step h. In that
    variable the integrand is g = values * r and its derivative is
    dg/dt = r * (slopes * r + values). Each step is the trapezoid rule
    with its first correction, which uses the slope at the two ends,

    ##  h/2 (g_a + g_b)  +  h^2/12 (g'_a - g'_b) ,

    and whose error is of order h^4. Because the slope is known in
    closed form, nothing is differentiated numerically.

    Inside the first point the function is its leading term, a
    constant times r^power, whose integral from 0 is
    values * r / (power + 1).
    """
    step = math.log(radii[1] / radii[0])
    in_t = values * radii
    slope_in_t = radii * (slopes * radii + values)
    pieces = (0.5 * step * (in_t[:-1] + in_t[1:])
              + step * step / 12.0 * (slope_in_t[:-1] - slope_in_t[1:]))
    total = np.empty_like(radii)
    total[0] = values[0] * radii[0] / (power + 1)
    total[1:] = total[0] + np.cumsum(pieces)
    return total


def enclosed_probability(function, radii, values=None):
    """Return E(r), the integral of P^2 from 0 to each grid point.

    E at the last point should equal the exact norm of the function;
    the difference is the accuracy of everything taken from E, and the
    report states it for every function (``grid_norm_error``).
    """
    if values is None:
        values = evaluate(function, radii)
    density = values["P"] ** 2
    density_slope = 2.0 * values["P"] * values["P1"]
    return running_integral(radii, density, density_slope,
                            2 * (function["l"] + 1))


def enclosed_at(radius, radii, enclosed, norm, power):
    """Return E at one radius, by interpolation on the grid.

    Between two grid points E is taken to vary linearly with ln r.
    Inside the first point it follows its leading power, r^(power+1);
    beyond the last it is the norm. A radius of 0 gives 0 and an
    infinite one gives the norm.
    """
    if radius <= 0.0:
        return 0.0
    if radius >= radii[-1]:
        return norm
    if radius <= radii[0]:
        return enclosed[0] * (radius / radii[0]) ** (power + 1)
    return float(np.interp(math.log(radius), np.log(radii), enclosed))


def radius_enclosing(share, radii, enclosed, norm):
    """Return the radius inside which a share of the electron is found.

    The interval of the grid that holds it is found, and the radius is
    placed in it by taking E to vary linearly with ln r.
    """
    target = share * norm
    index = int(np.searchsorted(enclosed, target))
    if index <= 0:
        return float(radii[0])
    if index >= len(radii):
        return float(radii[-1])
    fraction = (target - enclosed[index - 1]) / (
        enclosed[index] - enclosed[index - 1])
    return float(radii[index - 1]
                 * (radii[index] / radii[index - 1]) ** fraction)


# --------------------------------------------------------------------- #
#                     The measures of one function                       #
# --------------------------------------------------------------------- #

def find_roots(function, radii, values, which, tolerance):
    """Return the radii where one of G, B1, B2 changes sign, ascending.

    ``values`` holds that quantity on the grid and ``which`` is its
    name ("G", "B1" or "B2"). A change of sign between two
    neighbouring points is narrowed by bisection, halving the interval
    in ln r and evaluating the closed form at each trial radius, until
    the interval is narrower than ``tolerance`` times the radius.
    """
    roots = []
    for index in range(1, len(radii)):
        before = values[index - 1]
        after = values[index]
        if before == 0.0:
            roots.append(float(radii[index - 1]))
            continue
        if before * after < 0.0:
            low = float(radii[index - 1])
            high = float(radii[index])
            sign_low = math.copysign(1.0, before)
            while (high - low) > tolerance * high:
                middle = math.sqrt(low * high)
                if middle <= low or middle >= high:
                    break
                value = float(evaluate(function, middle)[which][0])
                if value == 0.0:
                    low = high = middle
                elif math.copysign(1.0, value) == sign_low:
                    low = middle
                else:
                    high = middle
            roots.append(math.sqrt(low * high))
    return roots


def widest_gaussian(function):
    """Return the widest single Gaussian available to a function.

    It is r^(l+1) exp(-a_min r^2), a_min being the smallest exponent
    the function uses, scaled to unit norm. No function built from the
    same list falls off more slowly at large r, so its mean radius and
    its 99% radius are the yardstick against which a reach is stated.

    A reach can exceed 1. A function with nodes cancels its own inner
    part against the tighter Gaussians, and what is left lies further
    out than this Gaussian alone (the 4s of silicon's contracted
    basis has 1.5 times its mean radius). A reach above 1 says the
    same as a reach near 1, more strongly: the outer lobe is as far
    out as the list can put it.
    """
    exponents = function["exponents"][:1].copy()
    power = function["l"] + 1
    norm = interFit.exact_norm(exponents, power, np.array([1.0]))
    return {"n": function["l"] + 1, "l": function["l"], "two_j": 0,
            "exponents": exponents,
            "coefficients": np.array([1.0 / math.sqrt(norm)])}


def analyse_function(function, limits, with_reach=True):
    """Compute every measure of one function.

    Returns ``(record, work)``. ``record`` holds the measures, under
    the names listed below; ``work`` holds the grid, the function on
    it and E(r), for the comparisons and the plot.

    Identity (copied from the function): ``n``, ``l``, ``two_j``,
    ``role``, ``basis``, ``energy``, ``small_weight``, ``label``.

    ``norm``, ``grid_norm_error``
        The exact integral of P^2, and how far the integral on the
        grid is from it (the accuracy of every radius that encloses a
        share, and of the lobe weights).

    ``nodes``, ``lobe_weights``, ``significant_nodes``,
    ``expected_nodes``
        A node is a radius above zero where P changes sign. The lobe
        weights are the shares of the electron from the nucleus to the
        first node, between each two nodes, and beyond the last; they
        add up to 1. A node is *significant* if the lobes on both
        sides of it hold more than ``limits["lobe_weight"]``. A lobe
        below the limit is merged into what lies inside it before the
        next node is judged, so a run of ripples in a vanishing tail
        counts as nothing. An orbital has n - l - 1 nodes.

    ``peaks``, ``peak_heights``, ``peak_radius``
        The maxima of P^2 lie where dP/dr = 0 (its minima are the
        nodes). ``peaks`` lists those radii; ``peak_heights`` the
        value of P^2 there as a fraction of the highest; and
        ``peak_radius`` is the radius of the highest: the most
        probable distance of the electron from the nucleus.

    ``mean_radius``, ``rms_radius``, ``r50``, ``r90``, ``r99``
        The average distance (integral of P^2 r), the square root of
        the integral of P^2 r^2, and the radii inside which 50%, 90%
        and 99% of the electron is found.

    ``widest_mean``, ``widest_r99``, ``reach_mean``, ``reach_r99``
        The mean radius and 99% radius of the widest Gaussian the
        function's list allows (``widest_gaussian``), and the
        function's own as fractions of them.

    ``fall_at_r90``, ``fall_at_r99``, ``orbital_fall``, ``bound``
        The rate of fall -(dP/dr)/P at the two radii. A bound orbital
        of energy E falls as exp(-q r) with q = sqrt(-2E), a constant
        rate, given as ``orbital_fall`` when the energy is known and
        negative. A sum of Gaussians ends as exp(-a_min r^2), whose
        rate of fall grows with r without limit.

    ``inflections``, ``expected_inflections``
        An orbital obeys P'' = [l(l+1)/r^2 + 2(V - E)] P, so its
        curvature changes sign only at its nodes and at its *turning
        points*, where the bracket vanishes: one for l = 0 (the outer
        one) and two for l > 0 (an inner one as well, made by the
        l(l+1)/r^2 term). The expected number is therefore
        (n - l - 1) + (1 or 2). ``inflections`` lists the radii where
        the curvature of this function changes sign and the function
        is larger than ``limits["bend_threshold"]`` times its largest
        value. The inflection that belongs to a significant node is
        kept whatever the threshold says (P is near zero there), and
        is recognized by lying within one grid step of the node.
        Each inflection beyond the expected number is a bend that the
        equation of an orbital does not put there.

    ``largest_coefficient``, ``cancellation``
        The largest coefficient in size, and the fitter's cancellation
        factor: how many times larger the terms of the norm are than
        the norm.

    ``with_reach`` false leaves the reach out; it is used only for
    the widest Gaussian itself, whose reach is 1 by definition.
    """
    power = function["l"] + 1
    tolerance = limits["root_tolerance"]
    radii = make_grid(function, limits["points"])
    values = evaluate(function, radii)
    norm = exact_norm(function)
    enclosed = enclosed_probability(function, radii, values)
    largest = float(np.max(np.abs(values["P"])))

    def enclosed_here(radius):
        return enclosed_at(radius, radii, enclosed, norm, 2 * power)

    def value_at(radius, which):
        return float(evaluate(function, radius)[which][0])

    # --- nodes and lobes ---
    nodes = find_roots(function, radii, values["G"], "G", tolerance)
    edges = [0.0] + nodes + [math.inf]
    lobe_weights = [
        (enclosed_here(edges[index + 1]) - enclosed_here(edges[index]))
        / norm for index in range(len(edges) - 1)]
    significant_nodes = []
    weight_inside = lobe_weights[0]
    for index, node in enumerate(nodes):
        weight_outside = sum(lobe_weights[index + 1:])
        if (weight_inside > limits["lobe_weight"]
                and weight_outside > limits["lobe_weight"]
                and lobe_weights[index + 1] > limits["lobe_weight"]):
            significant_nodes.append(node)
            weight_inside = lobe_weights[index + 1]
        else:
            weight_inside += lobe_weights[index + 1]

    # --- peaks: the maxima of P^2 are the zeros of dP/dr ---
    peaks = find_roots(function, radii, values["B1"], "B1", tolerance)
    if not peaks:
        raise ValueError(
            f"the function {function_label(function)} has no maximum"
            " on its grid; it is not a radial function")
    heights = [value_at(radius, "P") ** 2 for radius in peaks]
    highest = max(heights)
    peak_radius = peaks[heights.index(highest)]
    peak_heights = [height / highest for height in heights]

    # --- position and extent ---
    mean_radius = pair_integral(function, function, 1) / norm
    rms_radius = math.sqrt(pair_integral(function, function, 2) / norm)
    r50, r90, r99 = (radius_enclosing(share, radii, enclosed, norm)
                     for share in (0.50, 0.90, 0.99))

    # --- tail ---
    fall_at_r90 = -value_at(r90, "P1") / value_at(r90, "P")
    fall_at_r99 = -value_at(r99, "P1") / value_at(r99, "P")
    energy = function.get("energy")
    bound = None if energy is None else bool(energy < 0.0)
    orbital_fall = math.sqrt(-2.0 * energy) if bound else None

    # --- bends ---
    grid_ratio = float(radii[1] / radii[0])
    inflections = []
    for radius in find_roots(function, radii, values["B2"], "B2",
                             tolerance):
        at_node = any(node / grid_ratio <= radius <= node * grid_ratio
                      for node in significant_nodes)
        if at_node or abs(value_at(radius, "P")) > (
                limits["bend_threshold"] * largest):
            inflections.append(radius)
    expected_inflections = (function["n"] - function["l"] - 1) + (
        1 if function["l"] == 0 else 2)

    record = {
        "label": function_label(function),
        "n": function["n"], "l": function["l"],
        "two_j": function["two_j"],
        "role": function.get("role"), "basis": function.get("basis"),
        "energy": energy, "small_weight": function.get("small_weight"),
        "bound": bound,
        "norm": norm,
        "grid_norm_error": abs(float(enclosed[-1]) - norm),
        "nodes": nodes, "lobe_weights": lobe_weights,
        "significant_nodes": significant_nodes,
        "expected_nodes": function["n"] - function["l"] - 1,
        "peak_radius": peak_radius, "peaks": peaks,
        "peak_heights": peak_heights,
        "mean_radius": mean_radius, "rms_radius": rms_radius,
        "r50": r50, "r90": r90, "r99": r99,
        "fall_at_r90": fall_at_r90, "fall_at_r99": fall_at_r99,
        "orbital_fall": orbital_fall,
        "inflections": inflections,
        "expected_inflections": expected_inflections,
        "largest_coefficient": float(
            np.max(np.abs(function["coefficients"]))),
        "cancellation": interFit.cancellation_factor(
            function["exponents"], power, function["coefficients"]),
    }

    # --- reach against the limit of the list ---
    if with_reach:
        widest = widest_gaussian(function)
        widest_record = analyse_function(widest, limits,
                                         with_reach=False)[0]
        record["widest_mean"] = widest_record["mean_radius"]
        record["widest_r99"] = widest_record["r99"]
        record["reach_mean"] = mean_radius / widest_record["mean_radius"]
        record["reach_r99"] = r99 / widest_record["r99"]

    work = {"radii": radii, "P": values["P"], "enclosed": enclosed,
            "norm": norm}
    return record, work


# --------------------------------------------------------------------- #
#                       The measures of a basis                          #
# --------------------------------------------------------------------- #

def analyse_basis(basis, limits):
    """Compute the measures of every function and of the basis.

    Returns a dict with

      ``records``, ``works``  as ``analyse_function`` returns them,
                   one for each function, in the order of the basis
      ``order``    for each two neighbouring functions of one l (and
                   one j, where j is kept), sorted by n: whether the
                   mean radius, and whether the peak radius, of the
                   higher fails to exceed that of the lower
      ``overlaps`` for each such group, the table of overlap integrals
                   between its functions, each divided by the square
                   roots of the two norms. The solutions of one solve
                   are orthogonal, so anything but 0 off the diagonal
                   measures the rounding of the file; fitted functions
                   are not, and the table shows by how much.
      ``lists``    for each l that has a function: the number of
                   exponents it uses, the smallest and the largest,
                   and the smallest and largest ratio between
                   neighbours
    """
    functions = basis["functions"]
    analysed = [analyse_function(function, limits)
                for function in functions]
    records = [record for record, _ in analysed]
    works = [work for _, work in analysed]

    groups = {}
    for index, function in enumerate(functions):
        groups.setdefault((function["l"], function["two_j"]),
                          []).append(index)

    order = []
    overlaps = []
    for (ang_mom, two_j) in sorted(groups):
        members = sorted(groups[(ang_mom, two_j)],
                         key=lambda index: functions[index]["n"])
        for lower, upper in zip(members[:-1], members[1:]):
            order.append({
                "l": ang_mom, "two_j": two_j,
                "lower": records[lower]["label"],
                "upper": records[upper]["label"],
                "mean_lower": records[lower]["mean_radius"],
                "mean_upper": records[upper]["mean_radius"],
                "peak_lower": records[lower]["peak_radius"],
                "peak_upper": records[upper]["peak_radius"],
                "mean_falls": bool(records[upper]["mean_radius"]
                                   <= records[lower]["mean_radius"]),
                "peak_falls": bool(records[upper]["peak_radius"]
                                   <= records[lower]["peak_radius"])})
        table = [[pair_integral(functions[row], functions[column], 0)
                  / math.sqrt(records[row]["norm"]
                              * records[column]["norm"])
                  for column in members] for row in members]
        overlaps.append({"l": ang_mom, "two_j": two_j,
                         "labels": [records[index]["label"]
                                    for index in members],
                         "table": table})

    lists = {}
    for ang_mom in range(NUM_ANG_MOM):
        of_this_l = [function for function in functions
                     if function["l"] == ang_mom]
        if not of_this_l:
            continue
        # The longest set of exponents among the functions of this l.
        #   (In a basis file all are the same; in a 'dirac' record a
        #   function may end one exponent sooner than its partner.)
        exponents = max((function["exponents"]
                         for function in of_this_l), key=len)
        ratios = exponents[1:] / exponents[:-1]
        lists[orw.ORBITAL_LETTERS[ang_mom]] = {
            "count": int(len(exponents)),
            "smallest": float(exponents[0]),
            "largest": float(exponents[-1]),
            "ratio_min": float(np.min(ratios)) if len(ratios) else None,
            "ratio_max": float(np.max(ratios)) if len(ratios) else None}

    return {"records": records, "works": works, "order": order,
            "overlaps": overlaps, "lists": lists}


# --------------------------------------------------------------------- #
#                    Comparison with a reference                         #
# --------------------------------------------------------------------- #

def load_grasp_reference(definition_path, kind, fit_defaults=None):
    """Read the Grasp2K orbitals that a basis definition names.

    A basis definition of the fitter (``interFit.py``) says, orbital
    by orbital, which finished Grasp2K run each is taken from. That
    matters: an orbital the neutral atom does not occupy exists in
    Grasp2K only as the orbital of an ion, and which ion is what a
    definition records. This program therefore never chooses a run.

    The runs are read by the fitter's own ``load_functions``, the one
    reader of them. ``kind`` is set here, whatever the definition file
    says: "one_component" (the two j partners of an orbital combined,
    to set beside the one function of a basis file) or
    "two_component" (the partners kept apart, to set beside the
    functions of a 'dirac' record).

    Returns a dict with the common radial grid of the runs (``radii``)
    and its integration weights (``weights``), the definition's
    ``sign_threshold``, and ``items``: label -> the fitter's item,
    which holds ``run``, ``class``, ``original`` (the orbital as
    Grasp2K gave it), ``target`` (after the compression the
    definition asks for) and ``compressed``.
    """
    if fit_defaults is None:
        fit_defaults = interFit.load_defaults()
    definition = interFit.load_definition(definition_path, fit_defaults)
    if kind not in ("one_component", "two_component"):
        raise ValueError(f"'{kind}' is not a kind this report compares")
    definition["kind"] = kind
    runs, items, _ = interFit.load_functions(definition)
    any_run = runs[sorted(runs)[0]]
    return {"path": definition_path, "radii": any_run["r"],
            "weights": any_run["weights"],
            "sign_threshold": definition["sign_threshold"],
            "items": {item["label"]: item for item in items}}


def running_total(weights, values):
    """Return the integral from the first grid point to each point.

    ``weights`` are those of the trapezoid rule with the two end
    points already halved (``org_radwavefn.grid_weights``), so that
    the whole integral is ``np.sum(weights * values)``. The whole
    contribution of point k is therefore c_k = weights_k * values_k,
    with the first and last doubled, and the integral up to point i is

    ##  total_i = total_(i-1) + (c_(i-1) + c_i) / 2 ,   total_0 = 0 .

    A plain cumulative sum of ``weights * values`` is not this. It
    credits the whole of a point's weight at the point, where half of
    it belongs to the interval beyond, and so reaches any given share
    of the total half a grid step too soon. On a Grasp2K grid, whose
    neighbouring radii differ by 5%, that is 2.5% of the radius.
    """
    whole = np.array(weights * values, dtype=float)
    whole[0] *= 2.0
    whole[-1] *= 2.0
    total = np.zeros_like(whole)
    total[1:] = np.cumsum(0.5 * (whole[:-1] + whole[1:]))
    return total


def crossing_radii(radii, running, shares):
    """Return the radii at which a running total first reaches the
    given shares of its final value, or None for each if the total is
    zero. Between grid points the total is taken to vary linearly."""
    total = float(running[-1])
    if not total > 0.0:
        return [None for _ in shares]
    return [float(np.interp(share * total, running, radii))
            for share in shares]


def compare_on_grid(basis_values, reference_values, radii, weights,
                    record, sign_threshold):
    """Compare a basis function with a reference given on a grid.

    Both are P(r) on the reference's grid; ``weights`` turn a sum over
    its points into an integral over r. ``record`` is the basis
    function's own record from ``analyse_function``. Returns

      ``overlap``     integral of P_basis P_ref: 1 for equal functions
      ``distance``    square root of the integral of
                      (P_basis - P_ref)^2: 0 for equal functions. This
                      is the fitter's ``fit_error``.
      ``d10, d50, d90``  where the difference lies: the radii inside
                      which 10%, 50% and 90% of the integral of the
                      squared difference has accumulated
      ``ref_mean, ref_peak, ref_r99, ref_nodes_count, ref_nodes``
                      the reference's own mean radius, peak radius,
                      99% radius and nodes, found on its grid
      ``mean_difference, peak_difference, r99_difference,
      nodes_difference``  the basis function's value minus the
                      reference's
      ``outside_share``  the share of the reference electron lying
                      beyond the basis function's 99% radius: 0.01 for
                      equal functions

    The sign of the reference is chosen to make the overlap positive,
    because the two were given their signs by different rules.

    Accuracy. A radius placed between two points of the reference's
    grid (``ref_r99``, ``d10``, ``d50``, ``d90``, and through them
    ``r99_difference``) is found by a straight line across that
    interval. On a Grasp2K grid, whose neighbouring radii differ by
    5%, such a radius is good to about half a percent.
    """
    reference_values = np.array(reference_values, dtype=float)
    overlap = float(np.sum(weights * basis_values * reference_values))
    if overlap < 0.0:
        reference_values = -reference_values
        overlap = -overlap
    difference = basis_values - reference_values
    difference_running = running_total(weights, difference**2)
    distance = math.sqrt(max(0.0, float(np.sum(weights
                                               * difference**2))))
    d10, d50, d90 = crossing_radii(radii, difference_running,
                                   (0.1, 0.5, 0.9))

    density = reference_values**2
    density_running = running_total(weights, density)
    ref_norm = float(np.sum(weights * density))
    ref_mean = float(np.sum(weights * density * radii)) / ref_norm
    ref_r99 = float(np.interp(0.99 * ref_norm, density_running, radii))

    # The nodes of the reference: sign changes between consecutive
    #   points that are above the threshold, each placed at the zero
    #   of the straight line through the two points.
    largest = float(np.max(np.abs(reference_values)))
    kept = np.nonzero(np.abs(reference_values)
                      > sign_threshold * largest)[0]
    ref_nodes = []
    for before, after in zip(kept[:-1], kept[1:]):
        value_before = reference_values[before]
        value_after = reference_values[after]
        if value_before * value_after < 0.0:
            ref_nodes.append(float(
                radii[before] - value_before
                * (radii[after] - radii[before])
                / (value_after - value_before)))
    ref_nodes_count = interFit.sign_changes(reference_values,
                                            sign_threshold)

    # The peak of the reference: the top of the parabola through the
    #   highest point of P^2 and its two neighbours.
    top = int(np.argmax(density))
    ref_peak = float(radii[top])
    if 0 < top < len(radii) - 1:
        x_0, x_1, x_2 = radii[top - 1:top + 2]
        y_0, y_1, y_2 = density[top - 1:top + 2]
        denominator = (x_0 - x_1) * (x_0 - x_2) * (x_1 - x_2)
        curve = (x_2 * (y_1 - y_0) + x_1 * (y_0 - y_2)
                 + x_0 * (y_2 - y_1)) / denominator
        slope = (x_2**2 * (y_0 - y_1) + x_1**2 * (y_2 - y_0)
                 + x_0**2 * (y_1 - y_2)) / denominator
        if curve < 0.0:
            ref_peak = float(-slope / (2.0 * curve))

    outside_share = 1.0 - float(np.interp(
        record["r99"], radii, density_running)) / ref_norm

    return {
        "overlap": overlap, "distance": distance,
        "d10": d10, "d50": d50, "d90": d90,
        "ref_mean": ref_mean, "ref_peak": ref_peak, "ref_r99": ref_r99,
        "ref_nodes_count": int(ref_nodes_count), "ref_nodes": ref_nodes,
        "outside_share": outside_share,
        "mean_difference": record["mean_radius"] - ref_mean,
        "peak_difference": record["peak_radius"] - ref_peak,
        "r99_difference": record["r99"] - ref_r99,
        "nodes_difference": (len(record["significant_nodes"])
                             - int(ref_nodes_count))}


def compare_with_grasp(function, record, reference):
    """Compare one function with the Grasp2K orbital of its label.

    The basis function is evaluated on the reference's own grid (a
    sum of Gaussians can be evaluated anywhere; a Grasp2K orbital
    exists only on its grid). The comparison is with the orbital as
    Grasp2K gave it. Where the definition compressed that orbital
    before fitting it, the overlap and the distance are also given
    against the compressed one (``overlap_target``,
    ``distance_target``), since that is what a fitted basis was asked
    to reproduce.

    Returns {"reference": "none"} if the definition has no orbital of
    this label.
    """
    item = reference["items"].get(function_label(function))
    if item is None:
        return {"reference": "none"}
    radii = reference["radii"]
    weights = reference["weights"]
    basis_values = interFit.evaluate_fit(
        radii, function["exponents"], function["l"] + 1,
        function["coefficients"])
    result = {"reference": "grasp", "run": item["run"],
              "class": item["class"],
              "compressed": bool(item["compressed"])}
    result.update(compare_on_grid(
        basis_values, item["original"], radii, weights, record,
        reference["sign_threshold"]))
    if item["compressed"]:
        against_target = compare_on_grid(
            basis_values, item["target"], radii, weights, record,
            reference["sign_threshold"])
        result["overlap_target"] = against_target["overlap"]
        result["distance_target"] = against_target["distance"]
    return result


def compare_with_basis(function, record, other, other_analysis, limits):
    """Compare one function with the function of the same label in
    another basis.

    Both are sums of Gaussians, so the overlap is a closed form, and
    the distance follows from it: for two functions of unit norm the
    integral of the squared difference is 2 - 2 * overlap. Where the
    difference lies is found on a grid wide enough for both, with the
    same rule as the enclosed probability.

    Returns the same names as ``compare_on_grid``, or
    {"reference": "none"} if the other basis has no such function.
    """
    partner = None
    for index, candidate in enumerate(other["functions"]):
        if (candidate["n"], candidate["l"], candidate["two_j"]) == (
                function["n"], function["l"], function["two_j"]):
            partner = index
    if partner is None:
        return {"reference": "none"}
    other_function = other["functions"][partner]
    other_record = other_analysis["records"][partner]
    other_work = other_analysis["works"][partner]

    overlap = pair_integral(function, other_function, 0) / math.sqrt(
        record["norm"] * other_record["norm"])
    sign = -1.0 if overlap < 0.0 else 1.0
    overlap = abs(overlap)
    distance = math.sqrt(max(0.0, 2.0 - 2.0 * overlap))

    # Where the difference lies, on the wider of the two grids.
    power = function["l"] + 1
    first = min(GRID_START_FACTOR / math.sqrt(f["exponents"][-1])
                for f in (function, other_function))
    last = max(math.sqrt(GRID_END_EXPONENT / f["exponents"][0])
               for f in (function, other_function))
    radii = np.exp(np.linspace(math.log(first), math.log(last),
                               int(limits["points"])))
    ours = evaluate(function, radii)
    theirs = evaluate(other_function, radii)
    scale_ours = 1.0 / math.sqrt(record["norm"])
    scale_theirs = sign / math.sqrt(other_record["norm"])
    difference = scale_ours * ours["P"] - scale_theirs * theirs["P"]
    difference_slope = (scale_ours * ours["P1"]
                        - scale_theirs * theirs["P1"])
    running = running_integral(radii, difference**2,
                               2.0 * difference * difference_slope,
                               2 * power)
    d10, d50, d90 = crossing_radii(radii, running, (0.1, 0.5, 0.9))

    outside_share = 1.0 - enclosed_at(
        record["r99"], other_work["radii"], other_work["enclosed"],
        other_record["norm"], 2 * power) / other_record["norm"]

    return {
        "reference": "basis", "overlap": overlap, "distance": distance,
        "d10": d10, "d50": d50, "d90": d90,
        "ref_mean": other_record["mean_radius"],
        "ref_peak": other_record["peak_radius"],
        "ref_r99": other_record["r99"],
        "ref_nodes_count": len(other_record["significant_nodes"]),
        "ref_nodes": list(other_record["significant_nodes"]),
        "outside_share": outside_share,
        "mean_difference": (record["mean_radius"]
                            - other_record["mean_radius"]),
        "peak_difference": (record["peak_radius"]
                            - other_record["peak_radius"]),
        "r99_difference": record["r99"] - other_record["r99"],
        "nodes_difference": (len(record["significant_nodes"])
                             - len(other_record["significant_nodes"]))}


# --------------------------------------------------------------------- #
#                              Findings                                  #
# --------------------------------------------------------------------- #

def radii_text(radii, most=6):
    """Write a short list of radii for a sentence."""
    shown = ", ".join(f"{radius:.3f}" for radius in radii[:most])
    return shown + (", ..." if len(radii) > most else "")


def collect_findings(analysis, limits):
    """List every measure that crossed a limit.

    Each finding is a dict with ``kind``, ``function`` (the label of
    the function, or of the pair), ``value``, ``limit`` (None where
    the finding is not a comparison with a limit) and ``text``, one
    sentence for the reader. The kinds, in the order they are listed:

      norm          the norm is further from 1 than the tolerance
      nodes         the number of significant nodes is not n - l - 1
      unbound       a valence function has an energy that is not
                    negative: the neutral atom does not bind an
                    electron there, so the function is not one of its
                    orbitals but the next solution the list allows
      reach         the function reaches more than the limit of what
                    its list allows
      bends         more inflections than an orbital has
      cancellation  the cancellation factor is above its limit
      order         a function of higher n does not lie outside the
                    one below it

    Fewer inflections than expected is not a finding: the expected
    number assumes a bound orbital with an outer turning point, and a
    function without one is already listed as unbound or as pressed
    against its list.
    """
    findings = []

    def add(kind, label, value, limit, text):
        findings.append({"kind": kind, "function": label,
                         "value": value, "limit": limit, "text": text})

    for record in analysis["records"]:
        label = record["label"]
        departure = abs(record["norm"] - 1.0)
        if departure > limits["norm_tolerance"]:
            add("norm", label, record["norm"], limits["norm_tolerance"],
                f"{label} has a norm of {record['norm']:.8f}; it"
                f" should be 1 to {limits['norm_tolerance']:.0e}.")
        found_nodes = len(record["significant_nodes"])
        if found_nodes != record["expected_nodes"]:
            add("nodes", label, found_nodes, record["expected_nodes"],
                f"{label} has {found_nodes} significant"
                f" node{'s' if found_nodes != 1 else ''} where"
                f" {record['expected_nodes']} are expected.")
        if (record["role"] == "valence" and record["energy"] is not None
                and record["energy"] >= 0.0):
            add("unbound", label, record["energy"], 0.0,
                f"{label} has positive energy"
                f" ({record['energy']:+.4f} Hartree): not an orbital"
                " of the neutral atom.")
        reach = max(record["reach_mean"], record["reach_r99"])
        if reach > limits["reach_limit"]:
            add("reach", label, reach, limits["reach_limit"],
                f"{label} reaches {reach:.2f} of the widest Gaussian"
                f" its list allows (limit {limits['reach_limit']:.2f}).")
        found_bends = len(record["inflections"])
        if found_bends > record["expected_inflections"]:
            add("bends", label, found_bends,
                record["expected_inflections"],
                f"{label} has {found_bends} inflections where"
                f" {record['expected_inflections']} are expected; they"
                f" lie at r = {radii_text(record['inflections'])} Bohr.")
        if record["cancellation"] > limits["cancellation_limit"]:
            add("cancellation", label, record["cancellation"],
                limits["cancellation_limit"],
                f"{label} has a cancellation factor of"
                f" {record['cancellation']:.1e} (limit"
                f" {limits['cancellation_limit']:.0e}).")

    for pair in analysis["order"]:
        if pair["mean_falls"] or pair["peak_falls"]:
            parts = []
            if pair["mean_falls"]:
                parts.append(f"mean radius {pair['mean_upper']:.3f}"
                             f" against {pair['mean_lower']:.3f} Bohr")
            if pair["peak_falls"]:
                parts.append(f"peak radius {pair['peak_upper']:.3f}"
                             f" against {pair['peak_lower']:.3f} Bohr")
            add("order", f"{pair['upper']}/{pair['lower']}",
                pair["mean_upper"] - pair["mean_lower"], None,
                f"{pair['upper']} lies inside {pair['lower']}: "
                + "; ".join(parts) + ".")
    return findings


# --------------------------------------------------------------------- #
#                           What is written                              #
# --------------------------------------------------------------------- #

# The entries of one function in the record file, in the order written.
FUNCTION_KEYS = (
    "label", "n", "l", "two_j", "role", "basis", "energy",
    "small_weight", "bound", "norm", "grid_norm_error", "nodes",
    "lobe_weights", "significant_nodes", "expected_nodes",
    "peak_radius", "peaks", "peak_heights", "mean_radius",
    "rms_radius", "r50", "r90", "r99", "widest_mean", "widest_r99",
    "reach_mean", "reach_r99", "fall_at_r90", "fall_at_r99",
    "orbital_fall", "inflections", "expected_inflections",
    "largest_coefficient", "cancellation")


def format_record_toml(report):
    """Return the text of the record file.

    Numbers and text are formed by the fitter's ``toml_value``, so the
    two programs write them one way. An absent value is left out, as
    TOML has no way to write "nothing".
    """
    lines = ['program = "basisQuality"']
    lines += interFit.toml_pairs(report["sources"])
    # A plain entry must come before the first table: in TOML, one
    #   written after a table header would belong to that table.
    if report["absent_from_basis"]:
        lines.append("absent_from_basis = "
                     + interFit.toml_value(report["absent_from_basis"]))
    lines += ["", "[limits]"]
    lines += interFit.toml_pairs(report["limits"], LIMIT_KEYS)
    for letter, entry in report["analysis"]["lists"].items():
        lines += ["", f"[list.{letter}]"]
        lines += interFit.toml_pairs(entry)
    for index, record in enumerate(report["analysis"]["records"]):
        lines += ["", "[[function]]"]
        lines += interFit.toml_pairs(record, FUNCTION_KEYS)
        if report["comparisons"] is not None:
            lines += ["", "[function.reference]"]
            lines += interFit.toml_pairs(report["comparisons"][index])
    for pair in report["analysis"]["order"]:
        lines += ["", "[[order]]"]
        lines += interFit.toml_pairs(pair)
    for group in report["analysis"]["overlaps"]:
        lines += ["", "[[overlaps]]"]
        lines += interFit.toml_pairs(group)
    for finding in report["findings"]:
        lines += ["", "[[finding]]"]
        lines += interFit.toml_pairs(finding)
    return "\n".join(lines) + "\n"


def number_text(value, pattern, width):
    """Format a number for the table, or a dash if there is none."""
    if value is None:
        return "-".rjust(width)
    return format(value, pattern).rjust(width)


def format_table(report):
    """Return the text of the table, for a person.

    One line for each function, then the order of the functions, then
    the comparison with the reference if there is one, then the
    findings.
    """
    analysis = report["analysis"]
    limits = report["limits"]
    sources = report["sources"]
    lines = ["Basis-quality report",
             f"  basis:     {sources['basis']}"]
    if sources.get("record"):
        lines.append(f"  record:    {sources['record']}"
                     f" (equation {sources.get('equation')})")
    else:
        lines.append("  record:    none (energies are not known)")
    if sources["reference_kind"] == "none":
        lines.append("  reference: none")
    else:
        lines.append(f"  reference: {sources['reference']}"
                     f" ({sources['reference_kind']})")
    lines.append(
        f"  limits:    lobe weight {limits['lobe_weight']:.0e},"
        f" reach {limits['reach_limit']:.2f},"
        f" bend threshold {limits['bend_threshold']:.0e},"
        f" {limits['points']} grid points")
    lines += [
        "",
        "Radii in Bohr, energies in Hartree. 'nodes' and 'bends' are"
        " found/expected;",
        "'reach' is the mean radius as a fraction of that of the"
        " widest Gaussian",
        "the function's list of exponents allows.",
        "",
        f"{'fn':<5}{'basis':<9}{'energy':>11}{'nodes':>7}{'peak':>9}"
        f"{'mean':>9}{'r99':>9}{'reach':>7}{'bends':>7}{'cancel':>10}"]
    for record in analysis["records"]:
        basis_name = ("core" if record["role"] == "core"
                      else BASIS_NAMES.get(record["basis"], "-"))
        nodes = (f"{len(record['significant_nodes'])}"
                 f"/{record['expected_nodes']}")
        bends = (f"{len(record['inflections'])}"
                 f"/{record['expected_inflections']}")
        lines.append(
            f"{record['label']:<5}{basis_name:<9}"
            + number_text(record["energy"], ".4f", 11)
            + f"{nodes:>7}"
            + number_text(record["peak_radius"], ".4f", 9)
            + number_text(record["mean_radius"], ".4f", 9)
            + number_text(record["r99"], ".4f", 9)
            + number_text(record["reach_mean"], ".2f", 7)
            + f"{bends:>7}"
            + number_text(record["cancellation"], ".1e", 10))

    if analysis["order"]:
        lines += ["", "Order of the functions of one l (each should"
                  " lie outside the one before):",
                  f"{'pair':<11}{'mean radii':>20}{'peak radii':>20}"]
        for pair in analysis["order"]:
            mark = "   <-- inside" if (pair["mean_falls"]
                                       or pair["peak_falls"]) else ""
            lines.append(
                f"{pair['lower'] + ' ' + pair['upper']:<11}"
                f"{pair['mean_lower']:>10.4f}{pair['mean_upper']:>10.4f}"
                f"{pair['peak_lower']:>10.4f}{pair['peak_upper']:>10.4f}"
                + mark)

    if report["comparisons"] is not None:
        lines += [
            "",
            "Comparison with the reference. 'overlap' is 1 and"
            " 'distance' 0 for equal",
            "functions; 'd50' is the radius inside which half of the"
            " squared difference",
            "lies; the three differences are basis minus reference;"
            " 'outside' is the",
            "share of the reference beyond the basis function's r99"
            " (0.01 if equal).",
            "",
            f"{'fn':<5}{'run':<14}{'overlap':>9}{'distance':>10}"
            f"{'d50':>8}{'d peak':>9}{'d mean':>9}{'d r99':>9}"
            f"{'outside':>9}"]
        for record, comparison in zip(analysis["records"],
                                      report["comparisons"]):
            if comparison["reference"] == "none":
                lines.append(f"{record['label']:<5}no reference")
                continue
            lines.append(
                f"{record['label']:<5}"
                f"{str(comparison.get('run', '-')):<14}"
                + number_text(comparison["overlap"], ".5f", 9)
                + number_text(comparison["distance"], ".5f", 10)
                + number_text(comparison["d50"], ".3f", 8)
                + number_text(comparison["peak_difference"], "+.4f", 9)
                + number_text(comparison["mean_difference"], "+.4f", 9)
                + number_text(comparison["r99_difference"], "+.4f", 9)
                + number_text(comparison["outside_share"], ".4f", 9))
        if report["absent_from_basis"]:
            lines.append("Orbitals of the reference that the basis"
                         " does not hold: "
                         + ", ".join(report["absent_from_basis"]))

    lines.append("")
    if report["findings"]:
        lines.append(f"Findings ({len(report['findings'])}):")
        lines += [f"  - {finding['text']}"
                  for finding in report["findings"]]
    else:
        lines.append("No findings.")
    return "\n".join(lines) + "\n"


def format_plot(report):
    """Return the text of the plot file: r, then P(r) of every
    function, in columns, on the widest of the functions' grids.

    Each function is given the sign that makes its first peak
    positive, so that the curves of one l start out the same way.
    """
    functions = report["basis"]["functions"]
    records = report["analysis"]["records"]
    first = min(float(work["radii"][0])
                for work in report["analysis"]["works"])
    last = max(float(work["radii"][-1])
               for work in report["analysis"]["works"])
    radii = np.exp(np.linspace(math.log(first), math.log(last),
                               int(report["limits"]["points"])))
    columns = [radii]
    for function, record in zip(functions, records):
        values = evaluate(function, radii)["P"]
        at_first_peak = float(evaluate(function,
                                       record["peaks"][0])["P"][0])
        columns.append(values if at_first_peak >= 0.0 else -values)
    return plot_text(["r"] + [record["label"] for record in records],
                     columns)


def plot_text(names, columns):
    """Return the text of a file of columns: one line of column names,
    then one row for each point.

    The first line holds the names and nothing else, one for each
    column. ``plotgraph.py`` takes its column names from that line, so
    a comment mark in front of them would be read as a name and would
    move every name one column to the right.
    """
    header = "".join(name.rjust(18) for name in names)
    rows = ["".join(f"{column[index]:18.9e}" for column in columns)
            for index in range(len(columns[0]))]
    return header + "\n" + "\n".join(rows) + "\n"


def format_reference_plot(report):
    """Return the text of the second plot file, written when the
    reference is Grasp2K: on the reference's own grid, each compared
    function and its reference side by side.

    A Grasp2K orbital exists only on its grid. Putting it on another
    grid would place this program's interpolation in a picture meant
    to show the orbital, so the basis function is brought to the
    orbital's grid and not the reverse.
    """
    reference = report["reference"]
    radii = reference["radii"]
    weights = reference["weights"]
    names = ["r"]
    columns = [radii]
    for function in report["basis"]["functions"]:
        label = function_label(function)
        item = reference["items"].get(label)
        if item is None:
            continue
        ours = interFit.evaluate_fit(radii, function["exponents"],
                                     function["l"] + 1,
                                     function["coefficients"])
        theirs = np.array(item["original"], dtype=float)
        if float(np.sum(weights * ours * theirs)) < 0.0:
            theirs = -theirs
        names += [label, label + "_ref"]
        columns += [ours, theirs]
    return plot_text(names, columns)


def write_new(path, text):
    """Write a file that must not exist yet."""
    with open(path, "x", encoding="utf-8") as handle:
        handle.write(text)


# --------------------------------------------------------------------- #
#                             The program                                #
# --------------------------------------------------------------------- #

def load_defaults():
    """Read the default values from the resource control file.

    The file is ``basisQualityrc.py`` in the current directory if a
    local copy is present, else in ``$IMAGO_RC``.
    """
    rc_dir = os.getenv('IMAGO_RC')
    if not rc_dir:
        sys.exit("Error: $IMAGO_RC is not set. See instructions.")
    sys.path.insert(1, rc_dir)
    from basisQualityrc import parameters_and_defaults
    return parameters_and_defaults()


def is_basis_file(path):
    """Say whether a file is a basis file, by its first word."""
    with open(path, encoding="ascii", errors="replace") as handle:
        for line in handle:
            words = line.split()
            if words:
                return words[0] == LABEL_NUM_ALPHA
    return False


def checked_limits(defaults, args):
    """Return the limits of this run: the defaults, replaced by what
    the command line gives, each rebuilt as a number and checked."""
    chosen = dict(defaults)
    for key, option in (("lobe_weight", args.lobe_weight),
                        ("reach_limit", args.reach_limit),
                        ("bend_threshold", args.bend_threshold),
                        ("points", args.points)):
        if option is not None:
            chosen[key] = option
    limits = {}
    for key in LIMIT_KEYS:
        if key == "points":
            limits[key] = int(chosen[key])
            if limits[key] < 100:
                raise ValueError("the grid needs at least 100 points")
        else:
            limits[key] = float(chosen[key])
            if not limits[key] > 0.0 or not math.isfinite(limits[key]):
                raise ValueError(f"the limit {key} must be a positive"
                                 " number")
    return limits


def make_report(basis_path, limits, record_path=None,
                definition_path=None, other_basis_path=None,
                fit_defaults=None):
    """Read everything, compute everything, and return the report.

    The report is a dict: ``basis`` (what was read), ``analysis``
    (``analyse_basis``), ``comparisons`` (one for each function, or
    None when there is no reference), ``reference`` (the Grasp2K
    reference, or None), ``findings``, ``limits``, ``sources`` (the
    files read) and ``absent_from_basis`` (labels of the reference
    that the basis lacks).
    """
    if definition_path and other_basis_path:
        raise ValueError("give a definition or another basis to"
                         " compare with, not both")
    sources = {"basis": basis_path, "record": None, "equation": None,
               "reference_kind": "none", "reference": None}

    if is_basis_file(basis_path):
        basis = read_basis_file(basis_path)
        if record_path is None:
            beside = os.path.join(os.path.dirname(basis_path) or ".",
                                  "basisContract.toml")
            if os.path.isfile(beside):
                record_path = beside
        if record_path is not None:
            attach_energies(basis, read_record(record_path), record_path)
            sources["record"] = record_path
        kind = "one_component"
    else:
        if record_path is not None:
            raise ValueError(
                f"{basis_path} is not a basis file, so it is taken as"
                " the record of a 'dirac' run; --record cannot be"
                " given with it")
        basis = functions_of_dirac_record(read_record(basis_path),
                                          basis_path)
        sources["record"] = basis_path
        kind = "two_component"
    sources["equation"] = basis["equation"]

    analysis = analyse_basis(basis, limits)

    comparisons = None
    reference = None
    absent = []
    if definition_path:
        reference = load_grasp_reference(definition_path, kind,
                                         fit_defaults)
        comparisons = [
            compare_with_grasp(function, record, reference)
            for function, record in zip(basis["functions"],
                                        analysis["records"])]
        held = {record["label"] for record in analysis["records"]}
        absent = sorted(label for label in reference["items"]
                        if label not in held)
        sources["reference_kind"] = "definition"
        sources["reference"] = definition_path
    elif other_basis_path:
        if kind == "two_component":
            raise ValueError("a 'dirac' record can be compared with a"
                             " definition only; no basis file holds"
                             " functions of one j")
        other = read_basis_file(other_basis_path)
        other_analysis = analyse_basis(other, limits)
        comparisons = [
            compare_with_basis(function, record, other, other_analysis,
                               limits)
            for function, record in zip(basis["functions"],
                                        analysis["records"])]
        held = {record["label"] for record in analysis["records"]}
        absent = sorted(record["label"]
                        for record in other_analysis["records"]
                        if record["label"] not in held)
        sources["reference_kind"] = "basis"
        sources["reference"] = other_basis_path

    return {"basis": basis, "analysis": analysis,
            "comparisons": comparisons, "reference": reference,
            "findings": collect_findings(analysis, limits),
            "limits": limits, "sources": sources,
            "absent_from_basis": absent}


def parse_command_line(argv, defaults):
    """Parse the command line."""
    parser = argparse.ArgumentParser(
        description="Describe the radial functions of a basis: nodes,"
        " where the electron is most likely and where it is on"
        " average, how far each function reaches against what its"
        " list of Gaussians allows, how smooth it is, and, if a"
        " reference is given, how it differs from the reference."
        " Measures are stated and findings listed; no verdict is"
        " given.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="Files written (never over an existing file):"
        " NAME.txt (the table, also shown), NAME.toml (every"
        " measure), and with --plot NAME.plot.")
    parser.add_argument(
        'basis', metavar='BASIS',
        help='A basis file as the engine reads it (waveFn.dat or'
        ' <element>.wf), or the basisContract.toml of a "dirac" run.')
    parser.add_argument(
        '--record', default=None, metavar='FILE',
        help='The basisContract.toml that goes with a basis file; it'
        ' supplies the energies. Default: the file of that name in'
        ' the directory of BASIS, if there is one; otherwise none.')
    parser.add_argument(
        '--definition', default=None, metavar='FILE',
        help='A basis definition of interFit.py. The Grasp2K orbitals'
        ' of the runs it names are the reference each function is'
        ' compared with. Default: no reference.')
    parser.add_argument(
        '--other-basis', default=None, metavar='FILE',
        help='A second basis file to compare with, function by'
        ' function. Cannot be given with --definition. Default: no'
        ' reference.')
    parser.add_argument(
        '--name', default=DEFAULT_NAME,
        help=f'Stem of the files written. Default: {DEFAULT_NAME}')
    parser.add_argument(
        '--plot', action='store_true',
        help='Also write P(r) of every function in columns. Default:'
        ' not written.')
    parser.add_argument(
        '--points', type=int, default=None,
        help='Points of the grid on which nodes, peaks and bends are'
        f' first located. Default: {defaults["points"]}')
    parser.add_argument(
        '--lobe-weight', type=float, default=None,
        help='A node counts only if the lobe on each side holds more'
        ' than this share of the electron. Default:'
        f' {defaults["lobe_weight"]}')
    parser.add_argument(
        '--reach-limit', type=float, default=None,
        help='A function reaching more than this fraction of what its'
        ' list of Gaussians allows is pointed out. Default:'
        f' {defaults["reach_limit"]}')
    parser.add_argument(
        '--bend-threshold', type=float, default=None,
        help='A bend counts only where the function is larger than'
        ' this fraction of its largest value. Default:'
        f' {defaults["bend_threshold"]}')
    return parser.parse_args(argv)


def main(argv=None, defaults=None, fit_defaults=None):
    """Run the report. Returns the exit status.

    0: the report was made, whatever it found. 1: it could not be
    made; the reason is on standard error.

    ``defaults`` and ``fit_defaults`` let a test supply the resource
    values of this program and of the fitter without an installation.
    """
    if defaults is None:
        defaults = load_defaults()
    args = parse_command_line(argv, defaults)
    try:
        limits = checked_limits(defaults, args)
        name = interFit.checked_name(args.name, "the name")
        paths = {"txt": f"{name}.txt", "toml": f"{name}.toml"}
        if args.plot:
            paths["plot"] = f"{name}.plot"
            if args.definition:
                paths["reference_plot"] = f"{name}.reference.plot"
        # Refuse before any work is done, and before any file is
        #   written, if one of the files is already there.
        for path in paths.values():
            if os.path.exists(path):
                raise ValueError(f"{path} exists; it is not replaced")

        report = make_report(args.basis, limits,
                             record_path=args.record,
                             definition_path=args.definition,
                             other_basis_path=args.other_basis,
                             fit_defaults=fit_defaults)
        table = format_table(report)
        write_new(paths["txt"], table)
        write_new(paths["toml"], format_record_toml(report))
        if "plot" in paths:
            write_new(paths["plot"], format_plot(report))
        if "reference_plot" in paths:
            write_new(paths["reference_plot"],
                      format_reference_plot(report))
        print(table, end="")
    except (ValueError, OSError, tomllib.TOMLDecodeError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    # Everything before this point was a subroutine definition or a
    #   request to import information from external modules. Only now do
    #   we actually start running the program. The purpose of this is to
    #   allow another python program to import *this* script and call its
    #   functions internally.
    record_command()
    sys.exit(main())
