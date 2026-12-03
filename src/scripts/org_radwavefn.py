## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Reader of Grasp2K orbitals for the Gaussian fitter (a library).

Grasp2K solves the Dirac equation for an atom and returns every orbital
on a numerical radial grid. This module reads those orbitals from one
finished run of the driver ``graspElems.py`` and returns them in the
forms the fitter ``interFit.py`` needs. It is imported, never run.

What a run directory holds, as far as this module is concerned:

  rwfn.out      the orbitals as text, written by Grasp2K's ``readrwf``
  record.toml   the driver's record of the run: its configuration, its
                radial grid, and whether it converged

Background a first-time reader needs
------------------------------------
In the Dirac equation an orbital with orbital angular momentum l > 0
splits into two, one for each value of the total angular momentum
j = l - 1/2 and j = l + 1/2. They are called *j partners* below. An s
orbital (l = 0) has only j = 1/2. Each of these orbitals has two radial
functions: a *large component* P(r) and a *small component* Q(r).
Grasp2K normalizes them together, so that the integral of P^2 + Q^2
over r is 1. Both are "r times the radial function": the density of one
electron at radius r, per unit of r, is P^2 + Q^2.

Three kinds of basis can be made from these numbers:

  one_component   the two j partners combined into a single function
                  per (n, l); this is what the engine reads today
  two_component   the two j partners kept apart
  four_component  the large and small components kept apart as well

Everything a function here refuses, it refuses by raising
``ValueError`` with a message that names the file and what was wrong.
The files are read as data only: an integer or a real number is the
whole of what the reader accepts from ``rwfn.out``, and the record is
read with ``tomllib``.
"""

import os
import re
import tomllib

import numpy as np


# The letter of each orbital angular momentum; l is the position.
ORBITAL_LETTERS = "spdf"

# The three sizes of basis, in the order of their numbers 1, 2, 3.
BASIS_NAMES = ["MB", "FB", "EB"]

# The kinds of basis this module can prepare functions for.
KINDS = ("one_component", "two_component", "four_component")

# How far the radii in a file may depart from the grid law its record
#   states before the file is refused. This is a guard on the reading
#   and not a choice of physics: finished runs agree to about 3e-14.
GRID_LAW_LIMIT = 1.0e-8

# The names of runs and of bases become parts of file paths, so they
#   are held to letters, digits, underscore, hyphen and full stop.
NAME_PATTERN = re.compile(r"[A-Za-z0-9_.\-]+")

# An orbital label: a principal quantum number and one letter.
LABEL_PATTERN = re.compile(r"([1-9][0-9]*)([spdf])")

# An entry of an occupation text, for example "3p(2)".
OCCUPATION_PATTERN = re.compile(r"([1-9][0-9]*[spdf])\(([0-9]+)\)")


# --------------------------------------------------------------------- #
#        Conversions between Dirac's kappa and angular momentum          #
# --------------------------------------------------------------------- #

# In the Dirac equation, each non-relativistic orbital with angular
#   momentum l splits into two states with total angular momentum
#   j = l +/- 1/2. The kappa quantum number encodes both l and j:
##    kappa = -(l+1)  for j = l + 1/2
##    kappa =  l      for j = l - 1/2
# The large and small components of the Dirac spinor have different
#   angular momentum: if the large component has l, the small component
#   has l' = l +/- 1 (depending on the sign of kappa).


def lktol(k):
    """Convert Dirac kappa to angular momentum l for the large component.

    For kappa < 0 (j = l + 1/2): l = |kappa| - 1
    For kappa > 0 (j = l - 1/2): l = kappa

    Examples: kappa=-1 -> l=0 (s), kappa=1 -> l=1 (p1/2),
              kappa=-2 -> l=1 (p3/2), kappa=2 -> l=2 (d3/2)
    """
    if k < 0:
        return (-1 * k) - 1
    else:
        return k


def sktol(k):
    """Convert Dirac kappa to angular momentum l for the small component.

    The small component of the Dirac spinor has angular momentum that
    differs from the large component by one unit:
      For kappa < 0: l_small = |kappa|     (= l_large + 1)
      For kappa > 0: l_small = kappa - 1   (= l_large - 1)

    Examples: kappa=-1 -> l_small=1 (small comp of 1s is p-like),
              kappa=1 -> l_small=0 (small comp of 2p1/2 is s-like)
    """
    if k < 0:
        return k * -1
    else:
        return k - 1


def ltosk(l):
    """Convert angular momentum l to both kappa values for the small
    component.

    Returns the two kappa values whose small component has angular
    momentum l. For l=0, only kappa=-1 has an s-like small component,
    so (1, 1) is returned (both map to the same state). For l>0,
    returns (kappa1, kappa2) = (-l, l+1).

    Returns:
        tuple: (kappa1, kappa2) where sktol(kappa_i) == l.
    """
    if l == 0:
        return 1, 1
    else:
        return -1 * l, l + 1


def ltok(l):
    """Convert angular momentum l to both kappa values for the large
    component.

    Returns the two kappa values whose large component has angular
    momentum l. For l=0 (s orbitals), only kappa=-1 exists (j=1/2),
    so (-1, -1) is returned. For l>0, returns (kappa1, kappa2):
      kappa1 = l       (j = l - 1/2)
      kappa2 = -(l+1)  (j = l + 1/2)

    Returns:
        tuple: (kappa1, kappa2) where lktol(kappa_i) == l.
    """
    if l == 0:
        return -1, -1
    else:
        return l, -1 * (l + 1)


def ltolsym(l):
    """Convert angular momentum quantum number l to spectroscopic symbol.

    Mapping: 0->'s', 1->'p', 2->'d', 3->'f', 4->'g'
    """
    if l == 0:
        return "s"
    elif l == 1:
        return "p"
    elif l == 2:
        return "d"
    elif l == 3:
        return "f"
    elif l == 4:
        return "g"


def parse_label(text):
    """Split an orbital label such as ``3p`` into (n, l).

    The label must be digits followed by one of the letters s, p, d, f
    and nothing else, and n must exceed l (there is no 1p or 2d).
    """
    match = LABEL_PATTERN.fullmatch(str(text))
    if match is None:
        raise ValueError(f"'{text}' is not an orbital label such as 3p")
    principal = int(match.group(1))
    ang_mom = ORBITAL_LETTERS.index(match.group(2))
    if principal <= ang_mom:
        raise ValueError(f"orbital '{text}' does not exist: n must"
                         " be greater than l")
    return principal, ang_mom


def format_label(principal, ang_mom):
    """Build the label of an orbital, for example (3, 1) -> ``3p``."""
    return f"{principal}{ORBITAL_LETTERS[ang_mom]}"


# --------------------------------------------------------------------- #
#                      Reading the orbital file                          #
# --------------------------------------------------------------------- #

def to_int(text, where):
    """Read one integer field; ``where`` names the place for a message."""
    try:
        return int(text)
    except ValueError:
        raise ValueError(f"{where}: '{text}' is not an integer") from None


def to_real(text, where):
    """Read one real number, accepting Fortran's ``D`` exponent.

    Fortran writes 0.5D+01 where Python reads 0.5E+01. The field must
    be a single number and nothing else.
    """
    fields = text.split()
    if len(fields) != 1:
        raise ValueError(f"{where}: expected one number, found"
                         f" '{text.strip()}'")
    try:
        return float(fields[0].replace("D", "E").replace("d", "e"))
    except ValueError:
        raise ValueError(f"{where}: '{fields[0]}' is not a"
                         " number") from None


def read_rwfn(path):
    """Read every orbital of a Grasp2K ``rwfn.out`` text file.

    File format:
      - A first line ``G92RWF``.
      - For each orbital: a line of four fields
        ``n  kappa  energy  num_points``; one line holding one number
        (the leading coefficient of the orbital at the nucleus, not
        used here); then three blocks of *num_points* lines each: the
        large component P, the small component Q, and the radii r.

    Every point is kept, the first one (r = 0) included.

    Returns
    -------
    dict
        Keyed by (n, kappa). Each value is a dict with ``energy`` (the
        orbital energy as Grasp2K prints it, in Hartree) and the numpy
        arrays ``p``, ``q`` and ``r``.
    """
    with open(path, "r") as handle:
        lines = handle.readlines()
    if not lines or lines[0].strip() != "G92RWF":
        raise ValueError(f"{path}: the first line is not 'G92RWF'")

    orbitals = {}
    position = 1
    while position < len(lines):
        fields = lines[position].split()
        if not fields:
            position += 1
            continue
        where = f"{path}, line {position + 1}"
        if len(fields) != 4:
            raise ValueError(f"{where}: expected the four fields"
                             " n, kappa, energy, points")
        principal = to_int(fields[0], where)
        kappa = to_int(fields[1], where)
        orbital_energy = to_real(fields[2], where)
        num_points = to_int(fields[3], where)
        if num_points < 2:
            raise ValueError(f"{where}: an orbital needs at least two"
                             " grid points")
        if kappa == 0 or principal <= lktol(kappa):
            raise ValueError(f"{where}: n = {principal}, kappa = {kappa}"
                             " is not an orbital")
        # One line (not used), then the three blocks.
        first = position + 2
        last = first + 3 * num_points
        if last > len(lines):
            raise ValueError(f"{where}: the file ends before the"
                             f" {3 * num_points} values of this orbital")
        values = np.array([
            to_real(lines[index], f"{path}, line {index + 1}")
            for index in range(first, last)])
        if (principal, kappa) in orbitals:
            raise ValueError(f"{where}: the orbital n = {principal},"
                             f" kappa = {kappa} appears twice")
        orbitals[(principal, kappa)] = {
            "energy": orbital_energy,
            "p": values[:num_points],
            "q": values[num_points:2 * num_points],
            "r": values[2 * num_points:],
        }
        position = last

    if not orbitals:
        raise ValueError(f"{path}: the file holds no orbital")
    return orbitals


# --------------------------------------------------------------------- #
#                  The radial grid and its weights                       #
# --------------------------------------------------------------------- #

def check_grid_law(radii, rnt, h, hp, source="the file"):
    """Stop unless the radii follow the grid law of the run's record.

    Grasp2K places point i (counting from zero) where

    ##  ln(r_i / rnt + 1) + hp * r_i  =  i * h .

    With hp = 0 this is r_i = rnt * (exp(i h) - 1): points crowded
    toward the nucleus and spreading out exponentially.
    """
    grid_variable = h * np.arange(len(radii))
    law = np.log(radii / rnt + 1.0) + hp * radii
    if np.max(np.abs(law - grid_variable)) > GRID_LAW_LIMIT:
        raise ValueError(f"the radii of {source} do not follow the grid"
                         " its record states")


def grid_slope(radii, rnt, hp):
    """Return dr/dt on the grid, t being the evenly spaced variable.

    From the grid law, dt/dr = 1 / (r + rnt) + hp, hence

    ##  dr/dt = (r + rnt) / (1 + hp (r + rnt)) .
    """
    return (radii + rnt) / (1.0 + hp * (radii + rnt))


def grid_weights(radii, rnt, h, hp):
    """Return the weights that turn a sum over grid points into an
    integral over r.

    An integral over r is formed in the variable t, in which the points
    are evenly spaced by h:

    ##  integral f dr  =  h * sum_i  w_i f(r_i) (dr/dt)_i ,

    with w = 1/2 at the two ends and 1 between (the trapezoid rule).
    For a smooth integrand that vanishes at both ends, as every
    integrand here does, the error of this rule falls faster than any
    power of h. The array returned holds h * w_i * (dr/dt)_i, so that
    an integral is simply ``np.sum(weights * values)``.
    """
    weights = h * grid_slope(radii, rnt, hp)
    weights[0] *= 0.5
    weights[-1] *= 0.5
    return weights


def pad_to(values, length):
    """Extend an array with zeros to ``length`` points.

    Grasp2K writes an orbital only as far out as it is not negligible,
    so the orbitals of one run have different lengths.
    """
    padded = np.zeros(length)
    padded[:len(values)] = values
    return padded


# --------------------------------------------------------------------- #
#                           Reading a run                                #
# --------------------------------------------------------------------- #

def occupations_by_kappa(core_text, occupation_text):
    """Return the electrons in each relativistic orbital of a run.

    Parameters
    ----------
    core_text : str
        The closed inner subshells, for example ``"1s 2s 2p"``. Each
        holds 2(2l + 1) electrons.
    occupation_text : str
        The remaining subshells with their electrons, for example
        ``"3s(2) 3p(2)"``.

    Returns
    -------
    dict
        (n, kappa) -> electrons. The electrons of a subshell with l > 0
        are shared between its two j partners in the proportion of
        their capacities, 2l to 2l + 2. That is the average over the
        configuration: 3p(3) gives 1 electron to 3p(1/2) and 2 to
        3p(3/2).
    """
    by_label = {}
    for label in core_text.split():
        principal, ang_mom = parse_label(label)
        if (principal, ang_mom) in by_label:
            raise ValueError(f"subshell {label} is listed twice")
        by_label[(principal, ang_mom)] = 2.0 * (2 * ang_mom + 1)
    for entry in occupation_text.split():
        match = OCCUPATION_PATTERN.fullmatch(entry)
        if match is None:
            raise ValueError(f"'{entry}' is not an occupation such as"
                             " 3p(2)")
        principal, ang_mom = parse_label(match.group(1))
        if (principal, ang_mom) in by_label:
            raise ValueError(f"subshell {match.group(1)} is listed"
                             " twice")
        by_label[(principal, ang_mom)] = float(int(match.group(2)))

    by_kappa = {}
    for (principal, ang_mom), electrons in by_label.items():
        if ang_mom == 0:
            by_kappa[(principal, -1)] = electrons
        else:
            capacity = 4.0 * ang_mom + 2.0
            by_kappa[(principal, ang_mom)] = (
                electrons * 2.0 * ang_mom / capacity)
            by_kappa[(principal, -ang_mom - 1)] = (
                electrons * (2.0 * ang_mom + 2.0) / capacity)
    return by_kappa


def read_run(run_dir, norm_limit):
    """Read one finished driver run: its orbitals, grid and record.

    Parameters
    ----------
    run_dir : str
        The run directory, ``<element>/<recipe name>/``.
    norm_limit : float
        How far the integral of P^2 + Q^2 of any orbital may differ
        from 1. Grasp2K normalizes it to 1, so this tests the reading
        and the weights together.

    Returns
    -------
    dict with
        ``dir``          the run directory
        ``record``       the whole of record.toml
        ``r``            the radial grid (the longest among the orbitals)
        ``weights``      the integration weights of that grid
        ``rnt, h, hp``   the parameters of the grid law
        ``orbitals``     (n, kappa) -> {energy, p, q}, every array
                         filled with zeros to the length of the grid
        ``occupations``  (n, kappa) -> electrons, from the record
        ``converged``    whether the driver judged the run converged
        ``target``       the orbital the run was made for, or None

    Stops if the radii do not follow the grid law the record states,
    if an orbital of the record's configuration is missing from the
    file, or if a norm is off by more than ``norm_limit``.
    """
    record_path = os.path.join(run_dir, "record.toml")
    rwfn_path = os.path.join(run_dir, "rwfn.out")
    with open(record_path, "rb") as handle:
        record = tomllib.load(handle)
    try:
        recipe = record["recipe"]
        grid = recipe["grid"]
        rnt = float(grid["rnt"])
        h = float(grid["h"])
        hp = float(grid["hp"])
        occupation_text = str(recipe["occupation"])
        converged = bool(record["result"]["converged"])
    except (KeyError, TypeError, ValueError):
        raise ValueError(f"{record_path}: the record lacks the recipe,"
                         " its grid or its result") from None
    core_text = str(recipe.get("core", ""))
    target = recipe.get("target")
    if target is not None:
        target = format_label(*parse_label(target))

    raw_orbitals = read_rwfn(rwfn_path)
    radii = max((orbital["r"] for orbital in raw_orbitals.values()),
                key=len)
    check_grid_law(radii, rnt, h, hp, rwfn_path)
    weights = grid_weights(radii, rnt, h, hp)

    orbitals = {}
    for key, orbital in raw_orbitals.items():
        # Each orbital is the beginning of the one grid of the run.
        num_points = len(orbital["r"])
        if not np.array_equal(orbital["r"], radii[:num_points]):
            raise ValueError(f"{rwfn_path}: the orbital n = {key[0]},"
                             f" kappa = {key[1]} is on a different grid"
                             " from the others")
        large = pad_to(orbital["p"], len(radii))
        small = pad_to(orbital["q"], len(radii))
        norm = np.sum(weights * (large**2 + small**2))
        if abs(norm - 1.0) > norm_limit:
            raise ValueError(f"{rwfn_path}: the orbital n = {key[0]},"
                             f" kappa = {key[1]} integrates to"
                             f" {norm:.8f}, not 1")
        orbitals[key] = {"energy": orbital["energy"],
                         "p": large, "q": small}

    occupations = occupations_by_kappa(core_text, occupation_text)
    for key in occupations:
        if key not in orbitals:
            raise ValueError(f"{rwfn_path}: the orbital n = {key[0]},"
                             f" kappa = {key[1]} of the run's"
                             " configuration is not in the file")

    return {"dir": run_dir, "record": record, "r": radii,
            "weights": weights, "rnt": rnt, "h": h, "hp": hp,
            "orbitals": orbitals, "occupations": occupations,
            "converged": converged, "target": target}


def extend_run(run, radii):
    """Put a run's functions on a longer grid of the same law.

    The orbitals of a basis come from several runs, whose grids follow
    one law but may stop at different radii. ``radii`` is the longest
    of them; this run's arrays are filled with zeros out to it and its
    weights recomputed. The run is changed in place.
    """
    if len(radii) < len(run["r"]) or not np.array_equal(
            run["r"], radii[:len(run["r"])]):
        raise ValueError(f"{run['dir']}: its grid is not the beginning"
                         " of the grid it is being extended to")
    for orbital in run["orbitals"].values():
        orbital["p"] = pad_to(orbital["p"], len(radii))
        orbital["q"] = pad_to(orbital["q"], len(radii))
    run["r"] = radii
    run["weights"] = grid_weights(radii, run["rnt"], run["h"], run["hp"])


# --------------------------------------------------------------------- #
#          Which orbitals an element's basis holds (isotopes.dat)        #
# --------------------------------------------------------------------- #

def read_basis_lists(element, filename=None):
    """Read the core and valence orbital lists of one element.

    The source is ``isotopes.dat``, the same file the driver takes its
    target orbitals from. For each element it holds, among other lines:

    ##  ATOM_SYM: Si
    ##  ...
    ##  CORE
    ##  1s 2s 2p
    ##  VALE
    ##  3s 3p                          (minimal basis)
    ##  3s 3p 3d 4s 4p                 (full basis)
    ##  3s 3p 3d 4s 4p 4d 5s 5p        (extended basis)

    The ``CORE`` line lists the orbitals the engine orthogonalizes out
    of its eigenvalue problem. It may be empty (hydrogen).

    The lines are found by their words, not by counting, and the
    search stops at the next element.

    Parameters
    ----------
    element : str
        Element symbol, compared without regard to case.
    filename : str, optional
        The file to read. None means the installed copy,
        ``$IMAGO_DIR/share/isotopes.dat``. The tests name the tracked
        source copy so that they need no installation.

    Returns
    -------
    dict with
        ``core``   list of labels
        ``basis``  label -> 1, 2 or 3: the smallest basis that holds
                   the orbital (1 minimal, 2 full, 3 extended)
    """
    if filename is None:
        imago_dir = os.getenv("IMAGO_DIR")
        if not imago_dir:
            raise ValueError("IMAGO_DIR is not set, so isotopes.dat"
                             " cannot be found")
        filename = os.path.join(imago_dir, "share", "isotopes.dat")
    with open(filename, "r") as handle:
        lines = [line.strip() for line in handle]

    start = None
    for index, line in enumerate(lines):
        fields = line.split()
        if (len(fields) == 2 and fields[0] == "ATOM_SYM:"
                and fields[1].lower() == str(element).lower()):
            start = index
            break
    if start is None:
        raise ValueError(f"{filename}: no element '{element}'")

    # The block of this element ends where the next one begins.
    end = len(lines)
    for index in range(start + 1, len(lines)):
        if lines[index].startswith("ATOM_SYM:"):
            end = index
            break
    block = lines[start:end]
    try:
        core_at = block.index("CORE")
        vale_at = block.index("VALE")
        core_line = block[core_at + 1]
        vale_lines = block[vale_at + 1:vale_at + 4]
    except (ValueError, IndexError):
        raise ValueError(f"{filename}: the entry of '{element}' lacks"
                         " its CORE or VALE lines") from None
    if len(vale_lines) != 3:
        raise ValueError(f"{filename}: the entry of '{element}' lacks"
                         " three VALE lines")

    core = [format_label(*parse_label(label))
            for label in core_line.split()]
    basis = {}
    for number, line in enumerate(vale_lines, start=1):
        for label in line.split():
            label = format_label(*parse_label(label))
            if label in core:
                raise ValueError(f"{filename}: {element} lists {label}"
                                 " as both core and valence")
            basis.setdefault(label, number)
    return {"core": core, "basis": basis}


# --------------------------------------------------------------------- #
#                 The radial functions of each kind                      #
# --------------------------------------------------------------------- #

def mean_radius(run, function):
    """Return the mean radius of a unit-norm function, in Bohr.

    The function is P(r) = r R(r), so the mean radius is the integral
    of P^2 r.
    """
    return float(np.sum(run["weights"] * function**2 * run["r"]))


def positive_first(function):
    """Choose the overall sign so the function starts out positive.

    The sign of an orbital carries no physics; one convention keeps
    the coefficients of a basis comparable from one fit to the next.
    The first point that is not negligible decides.
    """
    largest = np.max(np.abs(function))
    if largest == 0.0:
        return function
    first = np.argmax(np.abs(function) > 1.0e-6 * largest)
    return -function if function[first] < 0.0 else function


def find_orbital(run, principal, kappa):
    """Return one orbital of a run or stop, naming what is missing."""
    try:
        return run["orbitals"][(principal, kappa)]
    except KeyError:
        raise ValueError(f"{run['dir']}: no orbital n = {principal},"
                         f" kappa = {kappa}") from None


def one_component(run, principal, ang_mom):
    """Combine the j partners of an orbital into one radial function.

    For l = 0 there is one function. For l > 0 the large components of
    the two partners are averaged with the weights l and l + 1,

    ##  P = ( l P_(j=l-1/2) + (l+1) P_(j=l+1/2) ) / (2l + 1) ,

    which are in the proportion of the electrons the two partners hold
    when full (2l and 2l + 2). Grasp2K fixes the sign of each partner
    separately, so the second is first turned, if need be, to make the
    integral of the product of the two positive.

    The result is divided by the square root of the integral of its
    square. The small components enter only here: they are the reason
    the integral of P^2 alone was below 1.

    Returns the function on the run's grid: unit norm, positive first.
    """
    if ang_mom == 0:
        large = find_orbital(run, principal, -1)["p"].copy()
    else:
        lower = find_orbital(run, principal, ang_mom)["p"]
        upper = find_orbital(run, principal, -ang_mom - 1)["p"]
        if np.sum(run["weights"] * lower * upper) < 0.0:
            upper = -upper
        large = (ang_mom * lower + (ang_mom + 1) * upper) / (
            2.0 * ang_mom + 1.0)
    large = large / np.sqrt(np.sum(run["weights"] * large**2))
    return positive_first(large)


def entries(run, principal, ang_mom, kind):
    """Return what the fit needs for one orbital, for a kind of basis.

    Whatever the kind, the fit receives the same thing: a list of
    entries, each with

      ``label``     text naming the function
      ``power``     the power of r that multiplies the Gaussians: the
                    function behaves as r^power near the nucleus
      ``function``  the function on the run's grid

    The power is l + 1 for a large component. A small component has
    the orbital angular momentum l' = l - 1 or l + 1 (see ``sktol``),
    and its power is l' + 1.

      one_component   one entry: the j average of ``one_component``.
      two_component   one entry per j partner, each rescaled to unit
                      norm; ``3p-`` is j = l - 1/2 and ``3p`` is
                      j = l + 1/2, as Grasp2K writes them.
      four_component  two entries per j partner, P and Q as read (the
                      integral of P^2 + Q^2 stays 1); the label of Q
                      is that of P with ``:small`` added.
    """
    if kind not in KINDS:
        raise ValueError(f"'{kind}' is not a kind of basis")
    base = format_label(principal, ang_mom)
    if kind == "one_component":
        return [{"label": base, "power": ang_mom + 1,
                 "function": one_component(run, principal, ang_mom)}]

    if ang_mom == 0:
        partners = [(-1, base)]
    else:
        partners = [(ang_mom, base + "-"), (-ang_mom - 1, base)]
    result = []
    for kappa, label in partners:
        orbital = find_orbital(run, principal, kappa)
        large = orbital["p"]
        small = orbital["q"]
        # The sign of the pair follows the large component.
        if positive_first(large) is not large:
            large, small = -large, -small
        if kind == "two_component":
            large = large / np.sqrt(np.sum(run["weights"] * large**2))
            result.append({"label": label, "power": ang_mom + 1,
                           "function": large})
        else:
            result.append({"label": label, "power": ang_mom + 1,
                           "function": large.copy()})
            result.append({"label": label + ":small",
                           "power": sktol(kappa) + 1,
                           "function": small.copy()})
    return result


def radial_density(run):
    """Return the radial electron density of a run's atom or ion.

    ##  n(r) = sum over orbitals a of  q_a ( P_a^2 + Q_a^2 ) ,

    with q_a the electrons in orbital a. Its integral over r is the
    number of electrons. (The density per unit volume is n / 4 pi r^2.)
    """
    density = np.zeros(len(run["r"]))
    for key, electrons in run["occupations"].items():
        orbital = run["orbitals"][key]
        density += electrons * (orbital["p"]**2 + orbital["q"]**2)
    return density
