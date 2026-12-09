#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""interFit.py -- Fit Grasp2K orbitals with Gaussians to make a basis.

One run of this program makes one basis for one element. It reads
orbitals that the driver ``graspElems.py`` has already computed (through
the library ``org_radwavefn``), fits each with a sum of Gaussians, judges
the fits, and writes the basis in the form the engine reads.

The steps
---------
1. A *basis definition* says which orbital is taken from which run and
   how the basis is to be made. It is a TOML file, or it is built by
   rule from ``ELEM BASIS --charge Q``.
2. Each orbital is read as a radial function P(r) = r R(r) of unit norm
   on Grasp2K's radial grid.
3. If the definition asks, a valence orbital is *compressed*: changed so
   that it reaches less far, since an electron in a solid is confined by
   its neighbours and an electron of a free atom or ion is not.
4. Each function is fitted by

   ##  P_fit(r) = r^(l+1) * sum_k c_k exp(-a_k r^2)

   with one ascending list of exponents a_k shared by every function of
   the element. A function of angular momentum l uses the first N_l of
   them (the most diffuse). The coefficients are those that make the
   integral of (P - P_fit)^2 over r smallest.
5. Each fit is measured (see ``measure``) and judged against a
   tolerance. If ranges were given for the number of terms or for the
   largest exponent, the smallest basis that passes is searched for.
6. The basis file, a record of the fit, and a table are written.

What is written, into the current directory
-------------------------------------------
  <name>.definition.toml  the definition with every field filled in;
                          running it again repeats the fit
  <name>.wf               the basis as the engine reads it
  <name>_nocore.wf        the same with no orbital assigned to the core
  <name>.fit.toml         every measure of every fit, and the identity
                          of every run that was read
<name> is the symbol of the element in lower case (si) unless the
definition or --name gives another. A fitted basis set is a directory
with one directory per element; running this program inside the
directory of an element therefore writes the files makeinput.py looks
for there (si/si.wf), with nothing more to say.

Nothing is decided inside this program
--------------------------------------
The compression, the exponents and the tolerance are all inputs. A
field the definition leaves out comes from the resource file
``interFitrc.py``. The charge of the ion an orbital is taken from is
not a setting at all: it is chosen by naming the run (``q2_4s`` is the
4s orbital of the doubly charged ion).

On the number of terms for each l
---------------------------------
The engine's file holds one list of exponents and a count for each of
s, p, d and f, with N_s >= N_p >= N_d >= N_f. There is no physical
reason for s and p to use the same number of terms, and here they need
not: the search first finds the list every function can be fitted with
and then lowers the count of each l > 0 as far as its functions still
pass. Lowering a count drops the largest exponents, which the more
extended functions of higher l need least.
"""

import argparse as ap
import math
import os
import subprocess
import sys
import tomllib
from datetime import datetime
from decimal import Decimal, localcontext

import numpy as np

import org_radwavefn as orw
from element_data import ElementData


# --------------------------------------------------------------------- #
#                              Constants                                 #
# --------------------------------------------------------------------- #

# The only program this script ever starts, and only to learn its own
#   version for the fit record.
GIT_PROGRAM = "git"

REFERENCES = ("valence_radius", "bohr")
APPLIES_TO = ("valence", "added", "none")
SERIES = ("geometric", "widening", "explicit")
CLASSES = ("core", "valence", "added")
ROLES = ("core", "valence")

# makeinput.py reads the basis file by counting lines and expects the
#   exponents and the coefficients four to a line without exception.
VALUES_PER_LINE = 4

# The engine reads s, p, d and f functions only.
NUM_ANG_MOM = 4

# The fields a definition may hold. A key that is not here is refused,
#   so that a misspelled field cannot pass unnoticed.
TOP_KEYS = {"name", "element", "kind", "runs", "reference_run",
            "compression", "exponents", "tolerance", "rcond",
            "norm_limit", "sign_threshold", "orbital"}
COMPRESSION_KEYS = {"method", "reference", "multiple", "power",
                    "applies_to"}
EXPONENT_KEYS = {"series", "smallest", "largest", "terms",
                 "largest_trials", "growth", "growth_trials",
                 "values", "terms_by_l"}
TOLERANCE_KEYS = {"fit_error", "energy_error"}
ORBITAL_KEYS = {"label", "run", "role", "basis", "compression",
                "accept_unconverged"}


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


def source_version():
    """Return a short description of the version of this script.

    Asks git about the directory this file is in. The answer goes in
    the fit record so that a basis can be matched to the code that
    made it; the driver states its own version in each run's record
    the same way. Any failure -- no git, not a repository -- gives the
    text "unknown" rather than stopping a fit over a label.
    """
    script_dir = os.path.dirname(os.path.abspath(__file__))
    try:
        result = subprocess.run(
            [GIT_PROGRAM, 'describe', '--always', '--dirty'],
            cwd=script_dir, capture_output=True, text=True,
            shell=False, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return "unknown"
    version = result.stdout.strip()
    if result.returncode != 0 or not version:
        return "unknown"
    return version


# --------------------------------------------------------------------- #
#                        Numbers as the file holds them                  #
# --------------------------------------------------------------------- #

def fortran_e(v):
    """Format a float in Fortran E18.8 style (e.g. '    0.12000000E+00').

    Produces the same output format as Fortran's E18.8 descriptor:
    a leading-zero mantissa (0.dddddddd) with an explicit exponent.
    The result is right-justified to 18 characters, matching the
    column layout used by the contract program's waveFn.dat writer.

    Parameters
    ----------
    v : float
        Value to format.

    Returns
    -------
    str
        18-character right-justified Fortran-style E-notation string.
    """
    if v == 0.0:
        return '0.00000000E+00'.rjust(18)
    sign = '-' if v < 0 else ''
    av = abs(v)
    exp = int(math.floor(math.log10(av))) + 1
    mantissa = av / (10.0 ** exp)
    mstr = f'{mantissa:.8f}'
    # Guard against rounding producing mantissa >= 1.0
    if float(mstr) >= 1.0:
        exp += 1
        mantissa /= 10.0
        mstr = f'{mantissa:.8f}'
    return f'{sign}{mstr}E{exp:+03d}'.rjust(18)


def rounded(value):
    """Return a number as the basis file will hold it (eight digits).

    The exponents are rounded before the fit is made and the
    coefficients before any measure is computed, so that every measure
    describes the numbers that are actually written.
    """
    return float(fortran_e(float(value)))


# --------------------------------------------------------------------- #
#                           A small TOML writer                          #
# --------------------------------------------------------------------- #

def toml_text(value):
    """Quote a text for TOML, escaping what a basic string must."""
    escaped = []
    for character in str(value):
        if character == '\\':
            escaped.append('\\\\')
        elif character == '"':
            escaped.append('\\"')
        elif ord(character) < 0x20 or ord(character) == 0x7f:
            escaped.append(f'\\u{ord(character):04x}')
        else:
            escaped.append(character)
    return '"' + ''.join(escaped) + '"'


def toml_value(value):
    """Write one value as TOML: a truth value, number, text or list."""
    if isinstance(value, (bool, np.bool_)):
        return 'true' if value else 'false'
    if isinstance(value, (int, np.integer)):
        return str(int(value))
    if isinstance(value, (float, np.floating)):
        number = float(value)
        if math.isnan(number):
            return 'nan'
        if math.isinf(number):
            return 'inf' if number > 0 else '-inf'
        return repr(number)
    if isinstance(value, (list, tuple, np.ndarray)):
        return '[' + ', '.join(toml_value(item) for item in value) + ']'
    return toml_text(value)


def toml_pairs(table, keys=None):
    """Return ``key = value`` lines for the plain entries of a dict.

    Entries whose value is None are left out: TOML has no way to write
    "nothing", and an absent key means exactly that here.
    """
    lines = []
    for key in (keys if keys is not None else table):
        value = table.get(key)
        if value is None or isinstance(value, dict):
            continue
        lines.append(f'{key} = {toml_value(value)}')
    return lines


# --------------------------------------------------------------------- #
#                         The basis definition                           #
# --------------------------------------------------------------------- #

def refuse_unknown(table, allowed, where):
    """Stop if a table holds a key the definition does not have."""
    if not isinstance(table, dict):
        raise ValueError(f"{where} must be a table")
    for key in table:
        if key not in allowed:
            raise ValueError(f"{where}: '{key}' is not a field of a"
                             " basis definition")


def positive(value, what):
    """Rebuild a number as a float and require it to be above zero."""
    if isinstance(value, bool):
        raise ValueError(f"{what} must be a number")
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{what} must be a number") from None
    if not (number > 0.0) or math.isinf(number):
        raise ValueError(f"{what} must be greater than zero")
    return number


def whole(value, what, least):
    """Rebuild a number as an int and require it to be at least
    ``least``."""
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{what} must be a whole number")
    if value < least:
        raise ValueError(f"{what} must be at least {least}")
    return int(value)


def checked_name(value, what):
    """Rebuild a name that will become part of a file path."""
    if value is None:
        raise ValueError(f"{what} is not given")
    text = str(value)
    if orw.NAME_PATTERN.fullmatch(text) is None or text in (".", ".."):
        raise ValueError(f"{what} '{text}' may hold only letters,"
                         " digits, '_', '-' and '.'")
    return text


def one_of(value, choices, what):
    """Return the member of ``choices`` equal to ``value``, or stop."""
    for choice in choices:
        if value == choice:
            return choice
    raise ValueError(f"{what} '{value}' is not one of: "
                     + ", ".join(choices))


def validate_compression(table, fallback, where):
    """Rebuild a compression table, taking absent fields from
    ``fallback``."""
    refuse_unknown(table, COMPRESSION_KEYS, where)
    merged = dict(fallback)
    merged.update(table)
    return {
        "method": one_of(merged.get("method"),
                         tuple(COMPRESSION_METHODS), f"{where}.method"),
        "reference": one_of(merged.get("reference"), REFERENCES,
                            f"{where}.reference"),
        "multiple": positive(merged.get("multiple"),
                             f"{where}.multiple"),
        "power": positive(merged.get("power"), f"{where}.power"),
        "applies_to": one_of(merged.get("applies_to"), APPLIES_TO,
                             f"{where}.applies_to"),
    }


def validate_exponents(table):
    """Rebuild the exponents table of a definition."""
    refuse_unknown(table, EXPONENT_KEYS, "exponents")
    series = one_of(table.get("series"), SERIES, "exponents.series")
    if series == "explicit":
        values = table.get("values")
        counts = table.get("terms_by_l")
        if not isinstance(values, list) or len(values) < 2:
            raise ValueError("exponents.values must list at least two"
                             " exponents")
        values = [rounded(positive(value, "an exponent"))
                  for value in values]
        if any(later <= earlier
               for earlier, later in zip(values, values[1:])):
            raise ValueError("exponents.values must ascend")
        if not isinstance(counts, list) or len(counts) != NUM_ANG_MOM:
            raise ValueError("exponents.terms_by_l must hold four"
                             " counts, for s, p, d and f")
        counts = [whole(count, "a count of terms", 0)
                  for count in counts]
        if counts[0] != len(values):
            raise ValueError("the s count of exponents.terms_by_l must"
                             " equal the number of exponents")
        if any(later > earlier
               for earlier, later in zip(counts, counts[1:])):
            raise ValueError("exponents.terms_by_l must not increase"
                             " from s to f")
        return {"series": series, "values": values,
                "terms_by_l": counts}

    smallest = positive(table.get("smallest"), "exponents.smallest")

    def number_or_range(value, what, build):
        if isinstance(value, list):
            if len(value) != 2:
                raise ValueError(f"{what} must be one number or a pair")
            low, high = build(value[0]), build(value[1])
            if not low < high:
                raise ValueError(f"the pair {what} must ascend")
            return [low, high]
        return build(value)

    largest = number_or_range(
        table.get("largest"), "exponents.largest",
        lambda value: positive(value, "exponents.largest"))
    lowest_largest = largest[0] if isinstance(largest, list) else largest
    if not lowest_largest > smallest:
        raise ValueError("exponents.largest must exceed"
                         " exponents.smallest")
    terms = number_or_range(
        table.get("terms"), "exponents.terms",
        lambda value: whole(value, "exponents.terms", 2))
    result = {"series": series, "smallest": smallest,
              "largest": largest, "terms": terms,
              "largest_trials": whole(table.get("largest_trials"),
                                      "exponents.largest_trials", 1)}
    if series == "widening":
        growth = number_or_range(
            table.get("growth"), "exponents.growth",
            lambda value: positive(value, "exponents.growth"))
        lowest_growth = growth[0] if isinstance(growth, list) else growth
        if lowest_growth < 1.0:
            raise ValueError("exponents.growth must be at least 1; at"
                             " 1 the series is geometric")
        result["growth"] = growth
        result["growth_trials"] = whole(table.get("growth_trials"),
                                        "exponents.growth_trials", 1)
    return result


def validate_tolerance(table):
    """Rebuild the tolerance: limits for core, valence, added."""
    refuse_unknown(table, set(CLASSES), "tolerance")
    result = {}
    for orbital_class in CLASSES:
        limits = table.get(orbital_class, {})
        refuse_unknown(limits, TOLERANCE_KEYS,
                       f"tolerance.{orbital_class}")
        result[orbital_class] = {
            key: (None if limits.get(key) is None else positive(
                limits[key], f"tolerance.{orbital_class}.{key}"))
            for key in sorted(TOLERANCE_KEYS)}
    return result


def validate(data, defaults):
    """Return a complete definition rebuilt from ``data``.

    Every field absent from ``data`` is taken from ``defaults`` (the
    resource file). Every value is checked and built afresh -- a number
    by float() or int(), a choice by picking the matching member of its
    closed set, a name against the pattern of names -- so that what
    this function returns is safe to use in a file path or a
    calculation whatever the file it came from held.

    An orbital may carry its own ``compression`` table. The fields it
    states replace those of the general table for that orbital alone;
    the ones it omits keep the general values.
    """
    refuse_unknown(data, TOP_KEYS, "the definition")

    def field(key):
        return data[key] if key in data else defaults.get(key)

    element_data = ElementData()
    element_data.init_element_data()
    element = str(field("element"))
    atomic_number = element_data.get_element_z(element)
    if atomic_number is None:
        raise ValueError(f"'{element}' is not an element")
    element = element.capitalize()

    # The name sets the names of the files written and nothing else. When
    #   none is given it is the element's symbol in lower case, taken from
    #   the table of elements itself, so that the fitter run in an
    #   element's directory of a fitted basis set writes "si.wf", the file
    #   makeinput.py looks for there. The strategy by which a basis set is
    #   made is named by the top directory of the set, never by this name.
    given_name = field("name")
    if given_name is None:
        basis_name = element_data.element_names[atomic_number]
    else:
        basis_name = checked_name(given_name, "the name")

    compression = validate_compression(
        data.get("compression", {}), defaults.get("compression", {}),
        "compression")
    exponent_table = dict(defaults.get("exponents", {}))
    given_exponents = data.get("exponents", {})
    refuse_unknown(given_exponents, EXPONENT_KEYS, "exponents")
    exponent_table.update(given_exponents)
    tolerance_table = dict(defaults.get("tolerance", {}))
    given_tolerance = data.get("tolerance", {})
    refuse_unknown(given_tolerance, set(CLASSES), "tolerance")
    tolerance_table.update(given_tolerance)

    rcond = field("rcond")
    orbitals = []
    seen = set()
    given_orbitals = data.get("orbital", [])
    if not isinstance(given_orbitals, list) or not given_orbitals:
        raise ValueError("a definition needs at least one [[orbital]]")
    for entry in given_orbitals:
        refuse_unknown(entry, ORBITAL_KEYS, "an orbital")
        label = orw.format_label(*orw.parse_label(entry.get("label")))
        if label in seen:
            raise ValueError(f"the orbital {label} is listed twice")
        seen.add(label)
        role = one_of(entry.get("role"), ROLES, f"the role of {label}")
        basis = whole(entry.get("basis"), f"the basis of {label}", 1)
        if basis > len(orw.BASIS_NAMES):
            raise ValueError(f"the basis of {label} must be 1, 2 or 3")
        if role == "core" and basis != 1:
            raise ValueError(f"the core orbital {label} must have"
                             " basis 1")
        own = entry.get("compression")
        orbitals.append({
            "label": label,
            "run": checked_name(entry.get("run"), f"the run of {label}"),
            "role": role,
            "basis": basis,
            "compression": (None if own is None else validate_compression(
                own, compression, f"the compression of {label}")),
            "accept_unconverged": entry.get("accept_unconverged",
                                            False) is True,
        })

    return {
        "name": basis_name,
        "element": element,
        "atomic_number": int(atomic_number),
        "kind": one_of(field("kind"), orw.KINDS, "kind"),
        "runs": str(field("runs")),
        "reference_run": checked_name(field("reference_run"),
                                      "reference_run"),
        "compression": compression,
        "exponents": validate_exponents(exponent_table),
        "tolerance": validate_tolerance(tolerance_table),
        "rcond": None if rcond is None else positive(rcond, "rcond"),
        "norm_limit": positive(field("norm_limit"), "norm_limit"),
        "sign_threshold": positive(field("sign_threshold"),
                                   "sign_threshold"),
        "orbitals": orbitals,
    }


def load_definition(path, defaults):
    """Read a basis definition from a TOML file and complete it."""
    with open(path, "rb") as handle:
        data = tomllib.load(handle)
    return validate(data, defaults)


def occupied_labels(record_path):
    """Return the labels of the orbitals that hold electrons in a run."""
    try:
        with open(record_path, "rb") as handle:
            recipe = tomllib.load(handle)["recipe"]
        occupations = orw.occupations_by_kappa(
            str(recipe.get("core", "")), str(recipe["occupation"]))
    except FileNotFoundError:
        raise ValueError(f"the reference run was looked for at"
                         f" {record_path} and is not there") from None
    except KeyError:
        raise ValueError(f"{record_path}: the record lacks its"
                         " recipe") from None
    return {orw.format_label(principal, orw.lktol(kappa))
            for (principal, kappa), electrons in occupations.items()
            if electrons > 0.0}


def rule_definition(element, basis_name, charge, defaults,
                    isotopes_file=None):
    """Build a basis definition by rule from ``ELEM BASIS --charge Q``.

    The orbitals, and the smallest basis each belongs to, are the ones
    ``isotopes.dat`` lists for the element -- the same lists the driver
    takes its target orbitals from. An orbital that holds electrons in
    the reference run (the neutral atom) is taken from that run. Every
    other orbital is taken from the run ``q<charge>_<orbital>``: the
    ion of that charge in which the orbital is occupied.
    """
    basis_name = one_of(basis_name, tuple(orw.BASIS_NAMES), "the basis")
    wanted = orw.BASIS_NAMES.index(basis_name) + 1
    charge = whole(charge, "the charge", 0)
    lists = orw.read_basis_lists(element, isotopes_file)
    reference_run = checked_name(defaults.get("reference_run"),
                                 "reference_run")
    runs_dir = str(defaults.get("runs"))
    element_dir = str(element).capitalize()
    occupied = occupied_labels(os.path.join(
        runs_dir, checked_name(element_dir, "the element"),
        reference_run, "record.toml"))

    chosen = [(label, "core", 1) for label in lists["core"]]
    chosen += [(label, "valence", number)
               for label, number in lists["basis"].items()
               if number <= wanted]
    # Order by angular momentum, then by principal quantum number.
    chosen.sort(key=lambda item: orw.parse_label(item[0])[::-1])
    orbitals = [{"label": label, "role": role, "basis": number,
                 "run": (reference_run if label in occupied
                         else f"q{charge}_{label}")}
                for label, role, number in chosen]
    # No name is set here: a name given with --name arrives through the
    #   defaults, and without one validate() names the basis after its
    #   element.
    data = {"element": element_dir, "orbital": orbitals}
    return validate(data, defaults)


def definition_lines(definition, prefix=""):
    """Return the lines of a definition as TOML.

    ``prefix`` is put before every table name, so that the same lines
    can stand alone as a definition file or sit inside the fit record
    under ``[definition]``.
    """
    lines = toml_pairs(definition, ["name", "element", "kind", "runs",
                                    "reference_run", "rcond",
                                    "norm_limit", "sign_threshold"])
    lines += ["", f"[{prefix}compression]"]
    lines += toml_pairs(definition["compression"])
    lines += ["", f"[{prefix}exponents]"]
    lines += toml_pairs(definition["exponents"])
    for orbital_class in CLASSES:
        lines += ["", f"[{prefix}tolerance.{orbital_class}]"]
        lines += toml_pairs(definition["tolerance"][orbital_class])
    for orbital in definition["orbitals"]:
        lines += ["", f"[[{prefix}orbital]]"]
        lines += toml_pairs(orbital, ["label", "run", "role", "basis",
                                      "accept_unconverged"])
        if orbital["compression"] is not None:
            lines += [f"[{prefix}orbital.compression]"]
            lines += toml_pairs(orbital["compression"])
    return lines


def write_definition(definition, path):
    """Write a complete definition as a TOML file.

    The file is itself a valid definition: ``load_definition`` reads it
    back to the same definition, so running it repeats the fit.
    """
    with open(path, "w") as handle:
        handle.write("# A basis definition written by interFit.py with"
                     " every field filled in.\n")
        handle.write("\n".join(definition_lines(definition)) + "\n")


def apply_options(definition, args, defaults):
    """Replace fields of a definition by the options that were given.

    An option given on the command line overrides the same field of a
    definition file. The result is validated afresh.
    """
    data = {key: definition[key]
            for key in ("name", "element", "kind", "runs",
                        "reference_run", "rcond", "norm_limit",
                        "sign_threshold")
            if definition[key] is not None}
    data["compression"] = dict(definition["compression"])
    data["exponents"] = dict(definition["exponents"])
    data["tolerance"] = {
        orbital_class: {key: value for key, value in limits.items()
                        if value is not None}
        for orbital_class, limits in definition["tolerance"].items()}
    data["orbital"] = [
        {key: value for key, value in orbital.items()
         if value is not None}
        for orbital in definition["orbitals"]]

    for key in ("name", "kind", "runs"):
        if getattr(args, key, None) is not None:
            data[key] = getattr(args, key)
    for option, key in (("compression", "method"),
                        ("multiple", "multiple"), ("power", "power"),
                        ("reference", "reference"),
                        ("applies_to", "applies_to")):
        if getattr(args, option, None) is not None:
            data["compression"][key] = getattr(args, option)
    if getattr(args, "smallest", None) is not None:
        data["exponents"]["smallest"] = args.smallest
    if getattr(args, "series", None) is not None:
        data["exponents"]["series"] = args.series
    for key in ("largest", "terms", "growth"):
        given = getattr(args, key, None)
        if given is not None:
            if len(given) not in (1, 2):
                raise ValueError(f"--{key} takes one value or two")
            data["exponents"][key] = (given[0] if len(given) == 1
                                      else list(given))
    # The tolerance of a complete definition replaces the defaults
    #   whole, so an absent limit stays absent. The defaults still
    #   supply what a change of series newly needs (the growth of a
    #   widening series, say, when the definition was geometric).
    cleared = dict(defaults)
    cleared["tolerance"] = {}
    return validate(data, cleared)


# --------------------------------------------------------------------- #
#                Loading the functions and compressing them              #
# --------------------------------------------------------------------- #

def compress_none(radii, weights, function, rule, length):
    """Return the function as Grasp2K gave it."""
    return function


def compress_cutoff(radii, weights, function, rule, length):
    """Compress a function by a smooth cutoff and restore its norm.

    The function is multiplied by

    ##  exp( -(r / r_cut)^power ),   r_cut = multiple * length ,

    and divided by the square root of the integral of its square. The
    factor is 1 at the nucleus, is never exactly zero, and it and all
    its derivatives are continuous: nothing is set to zero at any
    radius. Well inside r_cut the orbital is nearly untouched (at half
    of r_cut with power 4 the factor is 0.94); beyond r_cut it falls
    away quickly. ``power`` sets how sharply.

    ``length`` is the reference length in Bohr: the valence radius of
    the neutral atom, or 1.
    """
    cut_radius = rule["multiple"] * length
    changed = function * np.exp(-(radii / cut_radius) ** rule["power"])
    return changed / np.sqrt(np.sum(weights * changed**2))


# Every way of compressing an orbital, by name. A further method is a
#   further function with this signature and a further entry here; no
#   other part of the fitter changes.
COMPRESSION_METHODS = {"none": compress_none, "cutoff": compress_cutoff}


def load_functions(definition):
    """Read the runs of a definition and prepare every function.

    Returns
    -------
    runs : dict
        Run name -> the run as ``org_radwavefn.read_run`` returns it,
        all extended to one common grid.
    items : list of dict
        One per function to be fitted. Each has ``orbital`` (its entry
        in the definition), ``class`` (core, valence or added),
        ``label``, ``power`` (the function behaves as r^power at the
        nucleus), ``run`` (the run name), ``original`` (as Grasp2K gave
        it), ``target`` (what is fitted: the compressed function, or
        the original) and ``compressed`` (whether they differ).
    valence_radius : float or None
        The largest mean radius among the valence orbitals taken from
        the reference run, in Bohr: the reference length of the
        compression.

    An orbital is of class *added* when the run it comes from was made
    for it (it is that run's target): an orbital unoccupied in the
    neutral atom, computed in an ion.
    """
    element = checked_name(definition["element"], "the element")
    names = {orbital["run"] for orbital in definition["orbitals"]}
    names.add(definition["reference_run"])
    runs = {}
    for name in sorted(names):
        run_dir = os.path.join(definition["runs"], element, name)
        if not os.path.isfile(os.path.join(run_dir, "record.toml")):
            if name == definition["reference_run"] and name not in {
                    orbital["run"] for orbital in definition["orbitals"]}:
                continue
            raise ValueError(f"there is no finished run at {run_dir}")
        runs[name] = orw.read_run(run_dir, definition["norm_limit"])

    # Runs used together must share one grid law.
    names_read = sorted(runs)
    first = runs[names_read[0]]
    for name in names_read[1:]:
        other = runs[name]
        if (other["rnt"], other["h"], other["hp"]) != (
                first["rnt"], first["h"], first["hp"]):
            raise ValueError(f"the runs {names_read[0]} and {name} were"
                             " made on different radial grids")
    radii = max((run["r"] for run in runs.values()), key=len)
    for run in runs.values():
        orw.extend_run(run, radii)
    weights = first["weights"]

    items = []
    for orbital in definition["orbitals"]:
        run = runs[orbital["run"]]
        if not run["converged"] and not orbital["accept_unconverged"]:
            raise ValueError(
                f"the run {orbital['run']} did not converge; an orbital"
                " from it is used only if its entry in the definition"
                " says accept_unconverged = true")
        principal, ang_mom = orw.parse_label(orbital["label"])
        if orbital["role"] == "core":
            orbital_class = "core"
        elif run["target"] == orbital["label"]:
            orbital_class = "added"
        else:
            orbital_class = "valence"
        for entry in orw.entries(run, principal, ang_mom,
                                 definition["kind"]):
            items.append({"orbital": orbital, "class": orbital_class,
                          "label": entry["label"],
                          "power": entry["power"],
                          "run": orbital["run"],
                          "original": entry["function"]})

    # The reference length: the reach of the neutral atom's valence.
    #   Small components are left out; their norm is not 1.
    candidates = [
        orw.mean_radius(runs[item["run"]], item["original"])
        for item in items
        if item["class"] == "valence"
        and item["run"] == definition["reference_run"]
        and not item["label"].endswith(":small")
        and definition["kind"] != "four_component"]
    valence_radius = max(candidates) if candidates else None

    for item in items:
        rule = item["orbital"]["compression"] or definition["compression"]
        wanted = item["class"] != "core" and (
            rule["applies_to"] == "valence"
            or (rule["applies_to"] == "added"
                and item["class"] == "added"))
        if wanted and rule["method"] != "none":
            if rule["reference"] == "valence_radius":
                if valence_radius is None:
                    raise ValueError(
                        "the compression refers to the valence radius,"
                        " but no valence orbital of the definition is"
                        f" taken from {definition['reference_run']}")
                length = valence_radius
            else:
                length = 1.0
            item["target"] = COMPRESSION_METHODS[rule["method"]](
                radii, weights, item["original"], rule, length)
            item["compressed"] = True
        else:
            item["target"] = item["original"]
            item["compressed"] = False
    return runs, items, valence_radius


# --------------------------------------------------------------------- #
#                       The exponents and the fit                        #
# --------------------------------------------------------------------- #

def geometric_series(smallest, largest, count):
    """Return ``count`` exponents in a geometric series, ascending.

    ##  a_k = smallest * (largest / smallest)^(k / (count - 1)),
    ##        k = 0 .. count - 1

    Each is rounded to the digits of the basis file.
    """
    return [rounded(smallest * (largest / smallest) ** (
        index / (count - 1.0))) for index in range(count)]


def widening_series(smallest, largest, count, growth):
    """Return ``count`` exponents that are closely spaced at the
    diffuse end and steadily wider toward the tight end.

    The step from one exponent to the next, measured in the logarithm,
    grows by the same amount each time:

    ##  ln a_(k+1) - ln a_k = d * (1 + (growth - 1) * k / (count - 2)),
    ##        k = 0 .. count - 2

    with d fixed by the two ends. ``growth`` is the last step over the
    first; with growth = 1 every step is the same and the list is the
    geometric series.

    Why this shape. The functions of one element make opposite demands
    on the one list they share. A core orbital needs very large
    exponents, but few of them: near the nucleus it is smooth on a
    logarithmic scale. A valence orbital, above all a compressed one
    with several sign changes, needs many closely spaced small
    exponents. A geometric series that is spaced closely enough for
    the second spends most of its terms where only the first is
    served.

    Each exponent is rounded to the digits of the basis file, and the
    two ends are exactly ``smallest`` and ``largest``.
    """
    if count == 2:
        return [rounded(smallest), rounded(largest)]
    step_sizes = 1.0 + (growth - 1.0) * np.arange(count - 1) / (
        count - 2.0)
    step_sizes *= math.log(largest / smallest) / step_sizes.sum()
    logs = math.log(smallest) + np.concatenate(
        ([0.0], np.cumsum(step_sizes)))
    exponents = [rounded(value) for value in np.exp(logs)]
    exponents[0] = rounded(smallest)
    exponents[-1] = rounded(largest)
    return exponents


def exact_norm(exponents, power, coefficients):
    """Return the exact integral of the square of a fitted function.

    The function is r^power * sum_k c_k exp(-a_k r^2), and

    ##  integral_0^inf r^(2 power) exp(-(a_j + a_k) r^2) dr
    ##      = Gamma(power + 1/2) / ( 2 (a_j + a_k)^(power + 1/2) ) .
    """
    exponents = np.asarray(exponents)
    sums = exponents[:, None] + exponents[None, :]
    pair = math.gamma(power + 0.5) / (2.0 * sums ** (power + 0.5))
    return float(coefficients @ pair @ coefficients)


# Number of decimal digits carried while the cancellation factor is
#   summed. The factor of a badly spaced basis passes 1e17, which
#   double precision cannot state (its sum of terms is then nothing
#   but rounding error); fifty digits leave more than thirty to spare.
CANCELLATION_DIGITS = 50


def cancellation_factor(exponents, power, coefficients):
    """Return how strongly the terms of a fitted function cancel.

    The norm of r^power * sum_k c_k exp(-a_k r^2) is a sum over every
    pair of terms (see `exact_norm`). Leaving out the constant
    Gamma(power + 1/2) / 2 that all pairs share, one pair gives

    ##  term_jk = c_j c_k / (a_j + a_k)^(power + 1/2) ,

    and the factor returned is

    ##  sum_jk |term_jk|  /  | sum_jk term_jk | .

    It is 1 when every coefficient has the same sign. When neighbouring
    Gaussians are nearly the same function, a fit resolves the small
    difference between them with large coefficients of opposite sign,
    and the factor grows: its logarithm to base ten is the number of
    digits that the norm, and with it every matrix element of the
    function, loses to subtraction, out of the sixteen that double
    precision holds. A factor of 1e3 is harmless; 1e16 means that
    nothing computed from the function in double precision is
    trustworthy.

    The sums are formed in decimal arithmetic of CANCELLATION_DIGITS
    digits, from the coefficients and exponents exactly as given (the
    rounded numbers that go into the basis file). `power` is a whole
    number, so the half-integer power is a whole power times a square
    root. Returns infinity if the terms cancel to exactly zero.
    """
    with localcontext() as context:
        context.prec = CANCELLATION_DIGITS
        exact_exponents = [Decimal(float(value)) for value in exponents]
        exact_coefficients = [Decimal(float(value))
                              for value in coefficients]
        total = Decimal(0)
        total_of_magnitudes = Decimal(0)
        for exponent_j, coefficient_j in zip(exact_exponents,
                                             exact_coefficients):
            for exponent_k, coefficient_k in zip(exact_exponents,
                                                 exact_coefficients):
                exponent_sum = exponent_j + exponent_k
                term = (coefficient_j * coefficient_k
                        / (exponent_sum ** int(power)
                           * exponent_sum.sqrt()))
                total += term
                total_of_magnitudes += abs(term)
        if total == 0:
            return math.inf
        return float(total_of_magnitudes / abs(total))


def evaluate_fit(radii, exponents, power, coefficients):
    """Return a fitted function on the grid.

    ##  P_fit(r) = r^power * sum_k c_k exp(-a_k r^2)
    """
    gaussians = np.exp(-np.outer(radii**2, np.asarray(exponents)))
    return radii**power * (gaussians @ np.asarray(coefficients))


def fit_group(radii, weights, exponents, power, targets, rcond):
    """Fit several functions of one power with one list of exponents.

    For each target P the coefficients c_k are those that make the
    integral of (P - P_fit)^2 smallest. On the grid that is a linear
    least-squares problem: the matrix has one row per grid point and
    one column per exponent, and every row is multiplied by the square
    root of its integration weight, so that the plain sum of squares
    the solver minimizes is the integral.

    Each column is first divided by its length; Gaussians of very
    different exponents differ enormously in size, and this keeps the
    solver from being governed by that alone. The problem is solved by
    singular value decomposition. Gaussians in a geometric series are
    nearly dependent on one another, and the more direct route through
    the squared matrix A^T A would square that difficulty.

    Each solution is then rescaled to unit norm with the exact integral
    of ``exact_norm`` and rounded to the digits of the basis file.

    Parameters
    ----------
    exponents : sequence
        The beginning of the element's list that this power uses.
    targets : list of arrays
        The functions to fit, on the grid.
    rcond : float or None
        Cutoff on small singular values; None is numpy's default.

    Returns
    -------
    coefficients : list of arrays, one per target
    condition : float
        Largest singular value of the matrix over the smallest.
    """
    exponents = np.asarray(exponents)
    root_weights = np.sqrt(weights)
    matrix = (root_weights[:, None] * radii[:, None] ** power
              * np.exp(-np.outer(radii**2, exponents)))
    lengths = np.linalg.norm(matrix, axis=0)
    matrix = matrix / lengths
    right_side = root_weights[:, None] * np.column_stack(targets)
    solution, _, _, singular = np.linalg.lstsq(matrix, right_side,
                                               rcond=rcond)
    coefficients = []
    for column in range(solution.shape[1]):
        values = solution[:, column] / lengths
        norm = exact_norm(exponents, power, values)
        if not math.isfinite(norm) or norm <= 0.0:
            # The exponents are so nearly dependent that the
            #   coefficients are huge and cancel, and the sum for the
            #   norm has lost every digit. The fit is unusable:
            #   not-a-number coefficients make every measure
            #   not-a-number, which ``judge`` counts as failing, so
            #   this trial fails and the search goes on.
            coefficients.append(np.full(len(values), math.nan))
            continue
        values = values / math.sqrt(norm)
        coefficients.append(np.array([rounded(value)
                                      for value in values]))
    condition = float(singular[0] / singular[-1]) if singular[-1] > 0 \
        else math.inf
    return coefficients, condition


# --------------------------------------------------------------------- #
#                              The measures                              #
# --------------------------------------------------------------------- #

def sign_changes(function, threshold):
    """Count the sign changes of a function.

    Only values above ``threshold`` times the largest magnitude are
    looked at, so that the noise of a vanishing tail is not counted. A
    poor fit shows itself in oscillations the orbital does not have.
    """
    largest = np.max(np.abs(function))
    if largest == 0.0:
        return 0
    signs = np.sign(function[np.abs(function) > threshold * largest])
    return int(np.sum(signs[1:] != signs[:-1]))


def derivative(function, mesh):
    """Return dP/dr of a function on the grid.

    The derivative is taken in the grid variable t, in which the points
    are evenly spaced by h, with five-point formulas (fourth order in
    h): the central one,

    ##  f'(t_i) = (f[i-2] - 8 f[i-1] + 8 f[i+1] - f[i+2]) / (12 h) ,

    and one-sided ones at the two points next to each end. Then
    dP/dr = (dP/dt) / (dr/dt).

    The same formula is used for the orbital as Grasp2K gave it, the
    compressed one and the fitted one, so that an error of the formula
    enters the three energies alike and leaves their differences clean.
    """
    f = function
    slope_t = np.empty_like(f)
    slope_t[2:-2] = f[:-4] - 8.0 * f[1:-3] + 8.0 * f[3:-1] - f[4:]
    slope_t[0] = (-25.0 * f[0] + 48.0 * f[1] - 36.0 * f[2]
                  + 16.0 * f[3] - 3.0 * f[4])
    slope_t[1] = (-3.0 * f[0] - 10.0 * f[1] + 18.0 * f[2]
                  - 6.0 * f[3] + f[4])
    slope_t[-1] = (25.0 * f[-1] - 48.0 * f[-2] + 36.0 * f[-3]
                   - 16.0 * f[-4] + 3.0 * f[-5])
    slope_t[-2] = (3.0 * f[-1] + 10.0 * f[-2] - 18.0 * f[-3]
                   + 6.0 * f[-4] - f[-5])
    slope_t /= 12.0 * mesh["h"]
    return slope_t / orw.grid_slope(mesh["r"], mesh["rnt"], mesh["hp"])


def running_integral(values, mesh):
    """Return the integral of ``values`` from 0 to each grid point.

    The integral is formed in the grid variable t, one interval at a
    time, and accumulated. Each interval is integrated through the
    cubic that passes through its two ends and the point beyond each:

    ##  integral over [t_i, t_i+1] of g
    ##      = (h / 24) (-g[i-1] + 13 g[i] + 13 g[i+1] - g[i+2]) ,

    and the first and last intervals, which lack a point on one side,
    through the cubic of the four nearest points:

    ##  (h / 24) (9 g[0] + 19 g[1] - 5 g[2] + g[3]) .

    The plain trapezoid rule is exact enough for a whole integral of a
    function that vanishes at both ends, but not for a running one,
    which stops where the integrand is large.
    """
    g = values * orw.grid_slope(mesh["r"], mesh["rnt"], mesh["hp"])
    steps = np.empty(len(g) - 1)
    steps[1:-1] = -g[:-3] + 13.0 * g[1:-2] + 13.0 * g[2:-1] - g[3:]
    steps[0] = 9.0 * g[0] + 19.0 * g[1] - 5.0 * g[2] + g[3]
    steps[-1] = 9.0 * g[-1] + 19.0 * g[-2] - 5.0 * g[-3] + g[-4]
    steps *= mesh["h"] / 24.0
    return np.concatenate(([0.0], np.cumsum(steps)))


def potential(run, atomic_number):
    """Return the potential used to measure the energy of an orbital.

    ##  V(r) = -Z/r + V_H(r) + V_x(r)

    V_H is the electrostatic potential of the electrons of the run the
    orbital came from, and V_x the exchange potential of the local
    density approximation for the same electrons. With n(r) the radial
    density (electrons per unit of r):

    ##  V_H(r) = (1/r) integral_0^r n ds + integral_r^inf (n/s) ds
    ##  V_x(r) = -( 3 n / (4 pi^2 r^2) )^(1/3)

    in Hartree. (The density per unit volume is n / 4 pi r^2, and the
    exchange potential is -(3 rho / pi)^(1/3).)

    This potential is a measuring stick and not a physical result: the
    nucleus is a point and exchange is local, where Grasp2K uses a
    finite nucleus and exact exchange. It is used to compare functions
    of one orbital with one another, never to report an orbital energy.

    At r = 0, the first grid point, the nuclear term is set to zero.
    Every function it multiplies is zero there, and so is the product.
    """
    radii = run["r"]
    density = orw.radial_density(run)
    safe_radii = np.where(radii > 0.0, radii, 1.0)

    inner = running_integral(density, run)
    over_r = np.where(radii > 0.0, density / safe_radii, 0.0)
    outward = running_integral(over_r, run)
    outer = outward[-1] - outward
    hartree = np.where(radii > 0.0, inner / safe_radii, 0.0) + outer

    exchange = -np.cbrt(3.0 * density / (4.0 * math.pi**2
                                         * safe_radii**2))
    exchange[radii <= 0.0] = exchange[1]

    nuclear = np.where(radii > 0.0, -atomic_number / safe_radii, 0.0)
    return nuclear + hartree + exchange


def energy(function, ang_mom, potential_values, mesh):
    """Return the energy of a radial function and its kinetic part.

    ##  E[P] = integral ( (1/2) P'^2 + l(l+1) P^2 / (2 r^2)
    ##                    + V(r) P^2 ) dr

    in Hartree, for a unit-norm P(r) = r R(r) of angular momentum l.
    The first two terms are the kinetic energy (non-relativistic). At
    r = 0 every P is zero and P^2 / r^2 tends to zero for the functions
    that occur, so that term is set to zero there.

    Returns (total, kinetic).
    """
    radii = mesh["r"]
    weights = mesh["weights"]
    safe_radii = np.where(radii > 0.0, radii, 1.0)
    slope_part = 0.5 * derivative(function, mesh) ** 2
    centrifugal = np.where(
        radii > 0.0,
        ang_mom * (ang_mom + 1.0) * function**2 / (2.0 * safe_radii**2),
        0.0)
    kinetic = float(np.sum(weights * (slope_part + centrifugal)))
    total = kinetic + float(np.sum(weights * potential_values
                                   * function**2))
    return total, kinetic


def measure(item, exponents, coefficients, mesh, potential_values,
            definition):
    """Compute every measure of one fit.

    All refer to functions P on the grid. *Target* is the function that
    was fitted: the compressed orbital if compression was applied, the
    orbital as Grasp2K gave it otherwise.

      fit_error       square root of the integral of
                      (P_fit - P_target)^2: 0 for identical functions,
                      1.41 for unit-norm functions with no overlap
      signs_*         sign changes of the target and of the fit
      radius_*        mean radius of the original, target and fit
      energy_*        energy of each of the three (see ``energy``)
      kinetic_*       its kinetic part, which depends on no model of
                      the potential
      compression_cost          energy_target - energy_original: what
                                the compression costs in the orbital's
                                own atom
      energy_error              energy_fit - energy_target
      *_kinetic                 the kinetic parts of those two
      grid_norm       the norm of the fit on the grid (1 if the
                      rounding of the coefficients did no harm)
      largest_coefficient       the largest magnitude among the
                      coefficients; large values of alternating sign
                      mean the function is built from cancelling terms
      cancellation    the cancellation factor of the function (see
                      `cancellation_factor`): how many times larger the
                      terms of its norm are than the norm. Recorded so
                      that it can be watched; no fit passes or fails by
                      it and the search does not look at it

    The energies are left out (None) for the four-component kind: the
    energy above is defined for a single radial function.
    """
    radii = mesh["r"]
    weights = mesh["weights"]
    fitted = evaluate_fit(radii, exponents, item["power"], coefficients)
    threshold = definition["sign_threshold"]

    def radius(function):
        return float(np.sum(weights * function**2 * radii))

    record = {
        "fit_error": float(np.sqrt(np.sum(
            weights * (fitted - item["target"]) ** 2))),
        "signs_target": sign_changes(item["target"], threshold),
        "signs_fitted": sign_changes(fitted, threshold),
        "radius_original": radius(item["original"]),
        "radius_target": radius(item["target"]),
        "radius_fitted": radius(fitted),
        "grid_norm": float(np.sum(weights * fitted**2)),
        "largest_coefficient": float(np.max(np.abs(coefficients))),
        "cancellation": cancellation_factor(exponents, item["power"],
                                            coefficients),
    }
    energy_keys = ("energy_original", "energy_target", "energy_fitted",
                   "kinetic_original", "kinetic_target",
                   "kinetic_fitted", "compression_cost",
                   "compression_cost_kinetic", "energy_error",
                   "energy_error_kinetic")
    if definition["kind"] == "four_component":
        record.update({key: None for key in energy_keys})
    else:
        ang_mom = item["power"] - 1
        total_o, kinetic_o = energy(item["original"], ang_mom,
                                    potential_values, mesh)
        if item["compressed"]:
            total_t, kinetic_t = energy(item["target"], ang_mom,
                                        potential_values, mesh)
        else:
            total_t, kinetic_t = total_o, kinetic_o
        total_f, kinetic_f = energy(fitted, ang_mom, potential_values,
                                    mesh)
        record.update({
            "energy_original": total_o, "energy_target": total_t,
            "energy_fitted": total_f, "kinetic_original": kinetic_o,
            "kinetic_target": kinetic_t, "kinetic_fitted": kinetic_f,
            "compression_cost": total_t - total_o,
            "compression_cost_kinetic": kinetic_t - kinetic_o,
            "energy_error": total_f - total_t,
            "energy_error_kinetic": kinetic_f - kinetic_t})
    return record, fitted


def judge(record, limits):
    """Decide whether one fit passes.

    A fit passes if it is within every limit stated for its class and
    the fitted function has the same number of sign changes as the
    target. The last condition needs no model, and a poor fit is known
    to break it.

    Returns (passed, ratio). ``ratio`` is the largest of value / limit
    over the stated limits (0 if none is stated): below 1 the fit is
    inside its limits, and the smaller the further inside.
    """
    ratios = [0.0]
    if limits["fit_error"] is not None:
        ratios.append(record["fit_error"] / limits["fit_error"])
    if (limits["energy_error"] is not None
            and record["energy_error"] is not None):
        ratios.append(abs(record["energy_error"])
                      / limits["energy_error"])
    # A measure that is not a number can be within no limit.
    ratio = math.inf if any(math.isnan(value)
                            for value in ratios) else max(ratios)
    passed = bool(ratio <= 1.0 and record["signs_fitted"]
                  == record["signs_target"])
    return passed, ratio


def onsite_overlaps(items, results, weights):
    """Return the overlaps between the functions on one atom.

    For every pair of functions of the same power: the integral of the
    product of the two targets, beside that of the two fits. A valence
    function is made orthogonal to the core functions inside the
    engine, so an error in a core function passes into every valence
    function of that angular momentum; this table shows it. Nothing is
    corrected on account of it.
    """
    overlaps = []
    for first in range(len(items)):
        for second in range(first + 1, len(items)):
            if items[first]["power"] != items[second]["power"]:
                continue
            overlaps.append({
                "first": items[first]["label"],
                "second": items[second]["label"],
                "numerical": float(np.sum(
                    weights * items[first]["target"]
                    * items[second]["target"])),
                "fitted": float(np.sum(
                    weights * results[first]["fitted"]
                    * results[second]["fitted"]))})
    return overlaps


# --------------------------------------------------------------------- #
#                       One trial, and the search                        #
# --------------------------------------------------------------------- #

def count_for_power(terms_by_l, power):
    """Return how many exponents a function of this power uses.

    The power is l + 1. A small component can have l = 4, one beyond
    the four counts the engine's file holds; it then uses the f count.
    """
    return terms_by_l[min(power - 1, NUM_ANG_MOM - 1)]


def trial(items, exponents, terms_by_l, definition, mesh, potentials):
    """Fit every item with one list of exponents and judge the result.

    Returns a dict with ``exponents``, ``terms_by_l``, ``results`` (one
    per item, in order: its coefficients, the fitted function, its
    measure record, whether it passed and its ratio), ``conditions``
    (the condition number of the fit's matrix for each power),
    ``failing`` (the labels that did not pass), ``worst_ratio`` and
    ``passed``.
    """
    results = [None] * len(items)
    conditions = {}
    for power in sorted({item["power"] for item in items}):
        members = [index for index, item in enumerate(items)
                   if item["power"] == power]
        used = exponents[:count_for_power(terms_by_l, power)]
        coefficients, condition = fit_group(
            mesh["r"], mesh["weights"], used, power,
            [items[index]["target"] for index in members],
            definition["rcond"])
        conditions[power] = condition
        for index, values in zip(members, coefficients):
            item = items[index]
            record, fitted = measure(item, used, values, mesh,
                                     potentials[item["run"]],
                                     definition)
            record["condition"] = condition
            passed, ratio = judge(
                record, definition["tolerance"][item["class"]])
            results[index] = {"coefficients": values, "fitted": fitted,
                              "record": record, "passed": passed,
                              "ratio": ratio}
    failing = [item["label"] for item, result in zip(items, results)
               if not result["passed"]]
    return {"exponents": list(exponents),
            "terms_by_l": list(terms_by_l), "results": results,
            "conditions": conditions, "failing": failing,
            "worst_ratio": max([result["ratio"] for result in results],
                               default=0.0),
            "passed": not failing}


def better(first, second):
    """Say whether one trial is better than another.

    Fewer failing functions is better; with the same number, the
    smaller worst ratio.
    """
    return (len(first["failing"]), first["worst_ratio"]) < (
        len(second["failing"]), second["worst_ratio"])


def search(items, definition, mesh, potentials):
    """Find the smallest basis that passes the tolerance.

    With an explicit list of exponents, or with single numbers for the
    number of terms and the largest exponent, the fit is made once and
    judged. Otherwise:

    1. For each number of terms N, from the lower bound up: for each
       trial value of the largest exponent (evenly spaced in the
       logarithm across its range) and, for a widening series, each
       trial value of the growth (likewise), fit every function with
       all N exponents. Once some N has a trial that passes, the best trial
       of that N is kept and N is not increased further. The cost of a
       basis in the engine grows with the number of exponents, which
       is why the smallest passing basis is wanted.
    2. With that list fixed, the count of p is lowered as far as every
       p function still passes, then d (no higher than p), then f.
       This runs only when a range of terms was given: a single number
       of terms is a request for exactly that basis.

    If nothing passes, the trial that came closest is returned, with
    ``passed`` false.

    On s and p counts: historically the s and p functions always
    shared one number of terms. There is no physical reason for that
    constraint, and step 2 removes it while keeping
    N_s >= N_p >= N_d >= N_f, which the engine's file requires.
    """
    highest_l = min(max(item["power"] for item in items) - 1,
                    NUM_ANG_MOM - 1)
    table = definition["exponents"]
    if table["series"] == "explicit":
        return trial(items, table["values"], table["terms_by_l"],
                     definition, mesh, potentials)

    terms = table["terms"]
    term_counts = (list(range(terms[0], terms[1] + 1))
                   if isinstance(terms, list) else [terms])
    largest = table["largest"]
    if isinstance(largest, list):
        largest_values = list(np.logspace(
            math.log10(largest[0]), math.log10(largest[1]),
            table["largest_trials"]))
    else:
        largest_values = [largest]
    # A geometric series has no growth to try; None stands for that.
    growth_values = [None]
    if table["series"] == "widening":
        growth = table["growth"]
        if isinstance(growth, list):
            growth_values = list(np.logspace(
                math.log10(growth[0]), math.log10(growth[1]),
                table["growth_trials"]))
        else:
            growth_values = [growth]

    best = None
    for count in term_counts:
        counts = [count if ang_mom <= highest_l else 0
                  for ang_mom in range(NUM_ANG_MOM)]
        for value in largest_values:
            for growth_value in growth_values:
                if growth_value is None:
                    exponents = geometric_series(table["smallest"],
                                                 value, count)
                else:
                    exponents = widening_series(
                        table["smallest"], value, count, growth_value)
                this = trial(items, exponents, counts, definition,
                             mesh, potentials)
                # A search chose these two; the fit record states them.
                this["largest_used"] = float(value)
                this["growth_used"] = (None if growth_value is None
                                       else float(growth_value))
                if best is None or better(this, best):
                    best = this
        if best["passed"]:
            break

    if best["passed"] and isinstance(terms, list):
        counts = list(best["terms_by_l"])
        for ang_mom in range(1, highest_l + 1):
            members = [item for item in items
                       if min(item["power"] - 1,
                              NUM_ANG_MOM - 1) == ang_mom]
            counts[ang_mom] = min(counts[ang_mom], counts[ang_mom - 1])
            if not members:
                continue
            kept = counts[ang_mom]
            for count in range(counts[ang_mom] - 1, 1, -1):
                attempt = list(counts)
                attempt[ang_mom] = count
                if not trial(members, best["exponents"], attempt,
                             definition, mesh, potentials)["passed"]:
                    break
                kept = count
            counts[ang_mom] = kept
        chosen = (best["largest_used"], best["growth_used"])
        best = trial(items, best["exponents"], counts, definition,
                     mesh, potentials)
        best["largest_used"], best["growth_used"] = chosen
    return best


# --------------------------------------------------------------------- #
#                         Writing the basis file                         #
# --------------------------------------------------------------------- #

def write_values(handle, values):
    """Write numbers in Fortran E18.8 form, four to a line."""
    values = list(values)
    for start in range(0, len(values), VALUES_PER_LINE):
        handle.write("".join(
            fortran_e(float(value))
            for value in values[start:start + VALUES_PER_LINE]) + "\n")


def write_functions(handle, functions):
    """Write a list of radial functions in the engine's form.

    For each: a line with the number of components (1) and the number
    of the smallest basis the function belongs to; a line with n, l,
    2l, the number of states 2(2l + 1), and the component index (1);
    then the coefficients. The third and fourth integers are written
    as the contract program writes them for the present basis; the
    engine uses only n and l.
    """
    for function in functions:
        principal, ang_mom = function["n"], function["l"]
        handle.write(f"{1:>8}{function['basis']:>8}\n")
        handle.write(f"{principal:>8}{ang_mom:>8}{2 * ang_mom:>8}"
                     f"{(2 * ang_mom + 1) * 2:>8}{1:>8}\n")
        write_values(handle, function["coefficients"])


def write_wf(path, best, items, with_core):
    """Write the basis in the form the engine reads.

    The layout, which makeinput.py reads by counting lines and which
    must therefore be kept exactly:

    ##  NUM_ALPHA_S_P_D_F
    ##     N_s N_p N_d N_f
    ##  ALPHAS
    ##     the N_s exponents, ascending, four to a line
    ##  NUM_CORE_RADIAL_FNS
    ##     count in MB, in FB, in EB   (each includes the one before)
    ##  NL_RADIAL_FUNCTIONS            (absent when the count is 0)
    ##     the core functions
    ##  NUM_VALE_RADIAL_FNS
    ##     count in MB, in FB, in EB
    ##  NL_RADIAL_FUNCTIONS
    ##     the valence functions

    Functions are ordered by l, then by n. The coefficients are those
    of G(r) = sum c_k exp(-a_k r^2), where the basis function is
    R = r^l G and the integral of R^2 r^2 is 1.

    With ``with_core`` false no function is assigned to the core:
    those that were core are listed as valence functions of the
    minimal basis. makeinput.py uses a file of this form for an atom
    whose core is excited.
    """
    functions = []
    for item, result in zip(items, best["results"]):
        principal, ang_mom = orw.parse_label(item["orbital"]["label"])
        role = item["orbital"]["role"] if with_core else "valence"
        functions.append({"n": principal, "l": ang_mom,
                          "basis": item["orbital"]["basis"],
                          "role": role,
                          "coefficients": result["coefficients"]})
    functions.sort(key=lambda function: (function["l"], function["n"]))
    core = [function for function in functions
            if function["role"] == "core"]
    vale = [function for function in functions
            if function["role"] != "core"]

    with open(path, "w") as handle:
        handle.write("NUM_ALPHA_S_P_D_F\n")
        handle.write("".join(f"{count:>8}"
                             for count in best["terms_by_l"]) + "\n")
        handle.write("ALPHAS\n")
        write_values(handle, best["exponents"])
        handle.write("NUM_CORE_RADIAL_FNS\n")
        handle.write(f"{len(core):>8}" * 3 + "\n")
        if core:
            handle.write("NL_RADIAL_FUNCTIONS\n")
            write_functions(handle, core)
        handle.write("NUM_VALE_RADIAL_FNS\n")
        handle.write("".join(
            f"{sum(1 for f in vale if f['basis'] <= number):>8}"
            for number in (1, 2, 3)) + "\n")
        if vale:
            handle.write("NL_RADIAL_FUNCTIONS\n")
            write_functions(handle, vale)


# --------------------------------------------------------------------- #
#                     The fit record and the table                       #
# --------------------------------------------------------------------- #

def write_fit_record(path, definition, runs, valence_radius, best,
                     items, overlaps):
    """Write the record of a fit as TOML.

    The record lets a stored basis be traced to the runs it was made
    from and the quality of every fit be read afterwards. It holds the
    verdict; the definition as it was run; for each run that was read,
    its name, date, driver version and whether it converged (copied
    from the run's own record); the reference length of the
    compression; the exponents; every measure of every function; and
    the overlaps on the atom.
    """
    lines = ["# Written by interFit.py: how this basis was made and"
             " how well each", "#   orbital was fitted. Energies in"
             " Hartree, radii in Bohr.", "[fit]"]
    lines += toml_pairs({
        "date": datetime.now().isoformat(timespec="seconds"),
        "fitter_version": source_version(),
        "passed": best["passed"], "failing": best["failing"],
        "worst_ratio": best["worst_ratio"]})

    lines += ["", "[definition]"]
    lines += definition_lines(definition, prefix="definition.")

    for name in sorted(runs):
        record = runs[name]["record"]
        lines += ["", "[[run]]"]
        lines += toml_pairs({
            "name": name,
            "date": str(record.get("run", {}).get("date", "unknown")),
            "driver_version": str(record.get("run", {}).get(
                "driver_version", "unknown")),
            "converged": runs[name]["converged"]})

    lines += ["", "[compression]"]
    lines += toml_pairs({"valence_radius": valence_radius})

    lines += ["", "[exponents]"]
    lines += toml_pairs({"values": best["exponents"],
                         "terms_by_l": best["terms_by_l"],
                         "largest_used": best.get("largest_used"),
                         "growth_used": best.get("growth_used")})

    for item, result in zip(items, best["results"]):
        lines += ["", "[[orbital]]"]
        lines += toml_pairs({
            "label": item["label"], "class": item["class"],
            "run": item["run"], "compressed": item["compressed"],
            "passed": result["passed"], "ratio": result["ratio"]})
        lines += toml_pairs(result["record"])
        lines += toml_pairs({"coefficients": result["coefficients"]})

    for overlap in overlaps:
        lines += ["", "[[overlap]]"]
        lines += toml_pairs(overlap)

    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


def print_table(definition, valence_radius, best, items):
    """Print the measures of every function and the verdict."""
    print(f"Basis {definition['name']} for {definition['element']}"
          f" ({definition['kind']})")
    if valence_radius is not None:
        print(f"Valence radius of the reference run:"
              f" {valence_radius:.3f} Bohr")
    print("Mean radius in Bohr as Grasp2K gave the orbital, as fitted"
          " to (after any")
    print("compression) and of the fit. Energies in Hartree. 'cancel' is")
    print("how many times larger the terms of the fit's norm are than")
    print("the norm (1: no cancellation); it does not enter the verdict.")
    print(f"{'orb':10s}{'class':8s}{'run':12s}{'<r> orig':>9s}"
          f"{'target':>8s}{'fit':>8s}{'fit err':>10s}{'signs':>7s}"
          f"{'compr cost':>12s}{'energy err':>12s}{'cancel':>9s}"
          f"  verdict")

    def number(value):
        return "           -" if value is None else f"{value:12.2e}"

    for item, result in zip(items, best["results"]):
        record = result["record"]
        signs = f"{record['signs_target']}/{record['signs_fitted']}"
        cost = record["compression_cost"] if item["compressed"] else None
        print(f"{item['label']:10s}{item['class']:8s}{item['run']:12s}"
              f"{record['radius_original']:9.3f}"
              f"{record['radius_target']:8.3f}"
              f"{record['radius_fitted']:8.3f}"
              f"{record['fit_error']:10.2e}{signs:>7s}"
              f"{number(cost)}{number(record['energy_error'])}"
              f"{record['cancellation']:9.1e}"
              f"  {'pass' if result['passed'] else 'FAIL'}")
    print(f"Terms for s, p, d, f: "
          + " ".join(str(count) for count in best["terms_by_l"]))
    exponents = np.array(best["exponents"])
    ratios = exponents[1:] / exponents[:-1]
    print(f"Exponents from {exponents[0]:.6g} to {exponents[-1]:.6g};"
          f" ratio between neighbours {ratios.min():.3f} to"
          f" {ratios.max():.3f}")
    if best["passed"]:
        print("Every orbital is within its tolerance.")
    else:
        print("THE TOLERANCE WAS NOT MET by: "
              + ", ".join(best["failing"]))


# --------------------------------------------------------------------- #
#                      Entry point and settings                          #
# --------------------------------------------------------------------- #

def load_defaults():
    """Read the default values from the resource control file.

    The file is ``interFitrc.py`` in the current directory if a local
    copy is present, else in ``$IMAGO_RC``.
    """
    rc_dir = os.getenv('IMAGO_RC')
    if not rc_dir:
        sys.exit("Error: $IMAGO_RC is not set. See instructions.")
    sys.path.insert(1, rc_dir)
    from interFitrc import parameters_and_defaults
    return parameters_and_defaults()


def parse_command_line(argv, defaults):
    """Build the argument parser and read the command line."""
    compression = defaults["compression"]
    exponents = defaults["exponents"]
    description_text = """
Fit orbitals computed by Grasp2K with Gaussians, to make one basis for
one element.

The orbitals must already exist as finished runs of graspElems.py. A
basis definition (a TOML file) says which orbital is taken from which
run, how valence orbitals are compressed, which Gaussian exponents are
used and what counts as an acceptable fit. Given ELEM BASIS --charge Q
instead, a definition is built by rule: orbitals occupied in the neutral
atom come from the run of the neutral atom, and every other orbital from
the run q<Q>_<orbital>.

Each fit is measured by its fit error (the square root of the integral
of the squared difference of the two unit-norm functions: 0 identical,
1.41 no overlap), by the energy it costs, and by whether the fit has as
many sign changes as the orbital.

Written into the current directory:
  <name>.definition.toml   the definition, every field filled in
  <name>.wf                the basis as the engine reads it
  <name>_nocore.wf         the same with no orbital in the core
  <name>.fit.toml          every measure of every fit
<name> is the symbol of the element in lower case (si) unless the
definition or --name gives another.
The exit status is 0 if every orbital met its tolerance and 1 if not;
the files are written either way.
"""
    epilog_text = """
Examples:
    interFit.py Si EB --charge 2 --runs ../survey_default
    interFit.py --definition si_trial.toml --smallest 0.08
    interFit.py Si FB --charge 2 --write-definition

Originally written by Ryan Thomas.
Please contact Paul Rulis (rulisp@umkc.edu) regarding questions.
Defaults are given in ./interFitrc.py or $IMAGO_RC/interFitrc.py.
"""
    parser = ap.ArgumentParser(
        prog="interFit.py",
        formatter_class=ap.RawDescriptionHelpFormatter,
        description=description_text, epilog=epilog_text)
    parser.add_argument(
        'spec', nargs='*', metavar='ELEM BASIS',
        help='Element symbol and basis (MB, FB or EB), to build a'
        ' definition by rule. Needs --charge. Default: none; give'
        ' this or --definition.')
    parser.add_argument(
        '--definition', metavar='FILE', default=None,
        help='A basis definition file. Default: none.')
    parser.add_argument(
        '--charge', type=int, default=None, metavar='Q',
        help='Charge of the ion each orbital unoccupied in the neutral'
        ' atom is taken from, with ELEM BASIS. There is no default.')
    parser.add_argument(
        '--runs', default=None, metavar='DIR',
        help='Directory holding the driver runs as'
        f' DIR/<element>/<run>/. Default: {defaults["runs"]}')
    parser.add_argument(
        '--name', default=None, metavar='NAME',
        help='Name of the files written (NAME.wf and the others).'
        ' Default: the name in the definition, or else the symbol of'
        ' the element in lower case (si), which is the name a basis'
        ' set directory needs.')
    parser.add_argument(
        '--kind', default=None, choices=orw.KINDS,
        help=f'Kind of basis. Default: {defaults["kind"]}')
    parser.add_argument(
        '--compression', default=None,
        choices=sorted(COMPRESSION_METHODS),
        help=f'How valence orbitals are compressed before fitting.'
        f' Default: {compression["method"]}')
    parser.add_argument(
        '--multiple', type=float, default=None, metavar='X',
        help='The cutoff radius is X times the reference length.'
        f' Default: {compression["multiple"]}')
    parser.add_argument(
        '--power', type=float, default=None, metavar='X',
        help='The cutoff factor is exp(-(r / r_cut)^X). Default:'
        f' {compression["power"]}')
    parser.add_argument(
        '--reference', default=None, choices=REFERENCES,
        help='Reference length of the compression: the largest mean'
        ' radius of the neutral atom\'s valence orbitals, or 1 Bohr.'
        f' Default: {compression["reference"]}')
    parser.add_argument(
        '--applies-to', dest='applies_to', default=None,
        choices=APPLIES_TO,
        help='Which orbitals are compressed: every valence orbital,'
        ' only those unoccupied in the neutral atom, or none.'
        f' Default: {compression["applies_to"]}')
    parser.add_argument(
        '--smallest', type=float, default=None, metavar='X',
        help=f'Smallest exponent. Default: {exponents["smallest"]}')
    parser.add_argument(
        '--largest', type=float, nargs='+', default=None, metavar='X',
        help='Largest exponent: one value, or two as a range to'
        f' search. Default: {exponents["largest"]}')
    parser.add_argument(
        '--series', default=None, choices=("geometric", "widening"),
        help='How the exponents are spaced between the smallest and'
        ' the largest: in one ratio throughout (geometric), or closely'
        ' at the diffuse end and steadily wider toward the tight end'
        f' (widening). Default: {exponents["series"]}')
    parser.add_argument(
        '--growth', type=float, nargs='+', default=None, metavar='X',
        help='For a widening series, the last step between'
        ' neighbouring exponents over the first, in the logarithm:'
        ' one value, or two as a range to search. 1 is the geometric'
        f' series. Default: {exponents["growth"]}')
    parser.add_argument(
        '--terms', type=int, nargs='+', default=None, metavar='N',
        help='Number of exponents: one value, or two as a range to'
        f' search. Default: {exponents["terms"]}')
    parser.add_argument(
        '--write-definition', dest='write_definition',
        action='store_true',
        help='Write the complete definition and fit nothing. Default:'
        ' off.')
    return parser.parse_args(argv)


def run_fit(definition):
    """Make the basis a complete definition describes.

    Returns the best trial, the items, the runs and the valence radius,
    after writing the basis files, the fit record and the table.
    """
    runs, items, valence_radius = load_functions(definition)
    any_run = next(iter(runs.values()))
    mesh = {key: any_run[key]
            for key in ("r", "weights", "rnt", "h", "hp")}
    potentials = {name: potential(run, definition["atomic_number"])
                  for name, run in runs.items()}
    best = search(items, definition, mesh, potentials)
    overlaps = onsite_overlaps(items, best["results"], mesh["weights"])

    name = definition["name"]
    if definition["kind"] == "one_component":
        write_wf(f"{name}.wf", best, items, with_core=True)
        write_wf(f"{name}_nocore.wf", best, items, with_core=False)
    write_fit_record(f"{name}.fit.toml", definition, runs,
                     valence_radius, best, items, overlaps)
    print_table(definition, valence_radius, best, items)
    return best, items, runs, valence_radius


def main(argv=None, defaults=None):
    """Run the fitter. Returns the exit status.

    0: every orbital met its tolerance. 1: the files were written but
    the tolerance was not met. 2: the request could not be carried out.
    """
    if defaults is None:
        defaults = load_defaults()
    args = parse_command_line(argv, defaults)
    try:
        if args.runs is not None:
            defaults = dict(defaults)
            defaults["runs"] = args.runs
        if args.definition is not None:
            if args.spec:
                raise ValueError("give either --definition or ELEM"
                                 " BASIS, not both")
            definition = load_definition(args.definition, defaults)
        elif len(args.spec) == 2:
            if args.charge is None:
                raise ValueError(
                    "there is no default charge: say with --charge"
                    " which ion the unoccupied orbitals are taken from")
            rule_defaults = dict(defaults)
            rule_defaults["name"] = args.name
            definition = rule_definition(args.spec[0], args.spec[1],
                                         args.charge, rule_defaults)
        else:
            raise ValueError("give --definition FILE or ELEM BASIS")
        definition = apply_options(definition, args, defaults)
        write_definition(definition,
                         f"{definition['name']}.definition.toml")
        if args.write_definition:
            return 0
        best = run_fit(definition)[0]
    except (ValueError, OSError, tomllib.TOMLDecodeError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 2
    return 0 if best["passed"] else 1


if __name__ == '__main__':
    # Everything before this point was a subroutine definition or a
    #   request to import information from external modules. Only now do
    #   we actually start running the program. The purpose of this is to
    #   allow another python program to import *this* script and call its
    #   functions internally.
    record_command()
    sys.exit(main())
