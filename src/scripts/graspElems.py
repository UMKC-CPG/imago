#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# PROGRAM: graspElems
# AUTHOR:  Patrick Ryan Thomas  (prtnpb@mail.umkc.edu)
# CONTACT: Paul Rulis (rulisp@umkc.edu)
#
# Runs the Grasp2K atomic structure programs for specified elements
# and writes each orbital of the atom (or ion) on a numerical radial
# grid. This is the first of the three stages that turn a relativistic
# atomic calculation into Imago basis functions: this driver, then the
# parser org_radwavefn.py, then the Gaussian fitter interFit.py.
#
# One Grasp2K calculation is described completely by a RECIPE: the
# element, the charge of the ion, the orbital the calculation exists
# to produce (the "target", if any), the electron configuration, the
# radial grid, and the optimization steps with their stopping
# conditions. A recipe is either built by rule from the command line
# or read from a TOML file.
#
# Why ions?  A basis needs orbitals that the neutral atom leaves
# empty (Si 3d, 4s, 4p). An atomic-like shape for such an orbital is
# obtained from a calculation in which the orbital actually holds an
# electron, and the positive charge of an ion keeps that electron
# bound and reasonably compact.
#
# Usage:
#   Run the neutral atom and one ion per unoccupied orbital:
#     graspElems.py Si FB --charges 1
#     graspElems.py C all --charges 1 2
#     graspElems.py total MB --charges 1
#
#   Run chosen target orbitals only:
#     graspElems.py Si MB --targets 4s --charges 0 1 2 3
#
#   Run recipe files (each run writes one, so any run can be repeated):
#     graspElems.py --recipe Si/q1_4s/recipe.toml
#
#   Print a table of what the runs reported, without running anything:
#     graspElems.py Si FB --charges 1 --summarize
#
#   Write job files for a batch system instead of running:
#     graspElems.py total FB --charges 1 --batch -nc 16
#
# Each run occupies the directory <element>/<recipe name>/ below the
# directory the script is started in, for example Si/q1_4s/. Beside
# Grasp2K's own files it holds:
#   recipe.toml          the recipe exactly as it was run
#   record.toml          what the calculation reported
#   <program>.answers    the lines given to each Grasp2K program
#   <program>.out        everything that program printed
#   rwfn.out             the orbitals as text, for org_radwavefn.py

import argparse as ap
import os
import re
import shlex
import stat
import sys
import subprocess
import tomllib
from dataclasses import dataclass, field
from datetime import datetime

from element_data import ElementData

_ed = ElementData()
_ed.init_element_data()


# --------------------------------------------------------------------------- #
#                              Constants                                       #
# --------------------------------------------------------------------------- #

# The Grasp2K programs this script is allowed to launch.  The pipeline
#   drives a fixed sequence of them, so the set is closed and can be
#   stated here.  run_grasp checks its argument against this set before
#   building a path from it, which keeps the name of the program to be
#   executed a choice among known constants rather than a string that
#   merely happens, today, to be passed from a caller in this file.
GRASP_PROGRAMS = frozenset({
    'rnucleus', 'csl', 'rcsfblock', 'rangular', 'rwfnestimate',
    'rmcdhf', 'readrwf'})

# Characters that would carry special meaning if the answer script
#   below were ever handled by a command shell.  It is not -- it goes
#   to the child process's standard input -- but the answers a Grasp2K
#   program expects are numbers, single letters, file names and orbital
#   occupation strings, none of which need any of these.  Refusing them
#   means the safety of this call does not rest on the reader knowing
#   where the text ends up.  Parentheses and commas are deliberately
#   NOT in the set: occupation strings such as "2s(2)" use them.
STDIN_METACHARACTERS = frozenset(";|&$`<>\\")

# The letter that names each orbital angular momentum.  The position
#   of a letter in this text is the quantum number l: s is 0, p is 1.
ORBITAL_LETTERS = "spdfghi"

# The three nested orbital lists isotopes.dat holds for every element:
#   minimal, full and extended basis.
BASIS_NAMES = ['MB', 'FB', 'EB']

# Where an optimization step may take its first guess from, and the
#   number of that choice in the menu rwfnestimate prints.
#   'parent' takes the orbitals of another run, the ion without the
#   target electron, and those orbitals are then held fixed.
START_CHOICES = {
    'thomas_fermi': '2',
    'screened_hydrogenic': '3',
    'previous': '1',
    'parent': '1'}

# Which energy levels a step optimizes the orbitals for.
LEVEL_CHOICES = frozenset({'configuration_average', 'lowest_level'})

# Named sequences of optimization steps.  Each entry of a list is the
#   set of fields that differ from the defaults for that step.
#
#   'fixed_ion' is for a recipe with a target orbital.  The orbitals
#   of the ion WITHOUT the target electron come from a run of their
#   own (the "parent") and are held fixed; only the target is varied.
#   This is the cure for a failure found in practice: when the target
#   has the same angular momentum as another partly filled subshell
#   (3s(1) 4s(1), say), varying both lets them mix into each other
#   and the calculation does not settle.  TARGET_PLACEHOLDER stands
#   for the target's orbitals until the target is known; it is not a
#   value a recipe file may hold.  For a recipe without a target the
#   process is the same as 'configuration_average'.
TARGET_PLACEHOLDER = 'target'
PROCESSES = {
    'configuration_average': [{}],
    'lowest_level': [{}, {'levels': 'lowest_level'}],
    'fixed_ion': [{'start': 'parent', 'vary': TARGET_PLACEHOLDER,
                   'spectroscopic': TARGET_PLACEHOLDER}]}

# The accuracy a process asks of Grasp2K when none is given on the
#   command line or in a recipe file.  A process not listed leaves
#   Grasp2K's own choice.  fixed_ion needs a tight one: Grasp2K also
#   ends a step when the total energy stops changing, and with a
#   single diffuse orbital being varied the energy settles within a
#   few cycles, before the orbital has.  The accuracy sets how small
#   that energy change must be, so tightening it buys the one or two
#   further cycles the orbital needs.
PROCESS_ACCURACY = {'fixed_ion': 1.0e-10}

# How the nucleus may be described, and the two conditions under
#   which the rule chooses a point nucleus (see default_nucleus for
#   why): a mass number below the first number, or an atomic number
#   up to the second.
NUCLEUS_CHOICES = ('fermi', 'point')
POINT_NUCLEUS_BELOW_MASS_NUMBER = 4
POINT_NUCLEUS_UP_TO_ATOMIC_NUMBER = 2

# The estimates rwfnestimate can make for an orbital it has no file
#   for.  With start = 'parent' these are tried in turn for the
#   target orbital: a step that does not converge from the first is
#   run again from the second.
GUESS_CHOICES = ['thomas_fermi', 'screened_hydrogenic']

# rmcdhf exits with status zero whether or not it converged.  It did
#   NOT converge when its output holds either of these.
NOT_CONVERGED_MESSAGES = (
    'Maximum iterations in SCF Exceeded',
    'Convergence not obtained')

# rmcdhf prints this when one of its methods for solving an orbital's
#   equation fails.  It then tries another method, and the step can
#   still end converged, so the message alone decides nothing.  The
#   number of times it appears is kept in the record as a sign of how
#   hard the calculation was.
SOLVER_RETRY_MESSAGE = 'Failure; equation for orbital'

# The only program besides Grasp2K that this script starts: git, asked
#   once for the version of the source tree to put in the run record.
GIT_PROGRAM = 'git'


class RecipeFailure(Exception):
    """One recipe could not be carried through.

    Raised wherever the run of a single recipe has to be abandoned: a
    Grasp2K program failed, or something it wrote did not agree with
    what was asked for.  The caller reports the message and goes on to
    the next recipe, so that one ion that cannot be computed does not
    prevent the rest of a survey from running.
    """


class NoConfiguration(Exception):
    """The configuration rule cannot build what was asked for.

    Raised for a charge or a target the rule has no answer to:
    hydrogen at charge 1, or lithium at charge 1 with a target, where
    no electron is left outside the core to move into it.  When the
    request came from expanding "ELEM BASIS" over a list of charges
    the combination is left out and reported; when it came from a
    recipe file the program stops, since there it was asked for by
    name.
    """


def stop_input(message):
    """End the program because of something the user supplied."""
    sys.exit(f"Error: {message}")


# --------------------------------------------------------------------------- #
#                           Script Settings                                    #
# --------------------------------------------------------------------------- #

class ScriptSettings():
    """The instance variables of this object are the user settings that
       control the program. The variable values are pulled from a list
       that is created within a resource control file and that are then
       reconciled with command line parameters."""


    def __init__(self, argv=None):
        """Define default values for the parameters by pulling them
        from the resource control file in the default location:
        $IMAGO_RC/graspElemsrc.py or from the current working directory
        if a local copy of graspElemsrc.py is present.

        ``argv`` is the list of command-line words without the program
        name; None means the words this process was started with."""

        # Read default variables from the resource control file.
        rc_dir = os.getenv('IMAGO_RC')
        if not rc_dir:
            sys.exit("Error: $IMAGO_RC is not set. See instructions.")
        sys.path.insert(1, rc_dir)
        from graspElemsrc import parameters_and_defaults
        default_rc = parameters_and_defaults()

        # Assign values to the settings from the rc defaults file.
        self.assign_rc_defaults(default_rc)

        # Parse the command line.
        args = self.parse_command_line(argv)

        # Reconcile the command line arguments with the rc file.
        self.reconcile(args)


    def assign_rc_defaults(self, default_rc):

        # Execution mode.
        self.batch = default_rc["batch"]

        # Number of recipes placed in each batch job file.
        self.num_cores = default_rc["num_cores"]

        # The radial grid every run states to Grasp2K.
        self.grid = {
            'rnt': float(default_rc["grid_rnt"]),
            'h': float(default_rc["grid_h"]),
            'hp': float(default_rc["grid_hp"]),
            'points': int(default_rc["grid_points"])}

        # Stopping conditions and the sequence of optimization steps.
        self.max_cycles = int(default_rc["max_cycles"])
        self.accuracy = None
        self.inconsistency_limit = float(
            default_rc["inconsistency_limit"])
        self.process = default_rc["process"]


    def parse_command_line(self, argv):

        # Create the parser tool.
        prog_name = "graspElems"

        description_text = """
Run the Grasp2K atomic structure programs (rnucleus, csl, rcsfblock,
rangular, rwfnestimate, rmcdhf, readrwf) and write the orbitals of an
atom or ion on a numerical radial grid.

Element specifications (give them BEFORE any option that takes a
list, such as --charges):
  ELEM BASIS      One element with one basis (e.g. C MB)
  ELEM all        One element with all bases (MB, FB, EB)
  total           All elements with all bases
  total BASIS     All elements with one basis

"ELEM BASIS" stands for several calculations: the neutral atom, and
for every orbital of that basis that the neutral atom leaves empty,
one ion per charge given with --charges in which that orbital holds
an electron. Each calculation runs in <element>/<name>/, where the
name is q<charge>_ground or q<charge>_<orbital>.
"""

        epilog_text = """
Originally written by Patrick Ryan Thomas (prtnpb@mail.umkc.edu)
Please contact Paul Rulis (rulisp@umkc.edu) regarding questions.
Defaults are given in ./graspElemsrc.py or $IMAGO_RC/graspElemsrc.py.
"""

        parser = ap.ArgumentParser(prog = prog_name,
                formatter_class=ap.RawDescriptionHelpFormatter,
                description = description_text,
                epilog = epilog_text)

        # Add arguments to the parser.
        self.add_parser_arguments(parser)

        # Parse the arguments and return the results.
        return parser.parse_args(argv)


    def add_parser_arguments(self, parser):

        # Define the positional arguments (element/basis specifications).
        parser.add_argument('specs', nargs='*', metavar='SPEC',
                            help='Element/basis specifications: '
                                 '"ELEM BASIS", "ELEM all", "total", '
                                 'or "total BASIS"')

        # Define the charges argument.
        parser.add_argument('-q', '--charges', dest='charges',
                            type=int, nargs='+', default=[],
                            metavar='Q',
                            help='Charges of the ions used for the '
                                 'unoccupied orbitals; one run per '
                                 'orbital per charge. Default: none, '
                                 'and the program stops if an '
                                 'unoccupied orbital is requested.')

        # Define the targets argument.
        parser.add_argument('-t', '--targets', dest='targets',
                            nargs='+', default=[], metavar='ORB',
                            help='Orbitals to produce (e.g. 3d 4s), '
                                 'in place of the unoccupied orbitals '
                                 'of the basis. Default: the '
                                 'unoccupied orbitals of the basis.')

        # Define the recipe argument.
        parser.add_argument('--recipe', dest='recipe_files',
                            nargs='+', default=[], metavar='FILE',
                            help='Run these recipe files; give no '
                                 'SPEC with this option. Default: '
                                 'none.')

        # Define the process argument.
        parser.add_argument('--process', dest='process',
                            choices=sorted(PROCESSES),
                            default=self.process,
                            help='Sequence of optimization steps. '
                                 f'Default: {self.process}')

        # Define the max_cycles argument.
        parser.add_argument('--max-cycles', dest='max_cycles',
                            type=int, default=self.max_cycles,
                            metavar='N',
                            help='Largest number of cycles in each '
                                 'optimization step. Default: '
                                 f'{self.max_cycles}')

        # Define the accuracy argument.
        parser.add_argument('--accuracy', dest='accuracy',
                            type=float, default=self.accuracy,
                            metavar='X',
                            help='Largest inconsistency an orbital '
                                 'may have for a step to count as '
                                 'converged. Default: the choice of '
                                 'Grasp2K, the sixth power of the '
                                 'grid step H.')

        # Define the inconsistency_limit argument.
        parser.add_argument('--inconsistency-limit',
                            dest='inconsistency_limit', type=float,
                            default=self.inconsistency_limit,
                            metavar='X',
                            help='A step counts as converged only if '
                                 'no orbital is left with an '
                                 'inconsistency above this; checked '
                                 'by this script after Grasp2K '
                                 'finishes. Default: '
                                 f'{self.inconsistency_limit}')

        # Define the grid argument.
        default_grid = (f"{self.grid['rnt']} {self.grid['h']} "
                        f"{self.grid['hp']} {self.grid['points']}")
        parser.add_argument('--grid', dest='grid', nargs=4,
                            default=None,
                            metavar=('RNT', 'H', 'HP', 'POINTS'),
                            help='Radial grid r(i) = RNT*(exp((i-1)*H)'
                                 '-1), i = 1..POINTS, in Bohr radii. '
                                 f'Default: {default_grid}')

        # Define the summarize argument.
        parser.add_argument('-s', '--summarize', dest='summarize',
                            action='store_true', default=False,
                            help='Print a table of what the selected '
                                 'runs reported and run nothing. '
                                 'Default: False')

        # Define the batch argument.
        parser.add_argument('-b', '--batch', dest='batch',
                            action='store_true', default=self.batch,
                            help='Write job files for a batch system '
                                 'instead of running. '
                                 f'Default: {self.batch}')

        # Define the num_cores argument.
        parser.add_argument('-nc', '--num-cores', dest='num_cores',
                            type=int, default=self.num_cores,
                            help='Number of runs placed in each job '
                                 'file (batch mode only). '
                                 f'Default: {self.num_cores}')


    def reconcile(self, args):
        self.batch = args.batch
        self.summarize = args.summarize
        self.num_cores = args.num_cores
        if self.num_cores < 1:
            stop_input("--num-cores must be 1 or more.")

        self.specs = args.specs
        self.recipe_files = args.recipe_files
        if self.specs and self.recipe_files:
            stop_input("give either SPECs or --recipe, not both.")
        if not self.specs and not self.recipe_files:
            stop_input("nothing to do: give a SPEC or --recipe.")

        self.charges = args.charges
        if any(charge < 0 for charge in self.charges):
            stop_input("a charge given to --charges is negative.")

        # Each target is taken apart and put together again, so what
        #   is kept is a label this script built.
        self.targets = [subshell_label(*parse_subshell(target))
                        for target in args.targets]

        self.process = args.process
        self.max_cycles = args.max_cycles
        self.accuracy = args.accuracy
        self.inconsistency_limit = args.inconsistency_limit

        if args.grid is not None:
            try:
                self.grid = {
                    'rnt': float(args.grid[0]),
                    'h': float(args.grid[1]),
                    'hp': float(args.grid[2]),
                    'points': int(args.grid[3])}
            except ValueError:
                stop_input("--grid takes three numbers and a whole "
                           "number of points.")
        check_grid(self.grid)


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
        cmd.write(f"Cmnd:")
        for argument in sys.argv:
            cmd.write(f" {argument}")
        cmd.write("\n\n")


# --------------------------------------------------------------------------- #
#                         Atom / Element Lists                                 #
# --------------------------------------------------------------------------- #

def getAtomList():
    l=['H','He','Li','Be','B','C','N','O','F','Ne','Na','Mg','Al','Si',
       'P','S','Cl','Ar','K','Ca','Sc','Ti','V','Cr','Mn','Fe','Co','Ni',
       'Cu','Zn','Ga','Ge','As','Se','Br','Kr','Rb','Sr','Y','Zr','Nb',
       'Mo','Tc','Ru','Rh','Pd','Ag','Cd','In','Sn','Sb','Te','I','Xe',
       'Cs','Ba','La','Ce','Pr','Nd','Pm','Sm','Eu','Gd','Tb','Dy','Ho',
       'Er','Tm','Yb','Lu','Hf','Ta','W','Re','Os','Ir','Pt','Au','Hg',
       'Tl','Pb','Bi','Po','At','Rn','Fr','Ra','Ac','Th','Pa','U','Np',
       'Pu','Am','Cm','Bk','Cf','Es','Fm','Md','No','Lr']
    return l


def build_comm_list(specs):
    """Convert the positional specs list into element/basis pairs.

    Accepts the same specification conventions as the original parseInputs:
      ['total']            -> all elements, all bases
      ['total', 'MB']      -> all elements, one basis
      ['C', 'MB']          -> one element, one basis
      ['C', 'all']         -> one element, all bases
      ['F', 'MB', 'H', 'EB'] -> multiple element/basis pairs
    """
    elem_list = getAtomList()
    all_bases = BASIS_NAMES
    tmparr = []

    i = 0
    while i < len(specs):
        token = specs[i]

        if token == 'total':
            # Check if a basis follows.
            if i + 1 < len(specs) and specs[i+1] in all_bases:
                basis = specs[i+1]
                for elem in elem_list:
                    tmparr.extend([elem, basis])
                i += 2
            else:
                for elem in elem_list:
                    for basis in all_bases:
                        tmparr.extend([elem, basis])
                i += 1

        elif token in elem_list:
            if i + 1 >= len(specs):
                sys.exit(f"Error: element '{token}' given without a basis.")
            basis = specs[i+1]
            # Check the basis names a real basis.  The 'total' branch
            #   above already checks this, and without the same check
            #   here a mistyped basis travelled the whole way into the
            #   directory names and the generated job scripts, where
            #   it produced a broken script instead of an error the
            #   user could act on.
            if basis != 'all' and basis not in all_bases:
                sys.exit(f"Error: '{basis}' is not a basis; expected "
                         f"one of {', '.join(all_bases)} or 'all'.")
            if basis == 'all':
                for b in all_bases:
                    tmparr.extend([token, b])
            else:
                tmparr.extend([token, basis])
            i += 2

        else:
            # Skip tokens that are neither 'total' nor an element
            # (e.g. a basis that was already consumed).
            i += 1

    return tmparr


# --------------------------------------------------------------------------- #
#                         Isotope / Element Data                               #
# --------------------------------------------------------------------------- #

def getFileContents(filename):
    f=open(filename,'r')
    content=f.readlines()
    f.close()
    return content


class elemData:

    def __init__(self):
        self.atomSyms=[]
        self.atomNums=[]
        self.coreAtoms=[]
        self.mbValAtoms=[]
        self.fbValAtoms=[]
        self.ebValAtoms=[]
        self.occAtoms=[]
        self.mbNumSubs=[]
        self.fbNumSubs=[]
        self.ebNumSubs=[]
        self.mbERWF=[]
        self.fbERWF=[]
        self.ebERWF=[]
        self.isotopes=[]
        self.atomicMass=[]
        self.spin=[]
        self.magMoment=[]
        self.quadMoment=[]


    def getElemData(self, filename=None):
        """Read the isotope data file into the lists of this object.

        Every list is indexed by atomic number minus one.  ``filename``
        names the file; None means the installed copy,
        $IMAGO_DIR/share/isotopes.dat.  The tests name the tracked
        source copy instead so that they need no installation.

        The NUM_SUBSTITUTIONS and ERWF entries are still read.  They
        describe orbitals reached by moving electrons out of the
        ground configuration, a method this driver does not use, and
        nothing below consults them.
        """
        #Open the isotope data file.
        if filename is None:
            filename = os.getenv('IMAGO_DIR') + "/share/isotopes.dat"
        atomInfo=getFileContents(filename)

        n=0
        for i in range(59,len(atomInfo),18):
            line=(atomInfo[i].strip()).split()
            if line[0]=="ATOM_SYM:":
                n+=1

                self.atomSyms.append(line[1])
                self.atomNums.append((atomInfo[i+1].split())[1])
                self.coreAtoms.append(atomInfo[i+3].strip())
                self.mbValAtoms.append(atomInfo[i+5].strip())
                self.fbValAtoms.append(atomInfo[i+6].strip())
                self.ebValAtoms.append(atomInfo[i+7].strip())

                self.occAtoms.append(atomInfo[i+9].strip())

                line2=(atomInfo[i+11].strip()).split()
                self.mbNumSubs.append(line2[0])
                self.fbNumSubs.append(line2[1])
                self.ebNumSubs.append(line2[2])

                line2=(atomInfo[i+13].strip()).split()
                self.mbERWF.append(line2[0])
                self.fbERWF.append(line2[1])
                self.ebERWF.append(line2[2])

                line2=(atomInfo[i+14].strip()).split()
                self.isotopes.append(line2[0])
                self.atomicMass.append(line2[2])
                if line2[3]=="#":
                    self.spin.append('0')
                else:
                    self.spin.append(line2[3])
                if line2[4]=="#":
                    self.magMoment.append('1')
                else:
                    self.magMoment.append(line2[4])
                if line2[5]=="#":
                    self.quadMoment.append('1')
                else:
                    self.quadMoment.append(line2[5])


    def valence_list(self, basis, atNum):
        """Return the orbital list of one basis as a line of text."""
        if basis == "MB":
            return self.mbValAtoms[atNum-1]
        elif basis == "FB":
            return self.fbValAtoms[atNum-1]
        elif basis == "EB":
            return self.ebValAtoms[atNum-1]
        raise ValueError(f"'{basis}' is not a basis")


# --------------------------------------------------------------------------- #
#                           Subshell Helpers                                   #
# --------------------------------------------------------------------------- #

# A subshell as a recipe's configuration names it: the principal
#   quantum number and one letter, "3p".  This is the non-relativistic
#   form; Grasp2K splits each one into its two j partners itself.
_SUBSHELL_PATTERN = re.compile(rf"(\d+)([{ORBITAL_LETTERS}])")

# One entry of an occupation text: a subshell and, in parentheses, the
#   number of electrons in it, "3p(2)".
_OCCUPATION_PATTERN = re.compile(rf"(\d+)([{ORBITAL_LETTERS}])\((\d+)\)")

# An orbital as Grasp2K names it when asked which orbitals to vary:
#   the subshell, then "-" for the partner with j = l - 1/2, then
#   optionally "*" to mean both partners.
_GRASP_ORBITAL_PATTERN = re.compile(
    rf"(\d+)([{ORBITAL_LETTERS}])(-?)(\*?)")


def parse_subshell(label):
    """Turn a subshell label such as ``3p`` into the pair (n, l).

    n is the principal quantum number and l the orbital angular
    momentum quantum number.  The pair orders subshells the way the
    configuration rule needs: comparing two pairs compares n first and
    l second.
    """
    match = _SUBSHELL_PATTERN.fullmatch(str(label).strip())
    if match is None:
        stop_input(f"'{label}' is not a subshell such as 3p.")
    principal = int(match.group(1))
    angular = ORBITAL_LETTERS.index(match.group(2))
    if principal < angular + 1:
        stop_input(f"'{label}' is not a subshell: l must be less "
                   f"than n.")
    return (principal, angular)


def subshell_label(principal, angular):
    """Build the label of a subshell from its two quantum numbers.

    Labels that go into a file name or to a Grasp2K program are always
    built here from numbers, never passed along from what was read.
    """
    return f"{int(principal)}{ORBITAL_LETTERS[angular]}"


def subshell_capacity(angular):
    """Return how many electrons a subshell of this l can hold."""
    return 2 * (2 * angular + 1)


def parse_occupation(text):
    """Turn an occupation text into a map from (n, l) to electrons.

    The text is what isotopes.dat and a recipe hold: entries such as
    ``3s(2) 3p(2)`` separated by blanks.  An empty text gives an empty
    map.
    """
    occupation = {}
    for token in text.split():
        match = _OCCUPATION_PATTERN.fullmatch(token)
        if match is None:
            stop_input(f"'{token}' is not an occupation such as "
                       f"3p(2).")
        key = parse_subshell(match.group(1) + match.group(2))
        electrons = int(match.group(3))
        if not 1 <= electrons <= subshell_capacity(key[1]):
            stop_input(f"'{token}' holds a number of electrons the "
                       f"subshell cannot have.")
        if key in occupation:
            stop_input(f"the subshell in '{token}' is given twice.")
        occupation[key] = electrons
    return occupation


def format_occupation(occupation):
    """Write an occupation map as text, subshells in order of n, l."""
    return " ".join(
        f"{subshell_label(*key)}({occupation[key]})"
        for key in sorted(occupation))


def rebuild_subshell_list(text):
    """Check a blank-separated list of subshells and write it again."""
    return " ".join(subshell_label(*parse_subshell(token))
                    for token in text.split())


def validate_grasp_orbital(label):
    """Check an orbital label meant for rmcdhf and return a rebuilt one.

    The text returned is assembled from the parts the pattern matched,
    so what reaches Grasp2K is something this function constructed.
    """
    match = _GRASP_ORBITAL_PATTERN.fullmatch(str(label).strip())
    if match is None:
        stop_input(f"'{label}' is not an orbital such as 4s, 3p- or "
                   f"3p*.")
    return (f"{int(match.group(1))}{match.group(2)}"
            f"{match.group(3)}{match.group(4)}")


# --------------------------------------------------------------------------- #
#                        The Configuration Rule                                #
# --------------------------------------------------------------------------- #

def derive_configuration(element, core_text, ground_occupation_text,
                         charge, target):
    """Work out the electron configuration of an ion by rule.

    Returns three texts: the closed inner ("core") subshells, the
    remaining ("peel") subshells, and the number of electrons in each
    peel subshell.

    The rule:
      1. Start from the neutral ground state: ``core_text`` and
         ``ground_occupation_text`` as isotopes.dat gives them.
      2. Remove one electron for each unit of ``charge``, each time
         from the OUTERMOST occupied peel subshell.  Outermost means
         the largest n, and among equals the largest l -- so iron
         loses 4s before 3d and silicon loses 3p before 3s.
      3. If a ``target`` orbital is named and holds no electron, move
         one electron into it from the outermost occupied subshell.
      4. Drop subshells left empty.
      5. If the peel is now empty, or all that is left in it is one
         s subshell, list the outermost core subshell in the peel
         as well, full.  This changes nothing about the atom: core
         and peel are only two lists.  It is done because Grasp2K's
         csl program needs a peel and crashes when the peel holds a
         single s subshell and nothing else.

    Every orbital of the resulting configuration holds at least one
    electron.  That is the point: Grasp2K then returns for each of
    them the shape an electron in that orbital really has, which is
    what a basis function should resemble.

    The rule is a default.  For an ion whose true configuration
    differs, the configuration is stated in a recipe file instead.

    Raises NoConfiguration when the charge or the target cannot be
    accommodated: more charge than there are electrons outside the
    core, a target with no electron left to move into it, or a target
    that is a core subshell.
    """
    occupation = parse_occupation(ground_occupation_text)
    core = [parse_subshell(token) for token in core_text.split()]

    # Step 2: ionize, one electron at a time.
    for _ in range(charge):
        occupied = [key for key in occupation if occupation[key] > 0]
        if not occupied:
            raise NoConfiguration(
                f"{element} has fewer than {charge} electrons "
                f"outside the core '{core_text}'; state the "
                f"configuration in a recipe file.")
        occupation[max(occupied)] -= 1

    if target is not None and sum(occupation.values()) < 1:
        raise NoConfiguration(
            f"{element} at charge {charge} leaves no electron to "
            f"move into {target}; state the configuration in a "
            f"recipe file.")

    # Step 3: put one electron in the target if it has none.
    if target is not None:
        target_key = parse_subshell(target)
        if target_key in core:
            raise NoConfiguration(
                f"the target {target} is a core subshell of "
                f"{element}.")
        if occupation.get(target_key, 0) == 0:
            donors = [key for key in occupation
                      if occupation[key] > 0 and key != target_key]
            occupation[max(donors)] -= 1
            occupation[target_key] = 1

    # Step 4: forget the emptied subshells.
    occupation = {key: electrons
                  for key, electrons in occupation.items()
                  if electrons > 0}

    # Step 5: csl needs a peel, and crashes on a peel that is one s
    #   subshell.  In either case list the outermost core subshell
    #   in the peel as well.  An empty peel arises for an ion that is
    #   all closed shells, such as Si at charge 4.
    lone_s_subshell = (len(occupation) == 1
                       and next(iter(occupation))[1] == 0)
    if core and (not occupation or lone_s_subshell):
        moved = max(core)
        core.remove(moved)
        occupation[moved] = subshell_capacity(moved[1])

    core_rebuilt = " ".join(subshell_label(*key) for key in core)
    peel_text = " ".join(subshell_label(*key)
                         for key in sorted(occupation))
    return core_rebuilt, peel_text, format_occupation(occupation)


# --------------------------------------------------------------------------- #
#                               The Recipe                                     #
# --------------------------------------------------------------------------- #

@dataclass
class Stage:
    """One optimization step: rwfnestimate followed by rmcdhf.

    start          where the first guess for the orbitals comes from:
                   'thomas_fermi', 'screened_hydrogenic', or
                   'previous' (the result of the step before).
    levels         which energy levels the orbitals are optimized
                   for: 'configuration_average' (every level, each
                   weighted by 2J+1) or 'lowest_level'.
    vary           the orbitals the step may change: 'all' or a list
                   of Grasp2K orbital labels.  The others keep the
                   shape the first guess gave them.
    spectroscopic  the orbitals required to have the number of radial
                   nodes their label implies: 'all', 'none' or a list.
    max_cycles     the step ends after this many cycles even if it has
                   not converged.
    accuracy       the largest inconsistency an orbital may have for
                   the step to count as converged; None leaves
                   Grasp2K's own choice, the sixth power of the grid
                   step.
    inconsistency_limit
                   this script's own test, made after Grasp2K has
                   finished: the step counts as converged only if no
                   orbital is left with an inconsistency above this.
                   Grasp2K also ends a step when the energy stops
                   changing, whatever state the orbitals are in, and
                   this is what catches such a step.
    guess          only with start = 'parent': the estimates to use
                   for the orbitals the parent does not hold (the
                   target), a list drawn from GUESS_CHOICES.  The
                   step is run from the first; if it does not
                   converge it is run again from the next.  None for
                   every other start.
    """
    start: str
    levels: str
    vary: object
    spectroscopic: object
    max_cycles: int
    accuracy: object = None
    inconsistency_limit: float = 1.0e-4
    guess: object = None


@dataclass
class Recipe:
    """The complete statement of how one Grasp2K calculation is done.

    name        names the run directory, <element>/<name>/.
    element     element symbol.
    charge      charge of the ion (0 for the neutral atom).
    target      the orbital the run exists to produce, or None.
    core        closed inner subshells, as text ("1s 2s 2p").
    peel        the remaining subshells, as text.
    occupation  electrons in each peel subshell ("3s(2) 4s(1)").
    grid        the radial grid: rnt, h, hp, points.
    stages      the optimization steps, in order.
    nucleus     how the nucleus is described: 'fermi' (a charge
                spread over a finite size) or 'point'.
    parent     the name of another recipe of the same element whose
                orbitals this run takes over and holds fixed, or
                None.  The parent is the ion without the target
                electron.
    """
    name: str
    element: str
    charge: int
    target: object
    core: str
    peel: str
    occupation: str
    grid: dict
    stages: list = field(default_factory=list)
    parent: object = None
    nucleus: str = 'fermi'


def check_grid(grid):
    """Stop unless the four grid numbers can describe a grid."""
    if not (grid['rnt'] > 0 and grid['h'] > 0 and grid['hp'] >= 0
            and grid['points'] >= 2):
        stop_input("the radial grid needs RNT > 0, H > 0, HP >= 0 and "
                   "at least 2 points.")


def _orbital_choice(value, field_name, allow_none):
    """Check a stage's 'vary' or 'spectroscopic' value."""
    if value == 'all' or (allow_none and value == 'none'):
        return value
    if isinstance(value, list) and value:
        return [validate_grasp_orbital(label) for label in value]
    choices = "'all', 'none'" if allow_none else "'all'"
    stop_input(f"a step's {field_name} must be {choices} or a "
               f"non-empty list of orbitals.")


def target_partners(target):
    """Return the Grasp2K orbitals a target subshell consists of.

    Grasp2K splits a subshell with l > 0 into two orbitals that differ
    in the total angular momentum j: ``4p-`` (j = l - 1/2) and ``4p``
    (j = l + 1/2).  An s subshell has only one.
    """
    principal, angular = parse_subshell(target)
    label = subshell_label(principal, angular)
    if angular == 0:
        return [label]
    return [label + "-", label]


def build_stages(stage_inputs, settings, has_parent=False):
    """Fill in and check a list of optimization steps.

    ``stage_inputs`` is a list of maps, each holding only the fields
    that were stated.  The result is a list of complete Stage objects.
    ``settings`` supplies the defaults for the cycle limit and the
    inconsistency limit.
    """
    known_fields = {'start', 'levels', 'vary', 'spectroscopic',
                    'max_cycles', 'accuracy', 'inconsistency_limit',
                    'guess'}
    if not stage_inputs:
        stop_input("a recipe needs at least one optimization step.")

    stages = []
    for index, given in enumerate(stage_inputs):
        unknown = sorted(set(given) - known_fields)
        if unknown:
            stop_input(f"unknown field in a step: {unknown[0]}.")

        start = given.get(
            'start', 'thomas_fermi' if index == 0 else 'previous')
        if start not in START_CHOICES:
            stop_input(f"a step's start must be one of "
                       f"{', '.join(sorted(START_CHOICES))}.")
        if start == 'previous' and index == 0:
            stop_input("the first step has no previous step to start "
                       "from.")
        if start == 'parent' and (index != 0 or not has_parent):
            stop_input("start = parent needs a first step and a "
                       "recipe that names a parent.")

        guess = None
        if start == 'parent':
            given_guess = given.get('guess', GUESS_CHOICES)
            if (not isinstance(given_guess, list) or not given_guess
                    or len(set(given_guess)) != len(given_guess)
                    or any(choice not in GUESS_CHOICES
                           for choice in given_guess)):
                stop_input(
                    f"a step's guess must be a list, without "
                    f"repeats, drawn from "
                    f"{', '.join(GUESS_CHOICES)}.")
            # Rebuilt from the constants, in the order given.
            guess = [GUESS_CHOICES[GUESS_CHOICES.index(choice)]
                     for choice in given_guess]
        elif 'guess' in given:
            stop_input("a step's guess is allowed only with "
                       "start = parent.")

        levels = given.get('levels', 'configuration_average')
        if levels not in LEVEL_CHOICES:
            stop_input(f"a step's levels must be one of "
                       f"{', '.join(sorted(LEVEL_CHOICES))}.")
        if levels == 'lowest_level' and index == 0:
            stop_input("lowest_level needs an earlier step to find "
                       "the level.")

        max_cycles = int(given.get('max_cycles', settings.max_cycles))
        if max_cycles < 1:
            stop_input("a step's max_cycles must be 1 or more.")

        inconsistency_limit = float(given.get(
            'inconsistency_limit', settings.inconsistency_limit))
        if not inconsistency_limit > 0:
            stop_input("a step's inconsistency_limit must be "
                       "positive.")

        accuracy = given.get('accuracy')
        if accuracy is not None:
            accuracy = float(accuracy)
            if not accuracy > 0:
                stop_input("a step's accuracy must be positive.")

        stages.append(Stage(
            start=start, levels=levels,
            vary=_orbital_choice(given.get('vary', 'all'),
                                 'vary', False),
            spectroscopic=_orbital_choice(
                given.get('spectroscopic', 'all'),
                'spectroscopic', True),
            max_cycles=max_cycles, accuracy=accuracy,
            inconsistency_limit=inconsistency_limit, guess=guess))
    return stages


def named_process_inputs(process, settings, target=None):
    """Return the step inputs of a named process.

    The cycle limit, the accuracy and the inconsistency limit asked
    for on the command line or in the resource file are laid over
    every step of the process.  ``target`` is the recipe's target
    orbital: the 'fixed_ion' process varies that orbital alone, and
    for a recipe with no target it is the plain single step.
    """
    max_cycles, accuracy = settings.max_cycles, settings.accuracy
    if process not in PROCESSES:
        stop_input(f"'{process}' is not a process; expected one of "
                   f"{', '.join(sorted(PROCESSES))}.")
    # The process's own accuracy applies to every recipe built under
    #   it -- under fixed_ion that includes the ions run without a
    #   target, whose orbitals the other runs hold fixed.
    if accuracy is None:
        accuracy = PROCESS_ACCURACY.get(process)
    if process == 'fixed_ion' and target is None:
        process = 'configuration_average'
    stage_inputs = []
    for differences in PROCESSES[process]:
        given = dict(differences)
        for key in ('vary', 'spectroscopic'):
            if given.get(key) == TARGET_PLACEHOLDER:
                given[key] = target_partners(target)
        given['max_cycles'] = max_cycles
        given['inconsistency_limit'] = settings.inconsistency_limit
        if accuracy is not None:
            given['accuracy'] = accuracy
        stage_inputs.append(given)
    return stage_inputs


def default_recipe_name(charge, target):
    """Build a run-directory name from the charge and the target."""
    if target is None:
        return f"q{int(charge)}_ground"
    return f"q{int(charge)}_{subshell_label(*parse_subshell(target))}"


def mass_number(element, element_table):
    """Return the mass number of the element's isotope.

    isotopes.dat names the isotope by mass number and symbol, "28Si".
    """
    atomic_number = _ed.get_element_z(element)
    digits = element_table.isotopes[atomic_number-1].replace(
        element, '')
    if not digits.isdigit():
        stop_input(f"the isotope of {element} in isotopes.dat has no "
                   f"mass number.")
    return int(digits)


def default_nucleus(element, element_table):
    """Choose how the nucleus of an element is described.

    Grasp2K's rnucleus spreads the nuclear charge as a Fermi
    distribution with a skin thickness of 2.3 fm and a root-mean-
    square radius of 0.836 A^(1/3) + 0.570 fm, A being the mass
    number.  A Fermi distribution with that skin cannot have a radius
    below 1.81 fm, and the formula gives less than that for A below
    4.  rnucleus then writes a meaningless size without complaint and
    the atom has no bound orbital.  For those nuclei -- hydrogen,
    here -- a point nucleus is used; the size of the proton changes
    hydrogen's energies only in the tenth decimal place.

    Helium gets a point nucleus too, for a different reason.  For an
    atom with ONE electron and a finite nucleus, rmcdhf finds the
    right energy but never brings the orbital to consistency: it
    stays near 1e-3 where every other run reaches 1e-6 (seen for He
    at charge 1, Li at charge 2 and C at charge 5), while with a
    point nucleus it reaches 1e-9 at once.  The rule builds
    one-electron atoms only for hydrogen and helium, and helium's
    is the parent of every unoccupied helium orbital.  The whole
    element is given the one description so that a parent and the
    runs that use it agree.
    """
    if (mass_number(element, element_table)
            < POINT_NUCLEUS_BELOW_MASS_NUMBER
            or _ed.get_element_z(element)
            <= POINT_NUCLEUS_UP_TO_ATOMIC_NUMBER):
        return 'point'
    return 'fermi'


def electron_map(core_text, occupation_text):
    """Return every electron of a configuration: (n, l) -> count.

    Core subshells are full; the peel subshells hold what the
    occupation text says.  Two configurations that divide the same
    electrons differently between core and peel give the same map.
    """
    electrons = {}
    for token in core_text.split():
        key = parse_subshell(token)
        electrons[key] = subshell_capacity(key[1])
    electrons.update(parse_occupation(occupation_text))
    return electrons


def holds_one_electron(core_text, occupation_text):
    """Say whether a configuration has exactly one electron in all.

    Such an atom has no other orbital to hold fixed, so the fixed_ion
    process treats it as a plain single step with no parent.
    """
    return sum(electron_map(core_text,
                            occupation_text).values()) == 1


def is_lone_s_electron(recipe):
    """Say whether the atom is one electron in one s subshell.

    This is the one configuration Grasp2K's csl program cannot list
    (it crashes), so the driver writes the list itself.
    """
    occupation = parse_occupation(recipe.occupation)
    if recipe.core.split() or len(occupation) != 1:
        return False
    (key, electrons), = occupation.items()
    return key[1] == 0 and electrons == 1


def make_recipe(element, charge, target, element_table, settings):
    """Build the recipe for an element, charge and target by rule.

    Raises NoConfiguration when the rule cannot build it.
    """
    atomic_number = _ed.get_element_z(element)
    core_text = element_table.coreAtoms[atomic_number-1]
    ground_text = element_table.occAtoms[atomic_number-1]
    core, peel, occupation = derive_configuration(
        element, core_text, ground_text, charge, target)

    # An atom with a single electron has nothing to hold fixed; under
    #   fixed_ion it gets the plain step, as a recipe with no target
    #   does.
    process_target = target
    if holds_one_electron(core, occupation):
        process_target = None

    # With the fixed_ion process a target's run holds fixed the
    #   orbitals of the ion that is left when the target electron is
    #   taken away.  The rule moves that electron out of the
    #   outermost occupied subshell -- the same subshell the next
    #   unit of charge removes one from -- so that ion is this
    #   element at one more unit of charge with no target.
    parent = None
    if settings.process == 'fixed_ion' and process_target is not None:
        _, _, before_text = derive_configuration(
            element, core_text, ground_text, charge, None)
        if parse_subshell(target) in parse_occupation(before_text):
            raise NoConfiguration(
                f"{target} is occupied in {element} at charge "
                f"{charge}; fixed_ion has no parent for it.")
        parent = default_recipe_name(charge + 1, None)

    return Recipe(
        name=default_recipe_name(charge, target), element=element,
        charge=charge, target=target, core=core, peel=peel,
        occupation=occupation, grid=dict(settings.grid),
        stages=build_stages(
            named_process_inputs(settings.process, settings,
                                 process_target),
            settings, has_parent=parent is not None),
        parent=parent,
        nucleus=default_nucleus(element, element_table))


_RECIPE_NAME_PATTERN = re.compile(r"[A-Za-z0-9_.-]+")


def read_recipe_file(path, element_table, settings):
    """Read a recipe from a TOML file.

    The file holds a table ``[recipe]`` with the fields of the Recipe
    class.  Only ``element`` is required.  ``core``, ``peel`` and
    ``occupation`` are given together or not at all: given, they are
    the configuration; absent, the configuration follows from the
    charge and the target by the rule of derive_configuration.  A
    table ``[recipe.grid]`` and a list ``[[recipe.stage]]`` are
    optional, with defaults from the resource file.

    The file is data.  It is read with tomllib, which cannot express a
    call, and every value is checked and rebuilt before use.
    """
    try:
        with open(path, 'rb') as recipe_file:
            data = tomllib.load(recipe_file)
    except (OSError, tomllib.TOMLDecodeError) as problem:
        stop_input(f"cannot read the recipe {path}: {problem}")

    table = data.get('recipe')
    if not isinstance(table, dict) or set(data) != {'recipe'}:
        stop_input(f"{path} must hold one table, [recipe].")
    known_fields = {'name', 'element', 'charge', 'target', 'core',
                    'peel', 'occupation', 'grid', 'stage', 'process',
                    'parent', 'nucleus'}
    unknown = sorted(set(table) - known_fields)
    if unknown:
        stop_input(f"unknown field in {path}: {unknown[0]}.")

    # Take the element from the list of elements, not from the file.
    elements = getAtomList()
    if table.get('element') not in elements:
        stop_input(f"{path} does not name a known element.")
    element = elements[elements.index(table['element'])]

    charge = int(table.get('charge', 0))
    if charge < 0:
        stop_input(f"the charge in {path} is negative.")

    target = table.get('target')
    if target is not None:
        target = subshell_label(*parse_subshell(target))

    stated = [key for key in ('core', 'peel', 'occupation')
              if key in table]
    if len(stated) == 3:
        core = rebuild_subshell_list(str(table['core']))
        peel = rebuild_subshell_list(str(table['peel']))
        occupation_map = parse_occupation(str(table['occupation']))
        peel_keys = [parse_subshell(token) for token in peel.split()]
        core_keys = [parse_subshell(token) for token in core.split()]
        if any(key not in peel_keys for key in occupation_map):
            stop_input(f"{path}: an occupied subshell is missing "
                       f"from peel.")
        if any(key in core_keys for key in peel_keys):
            stop_input(f"{path}: a subshell is in both core and "
                       f"peel.")
        occupation = format_occupation(occupation_map)
    elif not stated:
        atomic_number = _ed.get_element_z(element)
        try:
            core, peel, occupation = derive_configuration(
                element, element_table.coreAtoms[atomic_number-1],
                element_table.occAtoms[atomic_number-1], charge,
                target)
        except NoConfiguration as problem:
            stop_input(f"{path}: {problem}")
    else:
        stop_input(f"{path}: give core, peel and occupation "
                   f"together or not at all.")

    if 'name' in table:
        match = _RECIPE_NAME_PATTERN.fullmatch(str(table['name']))
        if match is None or match.group(0) in ('.', '..'):
            stop_input(f"the name in {path} may hold only letters, "
                       f"digits, '_', '-' and '.'.")
        name = match.group(0)
    else:
        name = default_recipe_name(charge, target)

    grid = dict(settings.grid)
    grid_table = table.get('grid', {})
    unknown = sorted(set(grid_table) - set(grid))
    if unknown:
        stop_input(f"unknown grid field in {path}: {unknown[0]}.")
    for key in ('rnt', 'h', 'hp'):
        if key in grid_table:
            grid[key] = float(grid_table[key])
    if 'points' in grid_table:
        grid['points'] = int(grid_table['points'])
    check_grid(grid)

    if 'stage' in table:
        stage_inputs = table['stage']
        if not isinstance(stage_inputs, list):
            stop_input(f"{path}: steps are written as "
                       f"[[recipe.stage]].")
        process = None
    else:
        process = table.get('process', settings.process)
        # An atom with a single electron has nothing to hold fixed.
        if holds_one_electron(core, occupation):
            process_target = None
        else:
            process_target = target
        stage_inputs = named_process_inputs(process, settings,
                                            process_target)

    nucleus = table.get('nucleus',
                        default_nucleus(element, element_table))
    if nucleus not in NUCLEUS_CHOICES:
        stop_input(f"the nucleus in {path} must be one of "
                   f"{', '.join(NUCLEUS_CHOICES)}.")
    nucleus = NUCLEUS_CHOICES[NUCLEUS_CHOICES.index(nucleus)]

    # The parent: named in the file, or, for the fixed_ion process
    #   with a target, this element at one more unit of charge.
    parent = None
    if 'parent' in table:
        match = _RECIPE_NAME_PATTERN.fullmatch(str(table['parent']))
        if match is None or match.group(0) in ('.', '..'):
            stop_input(f"the parent in {path} may hold only letters, "
                       f"digits, '_', '-' and '.'.")
        parent = match.group(0)
    elif process == 'fixed_ion' and process_target is not None:
        parent = default_recipe_name(charge + 1, None)
    stages = build_stages(stage_inputs, settings,
                          has_parent=parent is not None)

    return Recipe(name=name, element=element, charge=charge,
                  target=target, core=core, peel=peel,
                  occupation=occupation, grid=grid, stages=stages,
                  parent=parent, nucleus=nucleus)


def toml_text(value):
    """Write a Python text as a TOML basic string."""
    escaped = str(value).replace('\\', '\\\\').replace('"', '\\"')
    return f'"{escaped}"'


def toml_value(value):
    """Write one value the way TOML spells it."""
    if isinstance(value, bool):
        return 'true' if value else 'false'
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, list):
        return '[' + ', '.join(toml_value(item) for item in value) + ']'
    return toml_text(value)


def recipe_lines(recipe):
    """Return the lines of a recipe in the layout a recipe file has."""
    lines = ['[recipe]',
             f'name = {toml_value(recipe.name)}',
             f'element = {toml_value(recipe.element)}',
             f'charge = {toml_value(recipe.charge)}']
    if recipe.target is not None:
        lines.append(f'target = {toml_value(recipe.target)}')
    if recipe.parent is not None:
        lines.append(f'parent = {toml_value(recipe.parent)}')
    lines += [f'nucleus = {toml_value(recipe.nucleus)}',
              f'core = {toml_value(recipe.core)}',
              f'peel = {toml_value(recipe.peel)}',
              f'occupation = {toml_value(recipe.occupation)}',
              '',
              '[recipe.grid]',
              f'rnt = {toml_value(recipe.grid["rnt"])}',
              f'h = {toml_value(recipe.grid["h"])}',
              f'hp = {toml_value(recipe.grid["hp"])}',
              f'points = {toml_value(recipe.grid["points"])}']
    for stage in recipe.stages:
        lines += ['',
                  '[[recipe.stage]]',
                  f'start = {toml_value(stage.start)}',
                  f'levels = {toml_value(stage.levels)}',
                  f'vary = {toml_value(stage.vary)}',
                  f'spectroscopic = {toml_value(stage.spectroscopic)}',
                  f'max_cycles = {toml_value(stage.max_cycles)}',
                  'inconsistency_limit = '
                  f'{toml_value(stage.inconsistency_limit)}']
        if stage.accuracy is not None:
            lines.append(f'accuracy = {toml_value(stage.accuracy)}')
        if stage.guess is not None:
            lines.append(f'guess = {toml_value(stage.guess)}')
    return lines


def write_recipe_file(recipe, path):
    """Write a recipe, every field filled in, as a recipe file.

    The file can be given back to this script with --recipe, which
    repeats the run it describes.
    """
    with open(path, 'w', newline="\n") as recipe_file:
        recipe_file.write("# Written by graspElems.py. Running this "
                          "file with\n#   graspElems.py --recipe "
                          "<this file>\n# repeats the calculation.\n")
        recipe_file.write("\n".join(recipe_lines(recipe)) + "\n")


# --------------------------------------------------------------------------- #
#                  From the Command Line to a List of Recipes                  #
# --------------------------------------------------------------------------- #

def expand_specs(specs, charges, targets, element_table, settings):
    """Turn element/basis specifications into a list of recipes.

    Each (element, basis) pair gives one recipe for the neutral atom
    and, for every orbital wanted that the neutral atom leaves empty,
    one recipe per charge.  The orbitals wanted are ``targets`` if any
    were given, and otherwise the orbitals the basis lists in
    isotopes.dat.  The same (element, charge, target) is produced only
    once however many specifications lead to it.

    Not every element allows every charge: hydrogen has one electron
    to give, and lithium at charge 1 has none left outside its core to
    move into a target.  Such a combination is left out rather than
    ending the program, so that one list of charges can be applied to
    many elements.  Returns the recipes and the list of what was left
    out, each entry an (element, charge, target, reason).
    """
    pairs = build_comm_list(specs)
    recipes = []
    skipped = []
    outcome = {}

    def add(element, charge, target):
        """Add one recipe; return False if it had to be left out."""
        key = (element, charge, target)
        if key in outcome:
            return outcome[key]
        try:
            recipe = make_recipe(element, charge, target,
                                 element_table, settings)
            # A run that holds an ion's orbitals fixed needs that ion
            #   to have been run first, so the ion goes in the list
            #   ahead of it.
            if recipe.parent is not None and not add(
                    element, charge + 1, None):
                raise NoConfiguration(
                    f"its parent, {element} at charge {charge + 1}, "
                    f"cannot be built.")
        except NoConfiguration as problem:
            skipped.append((element, charge, target, str(problem)))
            outcome[key] = False
            return False
        recipes.append(recipe)
        outcome[key] = True
        return True

    for index in range(0, len(pairs), 2):
        element, basis = pairs[index], pairs[index+1]
        atomic_number = _ed.get_element_z(element)
        add(element, 0, None)

        ground = parse_occupation(
            element_table.occAtoms[atomic_number-1])
        if targets:
            listed = targets
        else:
            listed = element_table.valence_list(
                basis, atomic_number).split()
        wanted = [subshell_label(*parse_subshell(orbital))
                  for orbital in listed
                  if parse_subshell(orbital) not in ground]

        if wanted and not charges:
            stop_input(
                f"{element} {basis} has unoccupied orbitals "
                f"({' '.join(wanted)}) and no charge was given; use "
                f"--charges.")
        for target in wanted:
            for charge in charges:
                add(element, charge, target)
    return recipes, skipped


# --------------------------------------------------------------------------- #
#                       Grasp2K Execution Helpers                              #
# --------------------------------------------------------------------------- #

def make_executable(path):
    """Give a generated script its execute bits, as ``chmod +x`` does.

    The run scripts this module writes are launched by the batch job
    files, so they need to be executable.  The mode is changed through
    ``os.chmod`` rather than by handing a ``chmod`` command line to a
    shell: the file name goes to the system call as data, so it needs
    no quoting and there is no shell to misread it whatever the name
    turns out to be.

    The existing mode is read first and the execute bits are added to
    it, so the file keeps whatever read and write permissions it was
    created with -- the same additive behaviour ``chmod +x`` has, as
    opposed to assigning a fixed mode.
    """

    current_mode = os.stat(path).st_mode
    os.chmod(path, current_mode
             | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def grasp_bin_directory():
    """Return the directory that holds the Grasp2K programs."""
    grasp_bin = os.environ.get('GRASP_BIN')
    if grasp_bin is None:
        grasp_dir = os.environ.get('GRASP_DIR')
        if grasp_dir is None:
            sys.exit("ERROR: neither GRASP_BIN nor GRASP_DIR is set, "
                     "so the Grasp2K programs cannot be located.")
        grasp_bin = os.path.join(grasp_dir, 'bin')
    return grasp_bin


def run_grasp(program, stdin_text, cwd, tag=""):
    """Run a Grasp2K program, feeding it ``stdin_text`` on its stdin.

    The program is named by ``program`` and must be one of
    :data:`GRASP_PROGRAMS`; it is looked up in the Grasp2K binary
    directory given by ``$GRASP_BIN``, or ``$GRASP_DIR/bin``.

    ``stdin_text`` is the script of answers the Grasp2K program's own
    interactive prompts expect.  It is written to a file beside the
    run's other files, and that file is opened and handed to the child
    as its standard input -- the way these programs are ordinarily
    driven from a shell, as ``rmcdhf < answers``.  The answers are
    therefore data read by the child once it is already running, and at
    no point a word of any command line.  The command itself is the
    single-element argv list ``[exe]`` and is run with ``shell=False``,
    so no shell ever parses any of it and shell metacharacters in the
    answer script carry no special meaning.

    Keeping the answers in a file has a practical benefit beyond that:
    when a Grasp2K program fails, the exact script it was fed is still
    on disk in the working directory, which is the first thing anyone
    diagnosing the failure will want to see.

    Everything the program prints, on both of its output streams, goes
    to a file beside the answers.  Grasp2K reports how its
    self-consistent-field cycles went only there, and its exit status
    is zero whether or not they converged, so the file is the record
    of how well the calculation performed.

    ``tag`` tells apart the files of a program that runs more than
    once in a directory: with tag "2" they are ``rmcdhf.2.answers``
    and ``rmcdhf.2.out``.  The path of the output file is returned.
    """

    if program not in GRASP_PROGRAMS:
        raise ValueError(
            f"run_grasp: {program!r} is not a known Grasp2K program; "
            f"expected one of {', '.join(sorted(GRASP_PROGRAMS))}.")

    found = sorted(set(stdin_text) & STDIN_METACHARACTERS)
    if found:
        raise ValueError(
            f"run_grasp: the answer script for {program} contains "
            f"{' '.join(found)}, which no Grasp2K prompt expects; "
            f"refusing to run it.")

    exe = os.path.join(grasp_bin_directory(), program)

    # The tag is a step number.  It is rebuilt from its integer value
    #   so that the file names below hold nothing but digits from it.
    stem = program if tag == "" else f"{program}.{int(tag)}"

    # Write the answers out first so that the call which starts the
    #   process takes no argument built from them: its arguments are
    #   the checked program path and an open file, and the text itself
    #   reaches the child only through the file descriptor it reads
    #   (dev/campaigns/security.md, SEC-006).  The newline is pinned so the
    #   file holds exactly the script that was assembled above.
    answer_path = os.path.join(cwd, f"{stem}.answers")
    with open(answer_path, 'w', newline="\n") as answer_file:
        answer_file.write(stdin_text)

    output_path = os.path.join(cwd, f"{stem}.out")

    print(f"  Running {program}...", flush=True)
    # shell=False is the default; it is written out because this call
    #   is the reason the answer script needs no quoting, and a reader
    #   checking that should not have to recall the default.
    with open(answer_path, 'r') as answer_file, \
         open(output_path, 'w') as output_file:
        result = subprocess.run(
            [exe],
            stdin=answer_file, stdout=output_file,
            stderr=subprocess.STDOUT, cwd=cwd, shell=False
        )
    if result.returncode != 0:
        with open(output_path, 'r', errors='replace') as output_file:
            last_lines = output_file.readlines()[-20:]
        raise RecipeFailure(
            f"{program} failed in {cwd}; the end of {stem}.out is:\n"
            + "".join(last_lines))
    return output_path


def source_version():
    """Return a short description of the version of this script.

    Asks git about the directory this file is in.  The answer goes in
    the run record so that a result can be matched to the code that
    produced it.  Any failure -- no git, not a repository -- gives the
    text "unknown" rather than stopping a calculation over a label.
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


# --------------------------------------------------------------------------- #
#                      Reading What Grasp2K Wrote                              #
# --------------------------------------------------------------------------- #

def fortran_number(text):
    """Read a number Fortran wrote, which may use D for the exponent."""
    return float(text.replace('D', 'E').replace('d', 'e'))


def read_groups(rcsf_path):
    """Read the groups of states from a sorted state list.

    Grasp2K describes an atom by a list of states of the electron
    configuration, and handles them in groups ("blocks") that share a
    total angular momentum J and a parity.  rcsfblock writes the list
    with the groups separated by a line holding only ``*``.  Each
    state takes three lines, and the third ends in the J and parity of
    the state, such as ``1-`` or ``3/2+``.

    Returns a list of (label, number of states) in file order, which
    is the order in which rmcdhf asks about the groups.
    """
    with open(rcsf_path) as rcsf_file:
        lines = rcsf_file.read().splitlines()

    # The middle line of a state is empty when all its subshells are
    #   full, so empty lines inside the list count.  Only empty lines
    #   after the last state are set aside.
    while lines and not lines[-1].strip():
        lines.pop()

    try:
        first_state_line = next(
            index for index, line in enumerate(lines)
            if line.strip() == "CSF(s):") + 1
    except StopIteration:
        raise RecipeFailure(f"{rcsf_path} has no 'CSF(s):' line.")

    groups = []
    lines_in_group = 0
    label = None

    def close_group():
        if lines_in_group == 0 or lines_in_group % 3 != 0:
            raise RecipeFailure(
                f"{rcsf_path}: a group of states does not hold a "
                f"whole number of three-line entries.")
        groups.append((label, lines_in_group // 3))

    for line in lines[first_state_line:]:
        if line.strip() == "*":
            close_group()
            lines_in_group = 0
            label = None
            continue
        lines_in_group += 1
        if lines_in_group % 3 == 0:
            label = line.split()[-1]
    close_group()
    return groups


def read_printed_groups(output_text):
    """Read the groups rmcdhf says it loaded.

    rmcdhf prints ``There are N blocks (block J/Parity NCF):`` and
    then, for each group, its index, its label and its number of
    states.  Comparing this list with the one read_groups returned
    confirms that the answers sent to rmcdhf lined up with the groups
    it actually had.
    """
    lines = output_text.splitlines()
    try:
        heading = next(
            index for index, line in enumerate(lines)
            if "blocks" in line and "J/Parity" in line)
    except StopIteration:
        raise RecipeFailure("rmcdhf did not print its list of groups.")

    tokens = []
    for line in lines[heading+1:]:
        if line.strip().startswith("Enter ASF"):
            break
        tokens.extend(line.split())
    if len(tokens) % 3 != 0:
        raise RecipeFailure("rmcdhf's list of groups could not be "
                            "read.")
    return [(tokens[index+1], int(tokens[index+2]))
            for index in range(0, len(tokens), 3)]


def set_grid(isodata_path, grid):
    """Write the radial grid into the file rnucleus produced.

    The last eight lines of ``isodata`` are four labels (RNT:, H:,
    HP:, NNNP:), each followed by its value, and every later Grasp2K
    program takes its grid from them.  This replaces the four values.

    The grid is set here and not through rnucleus's own questions
    because rnucleus refuses a number of points unless it is strictly
    greater than (0.05/H)*590 and also refuses one above its compiled
    limit, so with that limit at 590 the standard grid cannot be
    stated to it at all.
    """
    with open(isodata_path) as isodata_file:
        lines = isodata_file.read().splitlines()

    values = (('RNT:', f"{grid['rnt']:.16E}"),
              ('H:', f"{grid['h']:.16E}"),
              ('HP:', f"{grid['hp']:.16E}"),
              ('NNNP:', str(int(grid['points']))))
    for label, value_text in values:
        positions = [index for index, line in enumerate(lines)
                     if line.strip() == label]
        if not positions or positions[-1] + 1 >= len(lines):
            raise RecipeFailure(
                f"{isodata_path} has no {label} entry.")
        lines[positions[-1] + 1] = "   " + value_text

    with open(isodata_path, 'w', newline="\n") as isodata_file:
        isodata_file.write("\n".join(lines) + "\n")


def read_summary(sum_path):
    """Read the summary file rmcdhf writes when a step ends.

    Returns a map with:
      grid      rnt, h and points as rmcdhf used them;
      orbitals  a list, one per orbital, of label, energy (Hartree),
                inconsistency (how far the orbital is from
                reproducing itself in one more cycle), last_point
                (the grid index beyond which the orbital is taken to
                be zero) and mean_radius (Bohr);
      levels    a list, one per optimized level, of j, parity and
                energy (Hartree), in the order printed.
    """
    with open(sum_path) as sum_file:
        lines = sum_file.read().splitlines()

    def number_after(prefix):
        for line in lines:
            if line.strip().startswith(prefix):
                text = line.split('=', 1)[1].split()[0]
                return fortran_number(text.rstrip(';'))
        raise RecipeFailure(f"{sum_path} has no '{prefix}' line.")

    grid = {'rnt': number_after('RNT'), 'h': number_after('H '),
            'points': int(number_after('N '))}

    def table_rows(first_row):
        rows = []
        for line in lines[first_row:]:
            if not line.strip():
                if rows:
                    break
                continue
            rows.append(line.split())
        return rows

    def line_index(test, description):
        for index, line in enumerate(lines):
            if test(line):
                return index
        raise RecipeFailure(f"{sum_path} has no {description}.")

    orbital_heading = line_index(
        lambda line: line.startswith("Subshell") and " e " in line,
        "table of orbitals")
    orbitals = []
    for row in table_rows(orbital_heading + 1):
        orbitals.append({
            'label': row[0], 'energy': fortran_number(row[1]),
            'inconsistency': fortran_number(row[6]),
            'last_point': int(row[7])})

    # The columns of this table are the mean values of r to the powers
    #   -3, -1, 1, 2 and 4; the mean radius is the third of them.
    radius_heading = line_index(
        lambda line: line.startswith("Subshell")
        and line.count("<  r  >") == 5, "table of mean radii")
    radius_of = {row[0]: fortran_number(row[3])
                 for row in table_rows(radius_heading + 1)}
    for orbital in orbitals:
        orbital['mean_radius'] = radius_of[orbital['label']]

    level_heading = line_index(
        lambda line: line.startswith("Level") and "Hartrees" in line,
        "table of level energies")
    levels = []
    for row in table_rows(level_heading + 1):
        levels.append({'j': row[1], 'parity': row[2],
                       'energy': fortran_number(row[3])})

    return {'grid': grid, 'orbitals': orbitals, 'levels': levels}


def read_step_output(output_text):
    """Read from rmcdhf's printed output how a step went.

    Returns the number of cycles it ran, the messages (from
    NOT_CONVERGED_MESSAGES) that say it did not converge, the weighted
    average energy of the optimized levels in Hartree -- None when a
    single level was optimized, since rmcdhf prints no average then --
    and the number of times a method of solving an orbital's equation
    failed and another was tried.
    """
    lines = output_text.splitlines()
    cycles = sum(1 for line in lines
                 if line.startswith(" Iteration number"))
    messages = [message for message in NOT_CONVERGED_MESSAGES
                if message in output_text]
    solver_retries = output_text.count(SOLVER_RETRY_MESSAGE)
    weighted_energy = None
    for line in lines:
        if "Weighted average energy of these levels" in line:
            weighted_energy = fortran_number(
                line.split('=', 1)[1].split()[0])
    return cycles, messages, weighted_energy, solver_retries


def number_levels(levels):
    """Give every level its group label and its number in the group.

    The summary lists levels group by group in order of increasing
    energy.  A level's number within its group is therefore its
    position among the rows that share its J and parity, from 1.
    """
    seen = {}
    for level in levels:
        label = f"{level['j']}{level['parity']}"
        seen[label] = seen.get(label, 0) + 1
        level['group'] = label
        level['level'] = seen[label]
    return levels


# --------------------------------------------------------------------------- #
#                              The Answers                                     #
# --------------------------------------------------------------------------- #

def answer_text(lines):
    """Join answer lines into the text a program reads."""
    return "\n".join(lines) + "\n"


def rnucleus_answers(atomic_number, element, element_table,
                     nucleus='fermi'):
    """Answers for rnucleus: the nucleus of the most common isotope.

    In order: atomic number; mass number; "n" (do not change the
    nuclear radius parameters); mass; nuclear spin; dipole moment;
    quadrupole moment; "n" (keep the default grid -- set_grid states
    the grid afterwards).

    For a point nucleus the mass number given is 0, which is how
    rnucleus is told to use one, and it then does not ask about the
    radius parameters, so that "n" is left out.
    """
    if nucleus == 'point':
        size_lines = ["0"]
    else:
        size_lines = [str(mass_number(element, element_table)), "n"]
    return answer_text([
        str(atomic_number)] + size_lines + [
        element_table.atomicMass[atomic_number-1],
        element_table.spin[atomic_number-1],
        element_table.magMoment[atomic_number-1],
        element_table.quadMoment[atomic_number-1], "n"])


def single_s_state_list(recipe):
    """Write the state list of one electron in one s subshell.

    This is the file csl would produce for the configuration if it
    could: csl crashes on it.  There is one state.  Its three lines
    give the subshell and its occupation, the angular momentum of
    that subshell (1/2, ending in column 9), and the total angular
    momentum and parity of the state (1/2+, starting in column 10).
    The layout was taken from files csl wrote for neighbouring
    configurations, and rcsfblock returns the file unchanged.
    """
    if not is_lone_s_electron(recipe):
        raise RecipeFailure(
            "the state list can be written directly only for one "
            "electron in one s subshell.")
    (principal, _), = parse_occupation(recipe.occupation)
    if principal > 9:
        raise RecipeFailure(
            "the state list of a single s electron has been checked "
            "only for a principal quantum number below 10.")
    label = subshell_label(principal, 0)
    return answer_text([
        "Core subshells:",
        "",
        "Peel subshells:",
        f"  {label}",
        "CSF(s):",
        f"  {label} ( 1)",
        "      1/2",
        "         1/2+"])


def csl_answers(recipe):
    """Answers for csl, which lists the states of the configuration.

    In order: "y" (subshells are named in the non-relativistic way);
    the core subshells; the peel subshells; "n", "n" (keep the usual
    limits on how many electrons a subshell may hold); the occupation;
    an empty line (keep states of every J); an empty line (there is no
    second configuration); "0" (no electron is moved out of this
    configuration into other orbitals).
    """
    return answer_text([
        "y", recipe.core, recipe.peel, "n", "n", recipe.occupation,
        "", "", "0"])


def level_lines(groups, stage, previous_levels):
    """Build rmcdhf's one answer per group, and count the levels.

    For the configuration average every level of every group is
    selected: ``1`` for a group of one state, ``1-N`` for a group of
    N.  For the lowest level, the level of least energy among those
    the previous step reported is selected in its own group and every
    other group gets an empty line.
    """
    if stage.levels == 'configuration_average':
        lines = ["1" if states == 1 else f"1-{int(states)}"
                 for _, states in groups]
        return lines, sum(states for _, states in groups)

    if not previous_levels:
        raise RecipeFailure("lowest_level has no earlier step's "
                            "levels to choose from.")
    lowest = min(previous_levels, key=lambda level: level['energy'])
    labels = [label for label, _ in groups]
    if lowest['group'] not in labels:
        raise RecipeFailure(
            f"the lowest level's group {lowest['group']} is not in "
            f"the state list.")
    lines = [str(int(lowest['level'])) if label == lowest['group']
             else "" for label in labels]
    return lines, 1


def rmcdhf_answers(groups, stage, previous_levels):
    """Answers for rmcdhf, the self-consistent-field program.

    The middle of the script is the same in both forms: one line per
    group naming its levels; ``5`` (weight each level by 2J+1), sent
    only when more than one level is selected because rmcdhf asks
    only then; the orbitals to vary; the spectroscopic orbitals; the
    largest number of cycles.

    Without an accuracy the script begins with ``y`` (default
    settings).  With one it begins ``n`` (not the default settings),
    ``n`` (no debug output), ``n`` (keep the speed of light and the
    grid), ``y`` and the accuracy; and it ends ``n`` (no other
    changes) and ``1`` (rmcdhf's usual order of orthogonalization).
    """
    lines, level_count = level_lines(groups, stage, previous_levels)
    body = list(lines)
    if level_count > 1:
        body.append("5")
    body.append("*" if stage.vary == 'all' else " ".join(stage.vary))
    if stage.spectroscopic == 'all':
        body.append("*")
    elif stage.spectroscopic == 'none':
        body.append("")
    else:
        body.append(" ".join(stage.spectroscopic))
    body.append(str(int(stage.max_cycles)))

    if stage.accuracy is None:
        return answer_text(["y"] + body)
    return answer_text(
        ["n", "n", "n", "y", f"{float(stage.accuracy):.6E}"]
        + body + ["n", "1"])


def rwfnestimate_answers(stage, step_number, guess='thomas_fermi'):
    """Answers for rwfnestimate, which makes the first guess.

    ``y`` (default settings); the number of the source in its menu;
    for 'previous', the file the step before wrote; ``*`` (take every
    orbital from that source).

    For 'parent' there are two sources.  First the parent's orbital
    file, which run_recipe copied into the run directory as
    ``parent.w``, with ``*``: rwfnestimate takes every orbital the
    file holds and asks again for the ones it lacks.  Then the menu
    number of ``guess`` (``2`` for the Thomas-Fermi estimate, ``3``
    for the screened hydrogenic one) and ``*`` for those, which are
    the target's.
    """
    lines = ["y", START_CHOICES[stage.start]]
    if stage.start == 'previous':
        lines.append(f"step{int(step_number) - 1}.w")
    elif stage.start == 'parent':
        if guess not in GUESS_CHOICES:
            raise ValueError(f"{guess!r} is not a first guess")
        lines += ["parent.w", "*", START_CHOICES[guess]]
    lines.append("*")
    return answer_text(lines)


# --------------------------------------------------------------------------- #
#                           Running One Recipe                                 #
# --------------------------------------------------------------------------- #

def run_directory(recipe):
    """Return the directory of a recipe's run, relative to here."""
    return os.path.join(recipe.element, recipe.name)


def prepare_parent(recipe, work_dir):
    """Check a recipe's parent run and bring its orbitals over.

    The parent is the ion without the target electron.  Its orbitals
    will be held fixed, so three things are confirmed from its record
    before anything is computed: that it converged, that it used the
    same radial grid, and that its electrons are exactly this
    recipe's electrons less the one in the target.  Its final orbital
    file is then copied into ``work_dir`` as ``parent.w``, so that the
    run directory holds everything the run read.

    Returns the parent's name and the date of the parent's run, for
    the record.
    """
    parent_dir = os.path.join(os.getcwd(), recipe.element,
                              recipe.parent)
    try:
        with open(os.path.join(parent_dir, 'record.toml'),
                  'rb') as record_file:
            record = tomllib.load(record_file)
    except (OSError, tomllib.TOMLDecodeError):
        raise RecipeFailure(
            f"the parent {recipe.parent} has not been run.")

    result = record.get('result', {})
    if not result.get('converged', False):
        raise RecipeFailure(
            f"the parent {recipe.parent} did not converge.")

    parent_recipe = record.get('recipe', {})
    parent_grid = parent_recipe.get('grid', {})
    if any(parent_grid.get(key) != recipe.grid[key]
           for key in ('rnt', 'h', 'hp', 'points')):
        raise RecipeFailure(
            f"the parent {recipe.parent} was run on a different "
            f"radial grid.")
    if parent_recipe.get('nucleus', 'fermi') != recipe.nucleus:
        raise RecipeFailure(
            f"the parent {recipe.parent} was run with a different "
            f"description of the nucleus.")

    parent_electrons = electron_map(
        str(parent_recipe.get('core', '')),
        str(parent_recipe.get('occupation', '')))
    own_electrons = electron_map(recipe.core, recipe.occupation)
    if recipe.target is not None:
        target_key = parse_subshell(recipe.target)
        own_electrons[target_key] = own_electrons.get(
            target_key, 0) - 1
        if own_electrons[target_key] == 0:
            del own_electrons[target_key]
    if recipe.target is None or parent_electrons != own_electrons:
        raise RecipeFailure(
            f"the parent {recipe.parent} is not {recipe.element} "
            f"{recipe.name} without its target electron.")

    final_step = int(result.get('final_step', 0))
    source = os.path.join(parent_dir, f"step{final_step}.w")
    try:
        with open(source, 'rb') as source_file, \
             open(os.path.join(work_dir, 'parent.w'),
                  'wb') as copy_file:
            copy_file.write(source_file.read())
    except OSError as problem:
        raise RecipeFailure(
            f"the orbitals of the parent {recipe.parent} could not "
            f"be copied: {problem}")
    return recipe.parent, str(record.get('run', {}).get('date', ''))


def write_record(path, recipe, groups, steps, final_step, converged,
                 parent_info=None):
    """Write the run record: the recipe and what the run reported.

    Energies are in Hartree and radii in Bohr, as Grasp2K prints them.
    ``parent_info`` is the name of the parent run and the date it was
    made, when the recipe has a parent.
    """
    lines = ['# Written by graspElems.py: what this run was asked to',
             '#   do and what Grasp2K reported. Energies in Hartree,',
             '#   radii in Bohr.',
             '[run]',
             f'date = {toml_value(datetime.now().isoformat("T", "seconds"))}',
             f'grasp_bin = {toml_value(grasp_bin_directory())}',
             f'driver_version = {toml_value(source_version())}',
             '']
    lines += recipe_lines(recipe)

    if parent_info is not None:
        lines += ['', '[parent]',
                  f'name = {toml_value(parent_info[0])}',
                  f'date = {toml_value(parent_info[1])}']

    for label, states in groups:
        lines += ['', '[[group]]', f'label = {toml_value(label)}',
                  f'states = {toml_value(states)}']

    for step in steps:
        lines += ['', '[[step]]']
        for key in ('number', 'converged', 'cycles', 'accuracy_used',
                    'max_inconsistency', 'weighted_energy',
                    'solver_retries', 'guess', 'failed_guesses'):
            if step.get(key) is not None:
                lines.append(f'{key} = {toml_value(step[key])}')
        if step.get('messages'):
            lines.append(f'messages = {toml_value(step["messages"])}')
        for level in step.get('levels', []):
            lines += ['', '[[step.level]]']
            for key in ('group', 'level', 'j', 'parity', 'energy'):
                lines.append(f'{key} = {toml_value(level[key])}')
        for orbital in step.get('orbitals', []):
            lines += ['', '[[step.orbital]]']
            for key in ('label', 'energy', 'mean_radius',
                        'inconsistency', 'last_point'):
                lines.append(f'{key} = {toml_value(orbital[key])}')

    lines += ['', '[result]',
              f'converged = {toml_value(converged)}',
              f'final_step = {toml_value(final_step)}']
    with open(path, 'w', newline="\n") as record_file:
        record_file.write("\n".join(lines) + "\n")


def grids_agree(asked, used):
    """Say whether Grasp2K used the grid the recipe asked for."""
    def close(first, second):
        return abs(first - second) <= 1.0e-12 * abs(first)
    return (close(asked['rnt'], used['rnt'])
            and close(asked['h'], used['h'])
            and int(asked['points']) == int(used['points']))


def step_verdict(messages, orbitals, stage):
    """Decide whether a finished step converged.

    ``messages`` are the non-convergence messages found in rmcdhf's
    output and ``orbitals`` the rows of its summary.  The step
    converged if there is no such message AND no orbital is left with
    an inconsistency above the stage's limit.  The second condition is
    this script's own: rmcdhf also ends a step when the energy has
    stopped changing, and then reports nothing amiss even when an
    orbital is far from reproducing itself.

    Returns whether it converged, the messages (with one added when
    the limit is exceeded), and the largest inconsistency.
    """
    largest = max(orbital['inconsistency'] for orbital in orbitals)
    messages = list(messages)
    if largest > stage.inconsistency_limit:
        messages.append(
            f"largest orbital inconsistency {largest:.2e} exceeds "
            f"the limit {stage.inconsistency_limit:.2e}")
    return (not messages), messages, largest


def run_recipe(recipe, element_table):
    """Carry one recipe through the Grasp2K programs.

    The sequence:
      rnucleus      describes the nucleus; the grid is then written
                    into its output file.
      csl           lists the states of the electron configuration.
      rcsfblock     sorts them into groups of equal J and parity.
      rangular      does the angular integrals.
      then for each optimization step:
        rwfnestimate  makes the first guess for the orbitals;
        rmcdhf        improves them until they are self-consistent.
      readrwf       writes the final orbitals as text (rwfn.out).

    Returns True when every step ran and converged.  A step that does
    not converge ends the sequence, but the orbitals of the last step
    that ran are still written out and the record says what happened.
    """
    atomic_number = _ed.get_element_z(recipe.element)
    work_dir = os.path.join(os.getcwd(), run_directory(recipe))
    os.makedirs(work_dir, exist_ok=True)

    def in_run(name):
        return os.path.join(work_dir, name)

    write_recipe_file(recipe, in_run('recipe.toml'))

    # The orbitals to be held fixed, if this run has a parent.
    parent_info = None
    if recipe.parent is not None:
        parent_info = prepare_parent(recipe, work_dir)
        print(f"  Orbitals of {recipe.parent} are held fixed.")

    # The nucleus, and the grid every later program will read.
    run_grasp('rnucleus',
              rnucleus_answers(atomic_number, recipe.element,
                               element_table, recipe.nucleus),
              work_dir)
    set_grid(in_run('isodata'), recipe.grid)

    # The states of the configuration, sorted into groups.  csl
    #   lists them, except for a single electron in an s subshell,
    #   which makes csl crash and which the driver writes itself.
    if is_lone_s_electron(recipe):
        with open(in_run('rcsf.inp'), 'w', newline="\n") as rcsf_file:
            rcsf_file.write(single_s_state_list(recipe))
        print("  State list of the single s electron written "
              "directly.")
    else:
        run_grasp('csl', csl_answers(recipe), work_dir)
        os.replace(in_run('rcsl.out'), in_run('rcsf.inp'))
    # "y": remove any state listed twice.
    run_grasp('rcsfblock', "y\n", work_dir)
    os.replace(in_run('rcsf.out'), in_run('rcsf.inp'))
    groups = read_groups(in_run('rcsf.inp'))
    print(f"  {len(groups)} group(s) of states: "
          + ", ".join(f"{label} ({states})"
                      for label, states in groups))

    # "y": the full interaction between the states.
    run_grasp('rangular', "y\n", work_dir)

    def attempt_step(step_number, stage, previous_levels, guess):
        """Run one optimization step once and report how it went.

        Returns the step's entry for the record.  Besides what is
        written to the record it carries 'usable': True when rmcdhf
        left a complete summary, so that the step's orbitals can be
        written out even if the step did not converge.
        """
        tag = str(step_number)
        run_grasp('rwfnestimate',
                  rwfnestimate_answers(stage, step_number,
                                       guess or 'thomas_fermi'),
                  work_dir, tag)

        # Remove a summary left by an earlier run in this directory,
        #   so that finding one below means this step wrote it.
        if os.path.exists(in_run('rmcdhf.sum')):
            os.remove(in_run('rmcdhf.sum'))
        output_path = run_grasp(
            'rmcdhf', rmcdhf_answers(groups, stage, previous_levels),
            work_dir, tag)
        with open(output_path, errors='replace') as output_file:
            output_text = output_file.read()

        printed_groups = read_printed_groups(output_text)
        if printed_groups != groups:
            raise RecipeFailure(
                f"the groups rmcdhf loaded {printed_groups} are not "
                f"the groups read from the state list {groups}.")

        cycles, messages, weighted_energy, solver_retries = \
            read_step_output(output_text)
        accuracy_used = (stage.accuracy if stage.accuracy is not None
                         else recipe.grid['h'] ** 6)
        step = {'number': step_number, 'cycles': cycles,
                'accuracy_used': accuracy_used, 'messages': messages,
                'weighted_energy': weighted_energy,
                'solver_retries': solver_retries,
                'converged': False, 'usable': False}

        if not os.path.exists(in_run('rmcdhf.sum')):
            print(f"  Step {step_number}: rmcdhf wrote no summary.")
            return step

        # Keep this step's files under names the next step will not
        #   write over.
        for written, kept in (('rwfn.out', 'w'), ('rmcdhf.sum', 'sum'),
                              ('rmcdhf.log', 'log'),
                              ('rmix.out', 'mix')):
            if os.path.exists(in_run(written)):
                os.replace(in_run(written),
                           in_run(f"step{step_number}.{kept}"))

        # rmcdhf can stop part way through its cycles -- for example
        #   when an orbital comes unbound and runs off the end of the
        #   grid -- and still exit with status zero.  Its summary is
        #   then cut short.  That is a step that did not converge,
        #   not a reason to lose the record of the steps before it.
        try:
            summary = read_summary(in_run(f"step{step_number}.sum"))
        except RecipeFailure as failure:
            step['messages'] = messages + [
                f"rmcdhf stopped early: {failure}"]
            print(f"  Step {step_number}: rmcdhf stopped early; see "
                  f"rmcdhf.{step_number}.out.")
            return step
        if not grids_agree(recipe.grid, summary['grid']):
            raise RecipeFailure(
                f"the grid Grasp2K used {summary['grid']} is not the "
                f"grid asked for {recipe.grid}.")

        (step['converged'], step['messages'],
         step['max_inconsistency']) = step_verdict(
             messages, summary['orbitals'], stage)
        step['levels'] = number_levels(summary['levels'])
        step['orbitals'] = summary['orbitals']
        step['usable'] = True

        verdict = "converged" if step['converged'] else "NOT CONVERGED"
        print(f"  Step {step_number}: {verdict} after {cycles} "
              f"cycle(s); largest orbital inconsistency "
              f"{step['max_inconsistency']:.2e}.")
        return step

    def set_attempt_aside(step_number, guess):
        """Move everything a failed attempt wrote into a directory.

        The next attempt at the step writes files of the same names;
        the failed one is kept, in step<k>_failed_<guess>/, because
        how it failed is part of the record of the run.
        """
        aside = in_run(f"step{step_number}_failed_"
                       f"{GUESS_CHOICES[GUESS_CHOICES.index(guess)]}")
        if os.path.isdir(aside):
            for name in os.listdir(aside):
                os.remove(os.path.join(aside, name))
        else:
            os.makedirs(aside)
        names = [f"rwfnestimate.{step_number}.answers",
                 f"rwfnestimate.{step_number}.out",
                 f"rmcdhf.{step_number}.answers",
                 f"rmcdhf.{step_number}.out"]
        names += [f"step{step_number}.{kept}"
                  for kept in ('w', 'sum', 'log', 'mix')]
        for name in names:
            if os.path.exists(in_run(name)):
                os.replace(in_run(name), os.path.join(aside, name))

    steps = []
    previous_levels = None
    final_step = 0
    all_converged = True
    for step_number, stage in enumerate(recipe.stages, start=1):
        # With start = 'parent' the target's first guess has
        #   alternatives, tried in turn until one converges.
        guesses = stage.guess if stage.start == 'parent' else [None]
        failed_guesses = []
        for position, guess in enumerate(guesses):
            step = attempt_step(step_number, stage, previous_levels,
                                guess)
            if step['converged'] or position == len(guesses) - 1:
                break
            print(f"  Step {step_number}: trying again from the "
                  f"next first guess.")
            set_attempt_aside(step_number, guess)
            failed_guesses.append(guess)
        if guess is not None:
            step['guess'] = guess
        if failed_guesses:
            step['failed_guesses'] = failed_guesses

        steps.append(step)
        if step['usable']:
            final_step = step_number
            previous_levels = step['levels']
        if not step['converged']:
            all_converged = False
            break

    if final_step > 0:
        # "1": the input is a binary file; then its name and the name
        #   of the text file to write.
        run_grasp('readrwf',
                  f"1\nstep{final_step}.w\nrwfn.out\n", work_dir)

    converged = all_converged and final_step == len(recipe.stages)
    write_record(in_run('record.toml'), recipe, groups, steps,
                 final_step, converged, parent_info)
    return converged


def run_all(recipes, element_table):
    """Run every recipe; return the exit status of the program.

    A recipe that fails or does not converge is reported and the next
    one is started.  The status is 1 if any did not converge.
    """
    failed = []
    for recipe in recipes:
        print(f"Processing {recipe.element} {recipe.name}: "
              f"[{recipe.core}] {recipe.occupation}", flush=True)
        try:
            converged = run_recipe(recipe, element_table)
        except RecipeFailure as failure:
            print(f"  FAILED: {failure}", file=sys.stderr)
            converged = False
        if not converged:
            failed.append(run_directory(recipe))

    print(f"{len(recipes) - len(failed)} of {len(recipes)} run(s) "
          f"converged.")
    for directory in failed:
        print(f"  did not converge or failed: {directory}")
    return 1 if failed else 0


# --------------------------------------------------------------------------- #
#                     Summary Table and Batch Files                            #
# --------------------------------------------------------------------------- #

def summarize(recipes):
    """Print one line per target orbital of every recipe's record.

    For a recipe with a target the lines are the target's j partners
    (for 4p: 4p- and 4p), each with its energy and mean radius.  For a
    recipe without one a single line reports convergence only.

    The columns: element; run name; occupation of the peel; whether
    every step converged; cycles of the step reported; the largest
    inconsistency left in any orbital of that step (smaller is
    better); then the orbital, the energy Grasp2K prints for it (a
    binding energy, positive for a bound orbital) and its mean radius.
    """
    print(f"{'Elem':<5}{'Run':<14}{'Occupation':<26}{'Conv':<5}"
          f"{'Cyc':>4}{'MaxInc':>9}  {'Orb':<5}{'Energy (Ha)':>14}"
          f"{'<r> (Bohr)':>12}")
    for recipe in recipes:
        start = f"{recipe.element:<5}{recipe.name:<14}"
        record_path = os.path.join(run_directory(recipe),
                                   'record.toml')
        try:
            with open(record_path, 'rb') as record_file:
                record = tomllib.load(record_file)
        except (OSError, tomllib.TOMLDecodeError):
            print(f"{start}not run")
            continue

        steps = record.get('step', [])
        if not steps:
            print(f"{start}{recipe.occupation:<26}NO   (no step ran)")
            continue
        # Report the step the orbitals in rwfn.out came from, which
        #   is the last one that ran to its end; when none did, the
        #   last one attempted.
        result = record.get('result', {})
        step = steps[-1]
        for candidate in steps:
            if candidate.get('number') == result.get('final_step'):
                step = candidate
        converged = result.get('converged', False)
        inconsistency = step.get('max_inconsistency')
        inconsistency_text = ("-" if inconsistency is None
                              else f"{inconsistency:.1e}")
        middle = (f"{start}{recipe.occupation:<26}"
                  f"{'yes' if converged else 'NO':<5}"
                  f"{step.get('cycles', 0):>4}"
                  f"{inconsistency_text:>9}  ")

        rows = [orbital for orbital in step.get('orbital', [])
                if recipe.target is not None
                and orbital['label'].rstrip('-') == recipe.target]
        if not rows:
            print(f"{middle}{'-':<5}{'-':>14}{'-':>12}")
        for orbital in rows:
            print(f"{middle}{orbital['label']:<5}"
                  f"{orbital['energy']:>14.6f}"
                  f"{orbital['mean_radius']:>12.4f}")


def batch_families(recipes):
    """Group recipes so that each one is with the parent it needs.

    Returns a list of lists.  Each inner list begins with a recipe
    that either has no parent or whose parent is not among
    ``recipes``, and continues with every recipe of the same element
    that names the first one as its parent.  The order of ``recipes``
    is kept within and between the lists.
    """
    names = {(recipe.element, recipe.name) for recipe in recipes}
    families = []
    family_of = {}
    for recipe in recipes:
        parent_key = (recipe.element, recipe.parent)
        if recipe.parent is None or parent_key not in names:
            family_of[(recipe.element, recipe.name)] = len(families)
            families.append([recipe])
    for recipe in recipes:
        parent_key = (recipe.element, recipe.parent)
        if recipe.parent is not None and parent_key in names:
            # A parent that itself has a parent already sits in its
            #   own parent's family; its followers join it there.
            while parent_key not in family_of:
                parent_key = next(
                    (other.element, other.parent)
                    for other in recipes
                    if (other.element, other.name) == parent_key)
            family = families[family_of[parent_key]]
            family_of[(recipe.element, recipe.name)] = \
                family_of[parent_key]
            family.append(recipe)
    return families


def make_batch(recipes, num_cores):
    """Write job files that run the recipes through this same script.

    Each recipe's recipe.toml is written into its run directory, and
    every line of a job file starts this script on one of those files.
    A batch run and a direct run of a recipe therefore go through the
    same code.

    A recipe with a parent cannot run before or beside the parent, so
    a line starts the script on a FAMILY: a recipe followed by every
    recipe that names it as parent, run in that order by one process.
    A recipe with no parent and no such followers is a family of one.
    ``num_cores`` families go in each job file and run side by side.

    The head of every job file is copied from the file SBATCHhead in
    the current directory, which is created with generic contents if
    it is absent; edit it to suit the cluster.  Every path written
    into a job file is quoted.
    """
    if not os.path.exists("SBATCHhead"):
        with open("SBATCHhead", 'w', newline="\n") as head_file:
            head_file.write("#!/bin/bash\n"
                            "#SBATCH -J grasp\n"
                            "#SBATCH -o grasp\n"
                            f"#SBATCH -n {int(num_cores)}\n"
                            "#SBATCH -t 30:00:00\n")
    with open("SBATCHhead") as head_file:
        head = head_file.read().splitlines()

    script_path = shlex.quote(os.path.abspath(__file__))
    start_dir = shlex.quote(os.getcwd())

    families = batch_families(recipes)

    for first in range(0, len(families), num_cores):
        job_number = first // num_cores + 1
        job_path = f"JobGrasp-{job_number}"
        with open(job_path, 'w', newline="\n") as job_file:
            for line in head:
                words = line.split()
                if words[:2] == ['#SBATCH', '-J']:
                    line = f"{line.rstrip()}{job_number}"
                elif words[:2] == ['#SBATCH', '-o']:
                    line = f"{line.rstrip()}{job_number}.o%j"
                job_file.write(line + "\n")
            job_file.write(f"\ncd {start_dir}\n\n")

            for family in families[first:first+num_cores]:
                recipe_paths = []
                for recipe in family:
                    directory = run_directory(recipe)
                    os.makedirs(directory, exist_ok=True)
                    recipe_path = os.path.join(directory,
                                               'recipe.toml')
                    write_recipe_file(recipe, recipe_path)
                    recipe_paths.append(shlex.quote(recipe_path))
                log_path = os.path.join(run_directory(family[0]),
                                        'driver.log')
                job_file.write(
                    f"{script_path} --recipe "
                    f"{' '.join(recipe_paths)} "
                    f"> {shlex.quote(log_path)} 2>&1 &\n")
            job_file.write("\nwait\n")
        make_executable(job_path)
        print(f"Wrote {job_path}")


# --------------------------------------------------------------------------- #
#                              Main Program                                    #
# --------------------------------------------------------------------------- #

def main(argv=None):

    # Get script settings from a combination of the resource control file
    #   and parameters given by the user on the command line.
    settings = ScriptSettings(argv)

    # Read the per-element data: ground configurations and isotopes.
    element_table = elemData()
    element_table.getElemData()

    # Work out which calculations were asked for.
    if settings.recipe_files:
        recipes = [read_recipe_file(path, element_table, settings)
                   for path in settings.recipe_files]
    else:
        recipes, skipped = expand_specs(
            settings.specs, settings.charges, settings.targets,
            element_table, settings)
        if skipped:
            print("Left out, because the configuration rule cannot "
                  "build them:")
            for element, charge, target, reason in skipped:
                print(f"  {element} "
                      f"{default_recipe_name(charge, target)}: "
                      f"{reason}")

    # Execute based on mode.
    if settings.summarize:
        summarize(recipes)
        return 0
    if settings.batch:
        make_batch(recipes, settings.num_cores)
        return 0
    return run_all(recipes, element_table)


if __name__ == '__main__':
    # Everything before this point was a subroutine definition or a request
    #   to import information from external modules. Only now do we actually
    #   start running the program. The purpose of this is to allow another
    #   python program to import *this* script and call its functions
    #   internally.
    record_command()
    sys.exit(main())
