#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""makeinput.py -- Generate all Imago input files from an imago.skl skeleton.

This is the Python port of the Perl ``makeinput`` script.  It reads an
imago.skl file and produces the full set of input files needed for any
Imago calculation (SCF, band, DOS, bond, optical, XANES, etc.).

The script follows the XYZ.py / XYZrc.py pattern:
  1. Load defaults from makeinputrc.py ($IMAGO_RC or cwd).
  2. Parse the command line with argparse.
  3. Reconcile CLI args with rc defaults.
  4. Execute the main workflow.


CONSIDERATIONS AS YOU PREPARE YOUR INPUT FILE
==============================================

(1) Please remember the following definitions:
    a. Elements are defined by the periodic table of the elements.
    b. Species are defined by the structure of the system (local or global).
    c. Types are defined by the needs of the calculation.

(2) One of the key components of running an efficient and accurate
    calculation is to properly assign the potential types of the atoms in
    the system.  In many (most?) cases the potential types and the species
    are identical sets of atoms.  When they differ it is usually done
    automatically by the makeinput script for specific calculations (e.g.
    ELNES/XANES).

(3) You will assign the types depending on the kind of system you are trying
    to run a calculation on.
    a. Is the system crystalline?  If so, types will likely be assigned by
       crystallographic equivalency within the imago.skl input file.  This
       makeinput script will then create atoms in the appropriate positions
       based on the space group and equivalent atoms will have the same
       potential type.  There is little to consider.
    b. Is the system crystalline with a small perturbation?  (e.g. atom
       substitution, vacancy, interstitial, etc.)  This can be treated with
       a two step process.  In the first step the crystalline imago.skl file
       is created and the makeinput script is called.  This will produce a
       set of input files in the ./inputs directory.  You will then edit the
       file: ./inputs/imago.mi (makeinput) which contains all atoms
       explicitly listed.  You can apply your perturbation(s) and then copy
       the ./inputs/imago.mi file back out as the new input file.  The
       species can be assigned using the 'reduce', 'target', or 'block'
       methods as the perturbation nature may require.
    c. Is the system a complex system with no symmetry or is it a crystalline
       system after a relaxation (done by some other program)?  You will
       likely need to use the 'reduce' scheme to assign types.

(4) What follows is a short review of the different grouping techniques.
    These assignment methods can be overlapped so that a system can be
    defined by the imago.skl file and then further modified by xanes
    requests or other targeted requests or similarity classifications etc.
    a. Atoms are initially explicitly grouped in the imago.skl file.
    b. Atoms can be grouped by similarity characteristics that detail the
       threshold where two atoms are considered to be in the same group
       based on their local configuration.  (Reduce scheme)
    c. Atoms can be grouped by a list of targeted locations and radius
       cutoffs.  Then, either inside or outside the cutoff radius, atoms
       can be grouped alike or unalike.  (Target scheme)
    d. Atoms can be grouped by blocks where inside or outside the specified
       3D lattice-like boundaries atoms will be grouped alike or unalike.
       (Block scheme)
    e. Atoms can be grouped in a special way that is related to the targeted
       method given above.  For XANES calculations the targets can be either
       explicitly requested or automatically selected from each species.
       For each target a separate input file set is created so the targets
       do not overlap.  Within a sphere around the target all atoms will be
       given different types and the target atom will have its core orbitals
       included in the calculation instead of being orthogonalized out.
       This is just an automation of the target method for easily creating
       lots of input files for a given system for XAS calculation.
       (XANES Target scheme)
    f. Whatever future ideas I can come up with that are needed and useful.
"""

import argparse as ap
import ast
import math
import operator
import os
import re
import shutil
import sys
import tomllib
from collections import Counter
from dataclasses import dataclass
from datetime import datetime


# ---------------------------------------------------------------------------
# Error type for the callable build API
# ---------------------------------------------------------------------------

class MakeinputError(Exception):
    """A contract-level fault in makeinput that no per-unit retry can fix:
    the environment is unconfigured (no ``$IMAGO_RC`` and no local
    ``makeinputrc.py``), the named structure file is missing, the target run
    directory cannot be created, or the requested build is unsupported (an
    unimplemented grouping op, a ``-pot`` override naming an absent database
    entry).

    It is the makeinput analog of ``imago.ImagoError`` (DESIGN 6.3.1).  The
    callable build API raises it instead of calling ``sys.exit``, because a
    bare ``sys.exit`` deep inside a build would terminate a long-lived
    kaleidoscope Parsl worker driving thousands of builds.  By raising
    instead, the exception propagates out of the worker's runner, the
    flight records that unit as ``failed``, and the rest of the batch
    continues (VISION Principle 10).  The thin CLI wrapper (``main``) is the
    only layer that catches it and translates it into a non-zero process
    exit, preserving today's user-facing diagnostics.
    """
    pass


# ---------------------------------------------------------------------------
# The table of exchange-correlation codes
# ---------------------------------------------------------------------------

def read_xc_table(table_path):
    """Read the table of exchange-correlation codes, ``xc_code.dat``.

    Why this exists.  Several choices bear on how the exchange-correlation
    part of a calculation is done: which functional, whether the two spin
    directions are treated separately, and which relativistic corrections
    are included.  Not every combination is permitted (the von Barth-Hedin
    functional, for example, exists only in a spin-polarized form).  The
    table holds one row for each PERMITTED combination and gives each row
    a code of its own.  The user makes all of those choices at once by
    naming a row with ``-xccode``; there is no separate option for any one
    of them, so a combination that has no row cannot be asked for.

    The layout of the file is

    ##   Functional   XC_Code   Spin   Rel   GGA      <- column names
    ##   14                                           <- number of rows
    ##   wigner         100      1      0     0       <- one row per code
    ##   ...
    ##   # Spin  1 = not spin polarized; ...          <- explanation

    A row is recognized as a line with at least five whitespace-separated
    fields whose second field is a whole number.  The column names, the
    count, blank lines and the lines of explanation at the end all fail
    one of those two tests and are passed over.  (``xc_code_spin`` in
    ``imago.py`` tells rows from other lines in the same way.)

    Each code is rebuilt with ``int()`` from the text of the file, so what
    is returned is a value constructed here and not text passed through
    from a file (ARCHITECTURE 13).

    The last column, GGA, says whether the functional of a row uses the
    gradient of the density as well as the density (1) or the density
    alone (0).  The codes of the rows that have 1 there are returned as
    a list of their own.  The field is only compared with the text "1";
    nothing of it is passed on.  makeinput needs to know this because
    the default spacing of the exchange-correlation sample points is
    finer for a functional that uses the gradient (see -xcmesh).

    Parameters
    ----------
    table_path : str
        Full path of ``xc_code.dat``.

    Returns
    -------
    table_text : str
        The whole file as text.  It is used only to show the user what
        codes are available.
    codes_in_table : list of int
        The code of every row, in the order of the file.  A list and not
        a set, so that a code which the file repeats can be seen.
    gradient_codes : list of int
        The codes of the rows whose functional uses the gradient of the
        density (1 in the column GGA), in the order of the file.

    Raises
    ------
    MakeinputError
        If the table cannot be read.
    """
    try:
        with open(table_path, "r") as table_fh:
            table_text = table_fh.read()
    except OSError as read_error:
        raise MakeinputError(
            "Cannot read the table of exchange-correlation codes "
            f"{table_path}: {read_error}")

    codes_in_table = []
    gradient_codes = []
    for line in table_text.splitlines():
        fields = line.split()
        if len(fields) < 5:
            continue
        try:
            row_code = int(fields[1])
        except ValueError:
            continue
        codes_in_table.append(row_code)
        if fields[4] == "1":
            gradient_codes.append(row_code)

    return table_text, codes_in_table, gradient_codes


# ---------------------------------------------------------------------------
# ScriptSettings -- command-line parameters and rc-file defaults
# ---------------------------------------------------------------------------

class ScriptSettings:
    """Holds all user-controllable parameters for makeinput.

    Construction is split so that settings can be built either from the
    command line (the CLI path) or from a plain options mapping (the
    callable-API path), mirroring the imago.py refactor of C63 (DESIGN
    6.3.3).  The bare constructor loads only the rc-file defaults; the
    job/edge/basis and grouping fields stay at their defaults until
    ``reconcile()`` runs.  Two named constructors supply the parsed
    ``args`` namespace that ``reconcile()`` consumes:

      * ``from_command_line(argv)`` -- the CLI path: parse argv with
        argparse, then reconcile.  This is the historical behavior.
      * ``from_options(options)`` -- the callable-API path: turn a plain
        dict into the same args namespace argparse would have produced,
        then reconcile.  No argv and no ``command``-file side effect, so
        it is safe to call in-process many times (a kaleidoscope worker).

    Because both paths share the unchanged ``reconcile()``, a run described
    by CLI flags and the same run described by an options dict produce
    byte-identical settings.
    """

    def __init__(self):
        """Load the rc-file defaults only (DESIGN 6.3.3).

        The command-line parse, the reconcile, and the ``command``-file
        record that the script historically did here have moved into the
        named constructors and the CLI wrapper, so that an in-process
        caller can build settings without a command line.
        """
        rc = self._load_rc()
        self.assign_rc_defaults(rc)

    @classmethod
    def from_command_line(cls, argv=None):
        """Build settings from the command line (the CLI path).

        Parse ``argv`` (or ``sys.argv`` when None) with argparse and
        reconcile it against the rc defaults.  The ``command``-file record
        is left to the CLI wrapper (``main``), keeping this constructor
        free of that argv-only side effect (DESIGN 6.3.3, 6.3.5).
        """
        settings = cls()
        args = settings.parse_command_line(argv)
        settings.reconcile(args)
        return settings

    @classmethod
    def from_options(cls, options):
        """Build settings from a plain options mapping (the API path).

        ``options`` is keyed by the argparse ``dest`` names (``job``,
        ``edge``, ``basis``, ``scfkp``, ``pscfkp``, ``reduce``,
        ``target``, ``block``, ``xanes``, ``potdb``, ``basisdb``, ...);
        absent keys take their argparse defaults, so an empty mapping
        reproduces a bare ``makeinput`` invocation.  No argv and no
        ``command``-file side effect (DESIGN 6.3.3).
        """
        settings = cls()
        args = settings._args_from_options(options or {})
        settings.reconcile(args)
        return settings

    def _args_from_options(self, options):
        """Turn an options mapping into the args namespace ``reconcile``
        expects (DESIGN 6.3.3 / PSEUDOCODE 14.1).

        Rather than re-enumerate makeinput's ~40 argparse ``dest`` names
        and their defaults here (which would drift from the parser), the
        parser itself is asked to parse an empty argument list.  That
        yields a namespace pre-filled with exactly the defaults a bare
        ``makeinput`` invocation would see; the caller's options are then
        overlaid on top.

        The multi-valued flags (``reduce`` / ``target`` / ``block``,
        which the CLI accepts as repeatable token lists via
        ``action="append"``, and ``xanes`` via ``nargs=REMAINDER``) must
        be supplied in the same list-of-token-lists shape argparse yields,
        because ``reconcile`` parses them through ``_parse_reduce`` and its
        siblings.  An unrecognized key is a contract fault and raises.
        """
        args = self._build_parser().parse_args([])
        for key, value in options.items():
            if not hasattr(args, key):
                raise MakeinputError(
                    f"unknown makeinput option: {key!r}")
            setattr(args, key, value)
        return args

    # ------------------------------------------------------------------
    # RC loading
    # ------------------------------------------------------------------

    @staticmethod
    def _load_rc():
        """Import makeinputrc and return its parameter dictionary.

        Search order: cwd, then $IMAGO_RC.
        """
        # Try cwd first for a local override.
        cwd_rc = os.path.join(os.getcwd(), "makeinputrc.py")
        if os.path.isfile(cwd_rc):
            sys.path.insert(0, os.getcwd())
        else:
            rc_dir = os.getenv("IMAGO_RC")
            if not rc_dir:
                # A missing rc is a contract fault: it cannot be fixed by
                #   retrying a build, so it raises rather than calling
                #   sys.exit, which would kill a long-lived kaleidoscope
                #   worker (DESIGN 6.3.1, 6.3.5).  The CLI wrapper catches
                #   this and exits non-zero with the message.
                raise MakeinputError(
                    "$IMAGO_RC is not set and no local makeinputrc.py "
                    "found. See instructions.")
            sys.path.insert(0, rc_dir)

        from makeinputrc import parameters_and_defaults
        return parameters_and_defaults()

    # ------------------------------------------------------------------
    # Assign rc defaults
    # ------------------------------------------------------------------

    def assign_rc_defaults(self, rc):
        """Populate instance attributes from the rc dictionary."""

        # Executable names.
        self.makekpoints_exec = rc["makekpoints_exec"]
        self.contract_exec = rc["contract_exec"]

        # Potential modification.
        self.mod_pot = rc["mod_pot"]
        self.mod_element_name = rc["mod_element_name"]
        self.min_mod_term = rc["min_mod_term"]
        self.max_mod_term = rc["max_mod_term"]
        self.num_mod_terms = rc["num_mod_terms"]

        # Output file flags.
        self.pdb = rc["pdb"]
        self.cif = rc["cif"]
        self.queue_type = rc["queue_type"]

        # Cutoffs.
        self.bf_cutoff = rc["bf_cutoff"]
        self.es_cutoff = rc["es_cutoff"]

        # Local-environment (LOEN) descriptor parameters.  These fill the
        #   LOEN_INPUT_DATA block of imago.dat that the engine's loen path
        #   reads (O_Input::readLoEnControl).  The defaults below reproduce
        #   the values this writer used to hardcode, and they match the
        #   bispectrum descriptor contract shared with BispecMatcher
        #   (DESIGN 5.2 rule 8 / 5.10.5): loen_code 1 selects the
        #   bispectrum-component algorithm; (twoj1, twoj2) = (4, 4) sets the
        #   angular-momentum pair; the 9.0-Bohr cutoff encloses the first
        #   coordination shell of every atom; max_neigh 50 caps the per-site
        #   neighbor list for that reach; angle_squeeze 0.85 is the angular
        #   weighting.  The -loeninput flag overrides all six so an external
        #   orchestrator (makegroups.py, DESIGN 5.10.2) can emit a LOEN block
        #   that matches a chosen sub_spec rather than these defaults.
        self.loen_code = 1
        self.loen_twoj1 = 4
        self.loen_twoj2 = 4
        self.loen_max_neigh = 50
        self.loen_cutoff = 9.0
        self.loen_angle_squeeze = 0.85
        # True when this build fills the LOEN block from an explicit
        #   -loeninput set -- i.e. it IS a loen-descriptor build.
        #   Such a build must not run the fingerprint match, because
        #   the match would compute a descriptor by launching another
        #   loen-descriptor build (DESIGN 5.6.5 / 5.10.2), invoking
        #   this build within itself.  The guard lives in
        #   _obtain_pot_info; the default here is a normal build.
        self.loen_input_mode = False

        # Exchange correlation mesh.
        self.xc_code = rc["xc_code"]
        self.xc_in_weight = rc["xc_in_weight"]
        self.xc_out_weight = rc["xc_out_weight"]
        self.xc_in_samp = rc["xc_in_samp"]
        self.xc_out_samp = rc["xc_out_samp"]
        self.xc_spacing_samp = rc["xc_spacing_samp"]
        # The default radial spacing for a functional that uses the
        #   gradient of the density; reconcile() puts it in place of
        #   xc_spacing_samp when the code in use is such a functional
        #   and -samp was not given.  Read with a fall-back so that a
        #   makeinputrc.py written before this entry existed still
        #   works; the same number is the entry's value in the
        #   makeinputrc.py that is shipped.
        self.xc_spacing_samp_gradient = rc.get(
            "xc_spacing_samp_gradient", 0.9)
        self.num_samp_vectors = rc["num_samp_vectors"]

        # DOS.
        self.e_delta_dos = rc["e_delta_dos"]
        self.sigma_dos = rc["sigma_dos"]
        self.emin_dos = rc["emin_dos"]
        self.emax_dos = rc["emax_dos"]
        self.detail_code_pdos = rc["detail_code_pdos"]
        self.iter_tdos = rc["iter_tdos"]

        # BOND.
        self.max_len_bond = rc["max_len_bond"]
        self.emin_bond = rc["emin_bond"]
        self.emax_bond = rc["emax_bond"]
        self.sigma_bond = rc["sigma_bond"]
        self.e_delta_bond = rc["e_delta_bond"]
        self.output_bondq = rc["output_bondq"]
        self.bond_3c = rc["bond_3c"]
        self.max_neighbor_bond = rc["max_neighbor_bond"]

        # PACS.
        self.e_delta_pacs = rc["e_delta_pacs"]
        self.sigma_pacs = rc["sigma_pacs"]
        self.onset_slack_pacs = rc["onset_slack_pacs"]
        self.energy_window_pacs = rc["energy_window_pacs"]

        # OPTC.
        self.e_delta_optc = rc["e_delta_optc"]
        self.e_delta_nlop = rc["e_delta_nlop"]
        self.e_delta_sige = rc["e_delta_sige"]
        self.sigma_optc = rc["sigma_optc"]
        self.sigma_nlop = rc["sigma_nlop"]
        self.sigma_sige = rc["sigma_sige"]
        self.e_trans_optc = rc["e_trans_optc"]
        self.e_trans_nlop = rc["e_trans_nlop"]
        self.e_trans_sige = rc["e_trans_sige"]
        self.e_cutoff_optc = rc["e_cutoff_optc"]
        self.e_cutoff_nlop = rc["e_cutoff_nlop"]
        self.e_cutoff_sige = rc["e_cutoff_sige"]
        self.detail_code_poptc = rc["detail_code_poptc"]
        # Direction resolution, read tolerantly because these keys are
        #   newer than the resource-control files people already have in
        #   their job directories. Absent means 1, which is the behaviour
        #   every existing file was written expecting: x, y and z
        #   reported separately. This is the one place a missing rc key
        #   is not a contract fault, because the default reproduces what
        #   the file's author intended rather than guessing at it.
        self.cartesian_code_optc = rc.get("cartesian_code_optc", 1)
        self.cartesian_code_poptc = rc.get("cartesian_code_poptc", 1)

        # MAIN (SCF).
        self.num_iter_main = rc["num_iter_main"]
        self.converg_main = rc["converg_main"]
        #   The limits on the change of the total energy, the valence
        #   density and the magnetic moments between SCF iterations
        #   (see makeinputrc.py).  Read with a fallback of 0.0, which
        #   means "reported, not required", so that an rc file written
        #   before these limits existed still works and gives the
        #   behaviour it always gave.
        self.converg_energy_main = rc.get("converg_energy_main", 0.0)
        self.converg_density_main = rc.get("converg_density_main", 0.0)
        self.converg_spin_main = rc.get("converg_spin_main", 0.0)
        self.spin_main = rc["spin_main"]
        self.therm_smear_main = rc["therm_smear_main"]

        # SYBD / cell name.
        self.sybd_path = rc["sybd_path"]
        self.cell_name = rc["cell_name"]

        # K-points.
        self.kp_mesh_scf = list(rc["kp_mesh_scf"])
        self.kp_mesh_pscf = list(rc["kp_mesh_pscf"])
        self.kp_weight_sum = rc["kp_weight_sum"]
        self.kp_shift = rc["kp_shift"]
        self.print_bz = rc["print_bz"]
        self.scale_factor = rc["scale_factor"]
        self.kp_note = ["", "(General)", "(General)"]  # [0]=unused, [1]=scf, [2]=pscf
        # Density-based k-point mode.  When use_kp_density
        # is True, style-code-2 k-point files are written
        # (density + shift + point ops).  When False, style-
        # code-1 files are written (axial counts + shift +
        # point ops).  In both cases Imago builds the mesh
        # internally.  Density values stored per group
        # (1=SCF, 2=PSCF).
        self.use_kp_density = False
        self.kp_density = [0.0, 0.0, 0.0]  # [0]=unused

        # Per-group Gamma flag (1=SCF, 2=PSCF; [0] unused).  Set
        # when the user requests the explicit Gamma sentinel
        # (-kp 0 0 0 / -kpd 0, or a per-group variant).  A Gamma
        # group is always written as a single 1x1x1 k-point at the
        # origin with no shift, so that imago.py's check_gamma_kp
        # selects the gamma-specialized executable (imagoG).  This
        # is distinct from a "1 1 1" mesh, a general single-point
        # request that runs on the general executable (and also
        # samples the origin, since a shift is dropped on a one-
        # point axis).  See DESIGN 3.6.
        self.kp_gamma = [False, False, False]

        # K-point integration method code per group.
        # 0 = Gaussian/histogram (default), 1 = LAT
        # (linear analytic tetrahedron).  Future methods
        # may use higher integers.  Index convention:
        # [0]=unused, [1]=SCF, [2]=PSCF.
        self.kp_intg_code = [0, 0, 0]

        # How many of each grid box's four long diagonals
        # the tetrahedron decomposition cuts along, per
        # group.  Six tetrahedra sharing any one diagonal
        # tile a box, but a single choice is not carried
        # onto itself by the crystal point group, so
        # cutting along all four and averaging is what
        # makes atom-resolved results come out equal for
        # equivalent atoms.  4 by default; 1 selects the
        # cheaper single-cut form, which is sound when
        # only totals are wanted.  See DESIGN 1.2.
        self.tetra_diagonals = [4, 4, 4]

        # Whether to average atom-resolved tetrahedron
        # results over the point group before writing
        # them, per group.  On by default.  This is what
        # reaches the lattices the decomposition alone
        # cannot -- hexagonal and rhombohedral -- where a
        # six-fold rotation does not carry a grid box
        # onto a grid box at all.  See DESIGN 1.7.
        self.symmetrize_lat_partials = [1, 1, 1]

        # Basis / potential substitution lists (populated by CLI).
        self.basis_sub_out = []
        self.basis_sub_in = []
        self.pot_sub_out = []
        self.pot_sub_in = []

        # Manual override for the augmented per-element potential
        # database (-pot LABEL, DESIGN 5.6).  None means "no
        # override": each element's database default-tagged entry
        # is used.  Set from the command line below.
        self.pot_override = None

        # Environment-fingerprint matching switch (DESIGN 5.6.5
        # precedence 2).  Matching is on by default; -nofingerprint
        # sets this True, sending every species straight to its
        # database's default-tagged entry (precedence 3).  A -pot
        # override still wins over both.  Set from the command line.
        self.no_fingerprint = False

        # Grouping methods -- accumulated from CLI, each entry is a dict.
        self.methods = []       # ordered list of ("reduce"|"target"|"block", idx)
        self.reduces = []       # list of dicts, one per -reduce invocation
        self.targets = []       # list of dicts, one per -target invocation
        self.blocks = []        # list of dicts, one per -block invocation
        # Named spatial regions: region name -> set of atom indices the
        #   region encloses.  A -target/-block name=NAME records the atoms
        #   it selects here, and a later -reduce scope=NAME / scope=~NAME
        #   reads them to restrict its regrouping (DESIGN 5.6.4).
        self.named_regions = {}

        # XANES.
        self.xanes = rc["xanes"]
        self.xanes_radius = rc["xanes_radius"]
        self.xanes_atoms = []   # explicit atom numbers (empty = auto-select)

        # Misc.
        self.state_factor = rc["state_factor"]
        # Net charge of the cell in units of the proton charge (+1 is
        #   a cell that has lost one electron).  It lowers the electron
        #   count by the same number (_get_elec_and_states) and is
        #   written to imago.dat beside that count (_print_imago_input).
        #   Read with a fall-back so that a makeinputrc.py written
        #   before this entry existed still works; the same number is
        #   the entry's value in the makeinputrc.py that is shipped.
        self.net_charge = rc.get("net_charge", 0)
        self.do_basis_vis = rc["do_basis_vis"]
        self.emu = rc["emu"]
        self.no_core = rc["no_core"]

        # The fitted basis database (DESIGN 20, PSEUDOCODE 46.2).  When the
        #   database that -basisdb names holds finished, fitter-made basis
        #   files, the basis step stores the database's absolute path here
        #   and the names of the fit records it copied into .inputTemp/.
        #   The empty text means "the database is a contraction database",
        #   which is what every reader of these two attributes tests for.
        self.fitted_basis_db = ""
        self.fit_records = []

        # Slurm resources (ranks-only parallelism; DESIGN 14).
        #   The rank count and cores-per-node are read by fallback so
        #   that an existing makeinputrc.py still carrying the old
        #   `cpus` key, or one predating `cores_per_node`, keeps
        #   working unedited (DESIGN 14.3: no forced migration).
        self.partition = rc["partition"]
        self.account = rc["account"]
        self.time = rc["time"]
        self.memory = rc["memory"]
        self.ranks = rc.get("ranks", rc.get("cpus", 1))
        self.nodes = rc.get("nodes", 0)
        self.cores_per_node = rc.get("cores_per_node", 64)

    # ------------------------------------------------------------------
    # Command-line parsing
    # ------------------------------------------------------------------

    def parse_command_line(self, argv=None):
        """Parse argv into an args namespace (DESIGN 6.3.3).

        Builds the parser and parses ``argv`` (or ``sys.argv`` when None).
        Kept separate from ``_build_parser`` so the API path
        (``_args_from_options``) can reuse the very same parser to obtain
        the default namespace without parsing a real command line.
        """
        return self._build_parser().parse_args(argv)

    def _build_parser(self):
        """Build and return the argparse parser (DESIGN 6.3.3).

        This holds the entire CLI surface -- the description, the epilog,
        and every flag registered by ``_add_parser_arguments`` -- but does
        not parse, so both the CLI path (``parse_command_line``) and the
        API path (``_args_from_options``, via ``parse_args([])``) share one
        definition of makeinput's options.
        """

        prog_name = "makeinput"

        description_text = """\
Generate all Imago input files from an imago.skl skeleton file.

Creates imago.dat, structure.dat, scfV.dat, k-point files, basis/potential
data, and (optionally) XANES file sets, slurm scripts, PDB/CIF files, etc.

See the module docstring (top of makeinput.py) for important conceptual
background on elements, species, types, and the different grouping schemes
(reduce, target, block, XANES target).
"""

        epilog_text = """\
OPTIONS EXPLANATIONS
====================

-basisdb    Supply the location of an alternate atomic basis functions
            database.  The default value is $IMAGO_DATA/atomicBDB.  A
            basis database holds one directory per element, named with the
            element's symbol in lower case, and there are two kinds:
              * A contraction database (the default one) holds inputs to
                the contract program, e.g. si/contract1_si.  The contract
                program is run to make the basis of each element.
              * A fitted database holds finished basis files that the
                interFit.py program wrote, e.g. si/si.wf, si/si_nocore.wf
                and the record of the fit si/si.fit.toml.  The files are
                used as they are and the contract program is not run.
            The kind is recognized from the contents: an element whose
            directory holds <element>.wf has a fitted basis.  Every element
            of the structure must come from the one database, so a database
            with a fitted basis for some of the structure's elements and
            none for the others stops the program, as does an element
            directory that holds both kinds.  With a fitted database the
            fit record of each element is copied to inputs/basis_record/,
            the -nocore option and XANES calculations need the
            <element>_nocore.wf files, and the -subbasis and -basisVis
            options are refused because they act on the contract program.

-potdb      Supply the location of an alternate potential function database.
            The default value is $IMAGO_DATA/atomicPDB.

-subbasis   When the input files are constructed, the value in SUBBASIS_IN
            will substitute for the value in SUBBASIS_OUT.  For example:
            "-subbasis b 2" will use the contract2.dat basis definition file
            instead of the default contract1.dat basis definition file for
            all boron.  This allows one to use alternate configurations from
            the default basis set.  The exact way the substitution is done
            depends on the value of SUBBASIS_OUT:  If it is an element (e.g.
            si, c, zr) then all atoms of that element will be substituted.
            If it is a species (e.g. si1, c3, zr2) then only that specific
            species will be substituted.  This substitution is for the basis
            set only.  This option is repeatable.

-subpot     Same behavior as -subbasis except that the potential is
            substituted instead of the basis.  This option is repeatable.
            A -subpot substitution takes precedence over the augmented
            potential database for the element/species it targets.

-pot        Manual override for the augmented per-element potential
            database (DESIGN 5.6).  When an element carries an
            s_gaussian_pot.toml database, LABEL names which entry to
            apply uniformly across the structure (e.g. "default_solid"
            or "isolated").  Without -pot, each database's
            default-tagged entry is used.  LABEL must exist in every
            augmented database it applies to; a missing label is a
            hard error rather than a silent fall-back, because a manual
            override expresses deliberate intent.  Elements that have
            no augmented database fall back to the legacy pot1/coeff1
            files (with a warning when -pot was requested).

-modpot     Modify the potential for the element specified by ELEM so that
            the minimum value is MIN, the maximum value is MAX, and the
            number of terms is NTERMS.  Note that this option can only be
            applied to one element as the program is presently written.

-scfkp      Specify the mesh of k-points to be used for the SCF calculation.
            The three parameters are the size of the mesh in the a, b, and c
            directions.  (e.g. 2 2 2 would produce 8 kpoints before symmetry
            reductions, and 2 3 4 would produce 24 kpoints before symmetry
            reductions.)  This applies to the primary SCF programs (setup and
            main) and also to any subroutines run within the SCF stage (e.g.
            dos or bond).  Please note that most of the time things like dos
            or bond are automatically run in the post-SCF stage where a
            larger number of kpoints are typically used.  One further
            important note about the gamma point:  to request the single
            k-point at the origin (gamma, 0 0 0), give a mesh of 0 0 0.
            The program then runs faster because all integral matrices are
            real with no imaginary component.  A mesh of 1 1 1 is a
            GENERAL single-point request, not the gamma sentinel: it runs
            with the general complex matrices, and because a shift is
            meaningless on an axis with one point the program drops it
            and samples the origin -- the same k-point, but without the
            real-arithmetic routing.  If no kpoint definition is given
            then 1 general kpoint is used.

-pscfkp     Same as -scfkp except that it applies to the post-SCF
            calculations (band, bond, dos, optc).  NOTE that sybd will
            choose kpoints given by the path associated with the crystalline
            cell or the -sybdpath parameter if it was given to request an
            explicit path.

-kp         Apply the same kpoint selection to the SCF and post-SCF kpoints.

-scfkpd     Specify the k-point volume density for the SCF
            calculation as a single number (kpoints per unit
            reciprocal-space volume, in Bohr^-3).  The total
            kpoint count will be density * V_BZ, distributed
            as uniformly as possible across the three axes.
            Instead of giving explicit mesh dimensions, the
            program writes a style-code-2 k-point file and
            lets Imago compute the per-axis mesh counts from
            the reciprocal cell geometry at runtime.

-pscfkpd    Same as -scfkpd but for the post-SCF calculations
            (band, bond, dos, optc).

-kpd        Apply the same k-point volume density to both SCF
            and post-SCF.  If any density option is given,
            density mode is used for both groups (an unset
            group defaults to density 1).  Density options
            are mutually exclusive with explicit mesh options
            (-kp, -scfkp, -pscfkp); if both are given,
            density mode wins and a warning is printed.  A
            density of 0 is the gamma sentinel: it requests
            the single k-point at the origin (0 0 0) with no
            shift, exactly like a mesh of -kp 0 0 0, and runs
            on the faster real (gamma) executable.

-scfkpint   Select the k-point integration method for the SCF
            calculation.  M is an integer: 0 = Gaussian/histogram
            (default), 1 = LAT (linear analytic tetrahedron).
            Higher integers are reserved for future methods.
            This value is written into the KPOINT_INTG_CODE field
            of the k-point input file.  Works with both mesh mode
            (-kp) and density mode (-kpd).

-pscfkpint  Same as -scfkpint but for post-SCF calculations
            (band, bond, dos, optc).

-kpint      Apply the same integration method to both SCF and
            post-SCF.  Per-group flags (-scfkpint, -pscfkpint)
            override this if also given.

-kpshift    Force a specific shift to the kpoint mesh by the given fractional
            a, b, c amounts.  A gamma group (-kp 0 0 0 / -kpd 0) ignores
            this shift, since its single k-point is fixed at the origin.

-printbz    Create an additional file as part of the input containing a
            description of the Brillouin zone suitable for importing in a
            Python script.  The two required options are an integer
            identifying which Brillouin zone to print and a scale factor
            that causes the size of the Brillouin zone to be scaled.

-converg    Set the SCF convergence limit for this run, overriding the
            value otherwise sourced from the rc file (converg_main).
            This is the limit on the change of the potential within
            one SCF iteration, in Hartree.

-convergenergy   Set a limit on the change of the total energy from
            one SCF iteration to the next, in Hartree.
-convergdensity  Set a limit on the change of the valence density from
            one SCF iteration to the next, measured on the real-space
            meshes around the atoms, in electrons per cubic Bohr.
-convergspin     Set a limit on the change of the magnetic moments (of
            the cell and of each type) from one SCF iteration to the
            next.
            Each of these three measures is printed for every SCF
            iteration whatever its limit.  A limit of 0.0, the default
            (rc file: converg_energy_main, converg_density_main,
            converg_spin_main), means that the measure is reported but
            nothing is required of it.  A limit above zero must be met,
            together with every other limit above zero, before the SCF
            cycle is called converged.

-xccode     Set the exchange correlation code.  A code names one row of
            the table $IMAGO_DATA/xc_code.dat, and each row is one
            permitted combination of exchange-correlation functional, spin
            polarization and relativistic corrections.  This one option
            therefore makes all three choices; read the table to find the
            code of the combination you want.  If the code you give is not
            in the table, makeinput stops and prints the table.
            A code whose row has Rel = 1 asks for a scalar-relativistic
            calculation.  Two corrections are added: the mass-velocity
            term (the relativistic change of the kinetic energy) and the
            Darwin term (a correction to the potential that s-type
            electrons feel at each nucleus).  The core electrons and the
            basis functions remain those of a non-relativistic atomic
            calculation, and spin-orbit coupling is not included.

-xcmesh     Define the construction of the real space mesh for sampling the
            charge density for the exchange correlation evaluation.  The mesh
            is spherical and atom centered.  Sub-options:
              -numvect    Number of radial sample vector directions.
              -weight     Weighting of points within/outside a radial cutoff.
              -samp       Distribution of points along the vector directions:
                          in-sampling, out-sampling, and spacing.  Each
                          radius along a direction is the one before it
                          times the spacing, so a spacing nearer 1 gives
                          more points.  The default spacing is 0.8 for a
                          functional of the density alone and 0.9 for a
                          functional that also uses the gradient of the
                          density (see -xccode); a spacing given here is
                          used for either.

-target     Consider a point given either by an x,y,z location (-atxyz), an
            a,b,c location (-atabc), or an atom number (-atom).  Then the
            atoms either in or out of the zone (sphere of given -sphere
            radius) will be considered in terms of their -operand
            (species, type, reduce) and will be grouped by their -relate
            relation (alike or diff).  If the reduce operand is given then
            this target is used as a selecting tool for a reduce call.

-block      Functions just like the -target option except that the area is
            defined like a slab or block of the system using -abc to specify
            from/to values for each lattice direction.  Note that it is
            possible to use the letters 'a', 'b', or 'c' in the place of
            actual numbers when one wants the block "To" value to be the
            maximum.  (e.g. "-abc 0 a 0 b 0 c" would include the entire
            cell.)

-reduce     Collect information about each atom in order to group all the
            atoms based on the similarity of the information.  A group is
            defined by a series of spherical shells (levels), what neighbor
            atoms are in the shells, and what the distance is to each shell
            from the center.  Parameters can be adjusted to determine the
            number of shells (-level), the thickness of the shells (-thick),
            a maximum cutoff radius (-cutoff), and a distance threshold for
            comparing the same shell number from different atoms (-tolerance).
            The basic idea is to find the nearest atom to the current atom,
            define a shell of a given thickness and record what atoms are in
            that shell.  Then repeat (reduceLevel) times with the next
            nearest atom outside the shell.  Once all the shells have been
            defined for each atom, the results are compared in terms of the
            atoms in each shell and the shell distances.  This grouping
            method is not at all defined by boundaries and so does not have
            in and out -zone parameters.  It will also not have the ability
            to make grouping dissimilar (e.g. it will not find a group of
            atoms that are similar and then make them all different).  This
            method will only work to make species out of elements, and will
            not make types out of species.  It can be applied differently to
            different groups of atoms via -selection.

-xanes      Instead of generating one set of input files, make one set for
            each of the atomic species or listed xanes atoms in the system.
            Each input file set will be different in that a xanes atom of
            the current input file set will have the core orbitals included
            in the calculation, and the atoms within a given radius (default
            3.50 A) of the xanes atom will all have different types.
            Sub-options:
              -sphere     Radius around the target atom.
              -atom       List of target atom numbers (supports N..M ranges).

-sybdpath   Specify the type of cell and particular path to be used in the
            symmetric band calculation (SYBD).  You should be consistent with
            the actual cell type or you will get a warning (even though it
            will still allow you to create the input files).  The valid
            options are present in the $IMAGO_DATA/sybdDB directory.  Simply
            specify one of those names as the sybdPath.

-statefactor
            Select the number of states to calculate as a multiple of the
            number of valence electrons.  Default: 2.5.

-pdb        Generate a PDB (Protein Data Bank) crystal structure file.

-cif        Generate a CIF (Crystallographic Interchange Format) structure
            file.  This format allows for greater numbers of species for each
            atom and is the preferred method.

-basisVis   Ask the contract program to produce files in the .inputTemp
            directory for visualizing the complete atomic orbital basis.  The
            files are numerical data of the radial part of the basis
            functions, and a set of POVRay scene files (one for each type of
            atomic orbital in the system).

-nocore     Include core orbitals in the valence (no orthogonalization).
            This causes the basis functions that are normally orthogonalized
            out of the problem to instead be included as part of the list of
            valence basis functions so that they are also part of the SCF
            process.  This allows one to compute the core energy eigenvalues.
            If this option is not given, then basis functions that are
            designated as "core" will be orthogonalized out of the
            eigenvalue problem.

-emu        Generate EMU configuration files.

-slurm      Specify parameters for the slurm submission script.
            Sub-options:
              -p    Partition name.
              -a    Account to charge.
              -t    Wall time (HH:MM:SS).
              -m    Memory (e.g. 10G).
              -n    Number of CPUs.
              -N    Number of nodes.


DEFAULTS
========

  -subbasis:     No substitutions are done by default.
  -subpot:       No substitutions are done by default.
  -modpot:       No potentials are modified by default.
  -pot:          The default-tagged entry for each element.
  -basisdb:      $IMAGO_DATA/atomicBDB
  -potdb:        $IMAGO_DATA/atomicPDB
  -scfkp:        One general kpoint is used for all SCF calculations.
  -pscfkp:       One general kpoint is used for all post-SCF calculations.
  -kp:           One general kpoint is used for all SCF and post-SCF calcs.
  -scfkpd:       No density-based SCF k-points by default.
  -pscfkpd:      No density-based post-SCF k-points by default.
  -kpd:          No density-based k-points by default.
  -scfkpint:     Gaussian/histogram (0) by default.
  -pscfkpint:    Gaussian/histogram (0) by default.
  -kpint:        Gaussian/histogram (0) by default.
  -kpshift:      Use the default shift for each lattice type.
  -printbz:      Use the first Brillouin zone and no scaling.
  -reduce:       Off by default.  Sub-parameter defaults:
                   level=2, thick=0.1 A, cutoff=4.0 A, operand=species,
                   tolerance=0.05, selection=0 (all atoms).
  -target:       Off by default.  Sub-parameter defaults:
                   zone=in, operand=species, relation=diff, radius=3.50 A.
                   The location is undefined.
  -block:        Off by default.  Sub-parameter defaults:
                   zone=in, operand=species, relation=diff.
                   The area is undefined.
  -xanes:        Off by default (one set of input files).
                   Default radius=3.50 A.  Atoms chosen 1 from each species.
  -converg:      SCF convergence limit taken from the rc file
                   (converg_main) unless overridden.
  -convergenergy, -convergdensity, -convergspin:
                 0.0 (reported, not required) unless the rc file
                   (converg_energy_main, converg_density_main,
                   converg_spin_main) or the option says otherwise.
  -xccode:       100 (Wigner interpolation method, not spin polarized,
                   not relativistic).
  -xcmesh:       numvect=100, weights=0.5/0.5, in_samp=0.1, out_samp=3.5,
                   spacing=0.8 for a functional of the density alone and
                   0.9 for one that also uses the gradient of the density.
  -statefactor:  2.5
  -pdb:          No PDB file generated.
  -cif:          No CIF file generated.
  -basisVis:     No visualization files generated.
  -nocore:       Core orbitals are orthogonalized out (default behavior).
  -slurm:        partition=rulisp-lab, account=rulisp-lab,
                   time=00:60:00, memory=10G, ranks=1, nodes=0
                   (nodes=0 derives the node count from ranks and
                   the site cores_per_node).

Defaults are given in ./makeinputrc.py or $IMAGO_RC/makeinputrc.py.
"""

        parser = ap.ArgumentParser(
            prog=prog_name,
            formatter_class=ap.RawDescriptionHelpFormatter,
            description=description_text,
            epilog=epilog_text,
        )

        self._add_parser_arguments(parser)
        return parser

    def _add_parser_arguments(self, parser):
        """Register every CLI flag with argparse.

        Each argument's help string provides a concise summary.  For the full
        explanation of every option (including sub-options, interactions, and
        physics context), see the epilog printed by ``-h`` or the module
        docstring at the top of this file.
        """

        # ---- Database paths ----
        # The -basisdb option allows the user to supply the location of
        # another atomic basis functions database.  The default value is
        # $IMAGO_DATA/atomicBDB.  The database may be of either kind: one
        # that holds inputs to the contract program, or one that holds
        # finished basis files made by interFit.py.  makeinput recognizes
        # the kind from the contents of the element directories.
        parser.add_argument("-basisdb", dest="basisdb", type=str,
                            default=None,
                            help="Path to alternate atomic basis function "
                                 "database.  Default: $IMAGO_DATA/atomicBDB."
                                 "  The database holds one directory per "
                                 "element, with either inputs to the "
                                 "contract program (contract1_<element>) "
                                 "or a finished fitted basis "
                                 "(<element>.wf, used as it is).  The two "
                                 "kinds are never mixed: every element of "
                                 "the structure must come from the one "
                                 "database.")
        # The -potdb option allows the user to supply the location of
        # another potential function database.  The default value is
        # $IMAGO_DATA/atomicPDB.
        parser.add_argument("-potdb", dest="potdb", type=str,
                            default=None,
                            help="Path to alternate atomic potential function "
                                 "database.  Default: $IMAGO_DATA/atomicPDB.")

        # ---- Potential modification ----
        # The -modpot option adjusts the potential for a single element,
        # re-defining it with a new min/max alpha range and term count.
        # Only one element can be modified per invocation.
        parser.add_argument("-modpot", dest="modpot", nargs=4,
                            metavar=("ELEM", "MIN", "MAX", "NTERMS"),
                            default=None,
                            help="Modify potential for ELEM with new Gaussian "
                                 "alpha range [MIN, MAX] and NTERMS terms.  "
                                 "Only one element can be modified.")

        # ---- Basis / potential substitution (repeatable) ----
        # The -subbasis option substitutes an alternate basis definition.
        # If OUT is an element name (e.g. si) all atoms of that element are
        # substituted; if OUT is a species tag (e.g. si1) only that species
        # is substituted.  Example: "-subbasis b 2" uses contract2.dat
        # instead of contract1.dat for all boron.  Repeatable.
        parser.add_argument("-subbasis", dest="subbasis", nargs=2,
                            metavar=("OUT", "IN"), action="append",
                            default=None,
                            help="Substitute basis: replace OUT with IN.  "
                                 "OUT can be an element (si) or species "
                                 "(si1).  Repeatable.")
        # The -subpot option behaves identically to -subbasis but
        # substitutes the potential instead of the basis.  Repeatable.
        parser.add_argument("-subpot", dest="subpot", nargs=2,
                            metavar=("OUT", "IN"), action="append",
                            default=None,
                            help="Substitute potential: replace OUT with IN.  "
                                 "Same semantics as -subbasis.  Repeatable.")
        # The -pot option is the manual override for the augmented
        # per-element potential database (DESIGN 5.6).  When an
        # element carries an s_gaussian_pot.toml file, LABEL selects
        # which named entry to use uniformly across the structure;
        # without -pot the database's default-tagged entry is used.
        # LABEL must exist in every augmented database it is applied
        # to (a missing label is a hard error -- a deliberate
        # override must not silently fall back).  See PSEUDOCODE
        # 11.3.0 for the reduced (no-matcher) selection flow.
        parser.add_argument("-pot", dest="pot", type=str,
                            default=None, metavar="LABEL",
                            help="Manual potential-entry override.  Apply "
                                 "the named entry LABEL from each element's "
                                 "augmented potential database uniformly "
                                 "across the structure.  Optional; defaults "
                                 "to each database's default-tagged entry.")
        # -nofingerprint opts out of environment-fingerprint
        # matching for the whole run (DESIGN 5.6.5).  Matching is
        # on by default and is the C93 behavior: every species,
        # however it was grouped, is matched against the element's
        # stored fingerprints.  This flag turns that off.
        parser.add_argument(
            "-nofingerprint", dest="no_fingerprint",
            action="store_true", default=False,
            help="Disable environment-fingerprint potential "
                 "matching.  By default every species is matched "
                 "against its element's stored fingerprints and "
                 "takes the nearest entry within the similarity "
                 "floor; with this flag every species takes its "
                 "database's default-tagged entry instead.  A "
                 "-pot override still takes precedence.  Optional; "
                 "defaults to fingerprint matching enabled.")

        # ---- K-points ----
        # The -scfkp option specifies the k-point mesh for SCF calculations.
        # A B C are the mesh dimensions along the a, b, c lattice directions.
        # A mesh of 0 0 0 is the gamma sentinel: a single k-point at the
        # origin with no shift, which runs faster (real-only integral
        # matrices).  A mesh of 1 1 1 is a general single-point request:
        # it also lands at the origin (a shift is dropped on a one-point
        # axis) but runs on the general executable.  If not given, 1
        # general kpoint is used.
        parser.add_argument("-scfkp", dest="scfkp", nargs=3, type=int,
                            metavar=("A", "B", "C"), default=None,
                            help="SCF k-point mesh dimensions.  0 0 0 = "
                                 "gamma point (faster, real matrices); "
                                 "1 1 1 = one general point (also at "
                                 "the origin, complex matrices).")
        # The -pscfkp option is the same as -scfkp but applies to post-SCF
        # calculations (band, bond, dos, optc).  SYBD uses its own path.
        parser.add_argument("-pscfkp", dest="pscfkp", nargs=3, type=int,
                            metavar=("A", "B", "C"), default=None,
                            help="Post-SCF k-point mesh dimensions.  Same "
                                 "semantics as -scfkp but for band/bond/"
                                 "dos/optc.")
        # The -kp option applies the same mesh to both SCF and post-SCF.
        parser.add_argument("-kp", dest="kp", nargs=3, type=int,
                            metavar=("A", "B", "C"), default=None,
                            help="K-point mesh for both SCF and post-SCF.")
        # The -scfkpd option specifies a k-point volume
        # density for the SCF calculation.  The value is
        # the number of kpoints per unit reciprocal-space
        # volume (Bohr^-3).  Total kpoints = D * V_BZ.
        # Imago distributes them as uniformly as possible
        # across the three axes at runtime.
        parser.add_argument(
            "-scfkpd", dest="scfkpd", type=float,
            metavar="D", default=None,
            help="SCF k-point volume density "
                 "(kpoints/Bohr^-3).  Total kpoints "
                 "= D * V_BZ.")
        # The -pscfkpd option is the same but for post-SCF.
        parser.add_argument(
            "-pscfkpd", dest="pscfkpd", type=float,
            metavar="D", default=None,
            help="Post-SCF k-point volume density.  "
                 "Same semantics as -scfkpd but for "
                 "band/bond/dos/optc.")
        # The -kpd option sets the same density for both
        # SCF and post-SCF.  Density options are mutually
        # exclusive with explicit mesh options.  A density
        # of 0 is the gamma sentinel (same as -kp 0 0 0).
        parser.add_argument(
            "-kpd", dest="kpd", type=float,
            metavar="D", default=None,
            help="K-point volume density for both "
                 "SCF and post-SCF (kpoints/Bohr^-3)."
                 "  0 = gamma point.  Mutually "
                 "exclusive with -kp/-scfkp/-pscfkp.")
        # The -scfkpint option selects the k-point
        # integration method for the SCF calculation.
        # 0 = Gaussian/histogram (default), 1 = LAT
        # (linear analytic tetrahedron).  Higher integers
        # are reserved for future methods.  This value is
        # written into the KPOINT_INTG_CODE field of the
        # k-point input file.
        parser.add_argument(
            "-scfkpint", dest="scfkpint", type=int,
            metavar="M", default=None,
            help="SCF k-point integration method.  "
                 "0 = Gaussian (default), 1 = LAT.")
        # The -pscfkpint option is the same but for
        # post-SCF calculations.
        parser.add_argument(
            "-pscfkpint", dest="pscfkpint", type=int,
            metavar="M", default=None,
            help="Post-SCF k-point integration method."
                 "  Same semantics as -scfkpint but "
                 "for band/bond/dos/optc.")
        # The -kpint option sets the same integration
        # method for both SCF and post-SCF.
        parser.add_argument(
            "-kpint", dest="kpint", type=int,
            metavar="M", default=None,
            help="K-point integration method for both "
                 "SCF and post-SCF.  0 = Gaussian "
                 "(default), 1 = LAT.")
        # How many of a grid box's four long diagonals the tetrahedron
        # decomposition cuts along.  Only meaningful with -kpint 1.
        parser.add_argument(
            "-scftetradiag", dest="scftetradiag", type=int,
            metavar="N", default=None,
            help="Tetrahedron diagonals per grid box for "
                 "the SCF k-point mesh.  4 = cut every "
                 "box all four ways and average (default), "
                 "1 = cut one way only, which is cheaper "
                 "and sound when only totals are wanted.  "
                 "Used only with LAT integration.")
        parser.add_argument(
            "-pscftetradiag", dest="pscftetradiag", type=int,
            metavar="N", default=None,
            help="Tetrahedron diagonals per grid box for "
                 "the post-SCF k-point mesh.  4 = all four "
                 "and average (default), 1 = one only.  "
                 "Used only with LAT integration.")
        parser.add_argument(
            "-tetradiag", dest="tetradiag", type=int,
            metavar="N", default=None,
            help="Tetrahedron diagonals per grid box for "
                 "both SCF and post-SCF.  4 = all four and "
                 "average (default), 1 = one only.  Used "
                 "only with LAT integration.")
        # How finely the optical response is resolved by direction.
        parser.add_argument(
            "-optcdir", dest="optcdir", type=int,
            metavar="D", default=None,
            help="Direction resolution of the TOTAL optical "
                 "spectra.  0 = the direction average alone, "
                 "1 = x, y and z separately (default), "
                 "2 = the full symmetric tensor.")
        parser.add_argument(
            "-poptcdir", dest="poptcdir", type=int,
            metavar="D", default=None,
            help="Direction resolution of the PARTIAL optical "
                 "spectra.  Same codes as -optcdir; default 1.  "
                 "Set separately because the partial store grows "
                 "as the square of the number of partials and is "
                 "the first thing to exhaust memory on a large "
                 "system, so 0 here with 2 for the totals is a "
                 "sensible combination.")
        # Turn off the point-group averaging of atom-resolved LAT results.
        parser.add_argument(
            "-nolatsym", dest="nolatsym", action="store_true",
            default=False,
            help="Do not average atom-resolved LAT results "
                 "over the point group.  The averaging is "
                 "on by default and is what makes "
                 "symmetry-equivalent atoms come out equal; "
                 "turning it off exposes the residual "
                 "asymmetry and is meant for diagnosis.")
        # The -kpshift option forces a specific fractional shift on the
        # k-point mesh.
        parser.add_argument("-kpshift", dest="kpshift", nargs=3, type=float,
                            metavar=("A", "B", "C"), default=None,
                            help="Fractional shift applied to the k-point "
                                 "mesh in a, b, c.")
        # The -printbz option writes a Brillouin zone description file.
        # BZ is the zone index; SCALE is a visualization scale factor.
        parser.add_argument("-printbz", dest="printbz", nargs=2,
                            metavar=("BZ", "SCALE"), default=None,
                            help="Write a BZ description file.  BZ = zone "
                                 "index, SCALE = visualization scale factor.")

        # ---- Exchange correlation ----
        # The -xccode option names one row of $IMAGO_DATA/xc_code.dat.
        # Each row is one permitted combination of functional, spin
        # polarization and relativistic corrections, so this single
        # option makes all three choices (see read_xc_table).  Default
        # is 100 (Wigner interpolation).
        parser.add_argument("-xccode", dest="xccode", type=int, default=None,
                            help="Exchange-correlation code: one row of "
                                 "$IMAGO_DATA/xc_code.dat, which lists "
                                 "each permitted combination of "
                                 "functional, spin polarization and "
                                 "relativistic corrections.  A code that "
                                 "is not in the table prints the table.  "
                                 "Default: 100 (Wigner, not spin "
                                 "polarized, not relativistic).")
        # The -xcmesh flag enables the XC mesh sub-options below.  The mesh
        # is spherical and atom-centered, used for sampling the charge
        # density for exchange-correlation evaluation.
        parser.add_argument("-xcmesh", dest="xcmesh", action="store_true",
                            default=False,
                            help="Enable XC real-space mesh construction.  "
                                 "The mesh is spherical and atom-centered.")
        # The -numvect sub-option sets the number of radial sample vector
        # directions in the XC mesh.  Default: 100.
        parser.add_argument("-numvect", dest="numvect", type=int, default=None,
                            help="Number of radial sample vectors for the XC "
                                 "mesh.  Default: 100.")
        # The -weight sub-option sets the weighting of XC mesh points
        # inside (IN) and outside (OUT) a radial cutoff.  Default: 0.5, 0.5.
        parser.add_argument("-weight", dest="weight", nargs=2, type=float,
                            metavar=("IN", "OUT"), default=None,
                            help="XC mesh weights inside/outside radial "
                                 "cutoff.  Default: 0.5 0.5.")
        # The -samp sub-option defines the distribution of XC mesh points
        # along the vector directions: in-sampling, out-sampling, spacing.
        # Defaults: 0.1, 3.5, and a spacing of 0.8 for a functional of
        # the density alone or 0.9 for a functional that also uses the
        # gradient of the density (reconcile() makes the choice from
        # the table of codes).
        parser.add_argument("-samp", dest="samp", nargs=3, type=float,
                            metavar=("IN", "OUT", "SPACING"), default=None,
                            help="XC mesh sampling: in-rate, out-rate, "
                                 "spacing.  Default: 0.1 3.5 0.8 for a "
                                 "functional of the density alone; "
                                 "0.1 3.5 0.9 for a functional that "
                                 "also uses the gradient of the "
                                 "density.")

        # ---- SCF execution ----
        # The -converg option pins the SCF convergence limit for
        # this build.  makeinput normally sources the limit from the
        # rc file's converg_main; supplying -converg overrides that
        # for a single run, letting a caller (the initial-potential
        # database builder) fix a per-solid threshold.  It threads
        # structurally just like -xccode above: a float whose default
        # is None, taken to mean "fall back to the rc value", and
        # whose supplied value is written into imago.dat as the SCF
        # convergence criterion.
        parser.add_argument(
            "-converg", dest="converg", type=float, default=None,
            help="SCF convergence limit for this run.  Overrides the "
                 "rc converg_main default when supplied.")
        # Three further limits, each on how much something changes
        # from one SCF iteration to the next: the total energy, the
        # valence density, and the magnetic moments.  The engine
        # prints all three measures for every iteration regardless.
        # A limit of zero means the measure is reported and nothing
        # is required of it; a limit above zero joins the potential's
        # limit in deciding when the cycle has converged.  Each
        # threads exactly like -converg: None means "use the rc
        # value", and the rc value defaults to 0.0.
        parser.add_argument(
            "-convergenergy", dest="converg_energy", type=float,
            default=None,
            help="Limit on the change of the total energy between "
                 "SCF iterations (Hartree).  Default: the rc "
                 "converg_energy_main value, which is 0.0 "
                 "(reported, not required).")
        parser.add_argument(
            "-convergdensity", dest="converg_density", type=float,
            default=None,
            help="Limit on the change of the valence density "
                 "between SCF iterations (electrons per cubic "
                 "Bohr).  Default: the rc converg_density_main "
                 "value, which is 0.0 (reported, not required).")
        parser.add_argument(
            "-convergspin", dest="converg_spin", type=float,
            default=None,
            help="Limit on the change of the magnetic moments of "
                 "the cell and of each type between SCF "
                 "iterations.  Default: the rc converg_spin_main "
                 "value, which is 0.0 (reported, not required).")
        # The -thermsmear option pins the thermal (electronic)
        # smearing sigma for this build.  makeinput normally sources
        # the sigma from the rc file's therm_smear_main; supplying
        # -thermsmear overrides that for a single run.  It threads
        # structurally just like -converg above: a float whose
        # default is None, taken to mean "fall back to the rc
        # value", and whose supplied value is written into the
        # THERMAL_SMEARING_SIGMA field of imago.dat.  The sigma is an
        # electron-volt broadening applied at the Fermi level during
        # the SCF; a small width (e.g. 0.1 eV) eases convergence for
        # metals, while insulators are usually run with no smearing.
        parser.add_argument(
            "-thermsmear", dest="thermsmear", type=float,
            default=None,
            help="Thermal smearing sigma (eV) for this run.  "
                 "Overrides the rc therm_smear_main default when "
                 "supplied.")

        # ---- Target / Block / Reduce (repeatable) ----
        # These three options implement the atom-grouping schemes described
        # in the module docstring.  Each can be given multiple times on the
        # command line; they are applied in the order given.  Sub-options
        # are collected as a token list and parsed in reconcile().

        # The -target option groups atoms based on proximity to a specific
        # point (atom site, xyz, or abc coordinates).  Sub-options:
        #   -atom N        Target atom number N.
        #   -atxyz X Y Z   Target at Cartesian coordinates.
        #   -atabc A B C   Target at fractional coordinates.
        #   -sphere R      Radius of influence (default 3.50 A).
        #   -zone in|out   Consider atoms inside or outside the sphere.
        #   -operand X     Group by species, type, or reduce.
        #   -relate X      Make atoms alike or diff within the zone.
        parser.add_argument("-target", dest="target", action="append",
                            nargs=ap.REMAINDER, default=None,
                            help="Target grouping: group atoms near a point.  "
                                 "Sub-opts: -atom/-atxyz/-atabc, -sphere, "
                                 "-zone, -operand, -relate, name=NAME (label "
                                 "the sphere region for a later -reduce "
                                 "scope=).  Repeatable.")
        # The -block option groups atoms within a 3D slab defined by
        # from/to values along each lattice direction.  Sub-options:
        #   -abc fromA toA fromB toB fromC toC
        #   -zone in|out
        #   -operand species|type
        #   -relate alike|diff
        # Letters 'a', 'b', 'c' can replace numeric "to" values to mean
        # the full lattice extent in that direction.
        parser.add_argument("-block", dest="block", action="append",
                            nargs=ap.REMAINDER, default=None,
                            help="Block grouping: group atoms in a 3D slab.  "
                                 "Sub-opts: -abc, -zone, -operand, -relate, "
                                 "name=NAME (label the slab region for a "
                                 "later -reduce scope=).  Repeatable.")
        # The -reduce option groups atoms by local-environment similarity
        # using concentric spherical shells.  Sub-options:
        #   -level N        Number of neighbor shells (default 2).
        #   -thick T        Shell thickness in Angstroms (default 0.1).
        #   -cutoff C       Max radius in Angstroms (default 4.0).
        #   -operand X      species (default) or type.
        #   -tolerance D    Distance match threshold in Ang (default 0.05).
        #   -selection S    Atom subset (0=all, default).
        #   scope=NAME      Regroup only atoms inside the named -target/
        #                   -block region; scope=~NAME regroups only those
        #                   outside it.  Default: the whole structure.
        # This method only makes species out of elements (not types out of
        # species).  It has no zone/relation parameters.
        parser.add_argument("-reduce", dest="reduce", action="append",
                            nargs=ap.REMAINDER, default=None,
                            help="Reduce grouping: group by local-environment "
                                 "similarity.  Sub-opts: -level, -thick, "
                                 "-cutoff, -operand, -tolerance, -selection, "
                                 "scope=NAME/scope=~NAME (restrict to a named "
                                 "region).  Repeatable.")

        # ---- XANES ----
        # The -xanes option causes the script to generate one set of input
        # files for each target atom (one from each species by default, or
        # explicitly listed atoms).  Each set differs in that the target
        # atom has core orbitals included and nearby atoms get unique types.
        # Sub-options:
        #   -sphere R       Radius for unique-type assignment (default 3.50 A).
        #   -atom N [M..]   Specific target atom numbers (supports N..M ranges).
        parser.add_argument("-xanes", dest="xanes", nargs=ap.REMAINDER,
                            default=None,
                            help="Generate per-atom XANES input file sets.  "
                                 "Sub-opts: -sphere R, -atom N [M..].  "
                                 "Default radius 3.50 A.")

        # ---- SYBD path ----
        # The -sybdpath option specifies which reciprocal-space path to use
        # for the symmetric band structure (SYBD) calculation.  Valid names
        # are directories in $IMAGO_DATA/sybdDB.  Should be consistent with
        # the actual cell type.
        parser.add_argument("-sybdpath", dest="sybdpath", type=str,
                            default=None,
                            help="Name of the symmetric band path (from "
                                 "$IMAGO_DATA/sybdDB).  Must match the "
                                 "actual cell type.")

        # ---- Misc flags ----
        # The -statefactor option controls how many states to calculate:
        # num_states = statefactor * num_valence_electrons.  Default: 2.5.
        parser.add_argument("-statefactor", dest="statefactor", type=float,
                            default=None,
                            help="State factor: num_states = factor * "
                                 "num_valence_electrons.  Default: 2.5.")
        # The -charge option asks for a cell whose electrons do not
        # balance its nuclei: an ion, or a defect in a charge state.
        # The sign is the one written on an ion: -charge 1 is a cell
        # that has LOST one electron.  The electron count written to
        # imago.dat is lowered by the charge, and the charge itself is
        # written beside it, so that the engine can confirm that the
        # count it reads is the one that was asked for.  The sums over
        # the lattice that give the electrostatic potential exist only
        # for a neutral cell, so the engine completes a charged cell
        # with a uniform background of the opposite charge.
        parser.add_argument("-charge", dest="charge", type=int,
                            default=None,
                            help="Net charge of the cell in units of the "
                                 "proton charge: 1 removes one electron, "
                                 "-1 adds one.  The engine completes a "
                                 "charged cell with a uniform background "
                                 "of the opposite charge.  Default: 0 (a "
                                 "neutral cell).")
        # The -bfcut option sets the exponent cutoff for negligible
        # Gaussian basis function interactions.  Default: 16.
        parser.add_argument("-bfcut", dest="bfcut", type=float, default=None,
                            help="Basis function interaction cutoff exponent.  "
                                 "Default: 16.")
        # The -escort option sets the exponent cutoff for negligible
        # electrostatic interactions.  Default: 16.
        parser.add_argument("-escort", dest="escort", type=float, default=None,
                            help="Electrostatic interaction cutoff exponent.  "
                                 "Default: 16.")
        # The -loeninput option fills the LOEN_INPUT_DATA block of imago.dat
        # from an explicit parameter set instead of the built-in defaults.
        # It is a plain input-writer flag (it does NOT group atoms): the
        # makegroups.py orchestrator uses it to make the first, ungrouped
        # imago.dat carry the loen parameters of a chosen bispectrum
        # sub_spec (DESIGN 5.10.2), so the descriptor a later loen run
        # computes matches what the database expects.  The six values are
        # given in LOEN-block order: the method code, the angular-momentum
        # pair 2j1 2j2, then max_neigh, cutoff (Bohr), and angleSqueeze.
        parser.add_argument(
            "-loeninput", dest="loeninput", nargs=6, default=None,
            metavar=("CODE", "TWOJ1", "TWOJ2", "MAXNEIGH",
                     "CUTOFF", "ANGLESQUEEZE"),
            help="Fill the LOEN_INPUT_DATA block from six explicit values "
                 "(method code, 2j1, 2j2, max_neigh, cutoff in Bohr, "
                 "angleSqueeze) in LOEN-block order.  The first four are "
                 "integers and the last two are reals.  Default when "
                 "omitted: 1 4 4 50 9.0 0.85, the bispectrum descriptor "
                 "contract values.")
        # The -pdb option generates a PDB (Protein Data Bank) crystal
        # structure file for visualization in external programs.
        parser.add_argument("-pdb", dest="pdb", action="store_true",
                            default=False,
                            help="Generate a PDB crystal structure file.")
        # The -cif option generates a CIF (Crystallographic Interchange
        # Format) structure file.  Preferred over PDB because it supports
        # greater numbers of species per atom.
        parser.add_argument("-cif", dest="cif_flag", action="store_true",
                            default=False,
                            help="Generate a CIF structure file (preferred "
                                 "over PDB; supports more species).")
        # The -basisVis option asks the contract program to produce files
        # in .inputTemp for visualizing the atomic orbital basis: numerical
        # radial data and POVRay scene files for each orbital type.
        parser.add_argument("-basisVis", dest="basis_vis", action="store_true",
                            default=False,
                            help="Generate basis visualization files: "
                                 "numerical radial data + POVRay scenes "
                                 "in .inputTemp/.")
        # The -emu option generates EMU configuration files and skips
        # the standard Imago output.
        parser.add_argument("-emu", dest="emu", action="store_true",
                            default=False,
                            help="Generate EMU configuration files.")
        # The -nocore option includes all core orbitals in the valence
        # (no orthogonalization).  This allows computation of core energy
        # eigenvalues.  Without this flag, "core" basis functions are
        # orthogonalized out of the eigenvalue problem.
        parser.add_argument("-nocore", dest="nocore", action="store_true",
                            default=False,
                            help="Include all core orbitals in the valence "
                                 "(no orthogonalization).  Allows computing "
                                 "core eigenvalues.")

        # ---- Slurm ----
        # The -slurm option specifies parameters for the slurm job
        # submission script.  Sub-options:
        #   -p PARTITION    Partition name (default: rulisp-lab).
        #   -a ACCOUNT      Account to charge (default: rulisp-lab).
        #   -t TIME         Wall time as HH:MM:SS (default: 00:60:00).
        #   -m MEMORY       Memory request (default: 10G).
        #   -n CPUS         Number of CPUs (default: 1).
        #   -N NODES        Number of nodes (default: 1).
        parser.add_argument("-slurm", dest="slurm", nargs=ap.REMAINDER,
                            default=None,
                            help="Slurm submission parameters.  Sub-opts: "
                                 "-p partition, -a account, -t time, "
                                 "-m memory, -n ranks, -N nodes.")

    # ------------------------------------------------------------------
    # Reconcile CLI with rc defaults
    # ------------------------------------------------------------------

    def reconcile(self, args):
        """Merge parsed CLI arguments into the settings object."""

        # Database paths.
        if args.basisdb is not None:
            self.atomic_bdb = args.basisdb
        if args.potdb is not None:
            self.atomic_pdb = args.potdb

        # Potential modification.
        if args.modpot is not None:
            self.mod_pot = 1
            self.mod_element_name = args.modpot[0].lower()
            self.min_mod_term = float(args.modpot[1])
            self.max_mod_term = float(args.modpot[2])
            self.num_mod_terms = int(args.modpot[3])

        # Basis / potential substitutions.
        if args.subbasis is not None:
            for out_val, in_val in args.subbasis:
                self.basis_sub_out.append(out_val)
                self.basis_sub_in.append(in_val)
        if args.subpot is not None:
            for out_val, in_val in args.subpot:
                self.pot_sub_out.append(out_val)
                self.pot_sub_in.append(in_val)

        # Augmented potential-database override (-pot LABEL).
        if args.pot is not None:
            self.pot_override = args.pot

        # Fingerprint matching is enabled by default; -nofingerprint
        # disables precedence 2 for the whole run (DESIGN 5.6.5).
        if args.no_fingerprint:
            self.no_fingerprint = True

        # K-points -- density mode vs. explicit mesh mode.
        # Check whether any density option was given.
        has_density = (args.kpd is not None
                       or args.scfkpd is not None
                       or args.pscfkpd is not None)
        has_mesh = (args.kp is not None
                    or args.scfkp is not None
                    or args.pscfkp is not None)

        if has_density:
            # Density mode is all-or-nothing.  If any
            # density flag is set, both groups use density.
            self.use_kp_density = True
            if has_mesh:
                print("WARNING: Both density (-kpd/"
                      "-scfkpd/-pscfkpd) and explicit "
                      "mesh (-kp/-scfkp/-pscfkp) options "
                      "were given.  Density mode wins; "
                      "explicit mesh options are ignored.")

            # Default density is 1 for any unset group.
            self.kp_density[1] = 1.0
            self.kp_density[2] = 1.0

            # Apply the user's density values.
            if args.kpd is not None:
                self.kp_density[1] = args.kpd
                self.kp_density[2] = args.kpd
            if args.scfkpd is not None:
                self.kp_density[1] = args.scfkpd
            if args.pscfkpd is not None:
                self.kp_density[2] = args.pscfkpd

            # Resolve each group's note.  A density of 0 is the
            # explicit Gamma sentinel for that group: it is not a
            # real density but a request for the single k-point at
            # the origin (0,0,0) with no shift.  Any positive
            # density is genuine density mode.  See DESIGN 3.6.
            for group in (1, 2):
                if self.kp_density[group] == 0:
                    self.kp_gamma[group] = True
                    self.kp_note[group] = "(Gamma)"
                else:
                    self.kp_note[group] = "(Density)"

            # Warn if -printbz was requested; it requires
            # the legacy makeKPoints executable which is
            # no longer called.
            if args.printbz is not None:
                print("NOTE: -printbz is being skipped. "
                      "Brillouin zone visualization "
                      "requires the legacy makeKPoints "
                      "program, which is no longer used.")
        else:
            # Explicit mesh mode (original behavior).  argparse delivers
            # the mesh triples as plain three-element Python lists (e.g.
            # ``[1, 1, 1]``).  The module-wide convention is 1-indexed
            # ``[None, nx, ny, nz]``, so each CLI value is promoted with
            # a ``[None] + ...`` prefix before it is stored.
            if args.kp is not None:
                self.kp_mesh_scf = [None] + list(args.kp)
                self.kp_mesh_pscf = [None] + list(args.kp)
            if args.scfkp is not None:
                self.kp_mesh_scf = [None] + list(args.scfkp)
            if args.pscfkp is not None:
                self.kp_mesh_pscf = [None] + list(args.pscfkp)

            # Resolve each group's Gamma status.  A mesh of "0 0 0"
            # is the explicit Gamma sentinel: the group is written
            # canonically (a 1x1x1 style-code-1 mesh with shift
            # 0 0 0), the one on-disk form that promises Gamma and
            # selects the real-arithmetic executable.  A "1 1 1"
            # request is a *general* single-point mesh: it is
            # written with whatever shift was requested and runs
            # on the general executable, and imago's single-point
            # rule then drops the shift on that lone axis, so the
            # point also lands at the origin -- same sample, but
            # without the routing guarantee.  Zeros may not be
            # mixed with positive counts -- a single zero is almost
            # certainly a typo for the all-zero sentinel.  See
            # DESIGN 3.6.
            for group, mesh in ((1, self.kp_mesh_scf),
                                (2, self.kp_mesh_pscf)):
                counts = mesh[1:4]
                if all(count == 0 for count in counts):
                    self.kp_gamma[group] = True
                    self.kp_note[group] = "(Gamma)"
                elif any(count == 0 for count in counts):
                    sys.exit(
                        "A k-point count of 0 is the Gamma sentinel "
                        "and must be given as '0 0 0'; it cannot be "
                        "mixed with positive counts.")
            if args.printbz is not None:
                print(
                    "NOTE: -printbz is being skipped."
                    " Brillouin zone visualization "
                    "requires the legacy makeKPoints"
                    " program, which is no longer "
                    "used.")

        # K-point integration method.  Apply the combined
        # flag first, then let per-group flags override.
        if args.kpint is not None:
            self.kp_intg_code[1] = args.kpint
            self.kp_intg_code[2] = args.kpint
        if args.scfkpint is not None:
            self.kp_intg_code[1] = args.scfkpint
        if args.pscfkpint is not None:
            self.kp_intg_code[2] = args.pscfkpint

        # Tetrahedron diagonal count, same combined-then-
        # per-group pattern.  Independent per group on
        # purpose: the SCF occupation path is immune to
        # the asymmetry a single diagonal introduces,
        # because its weights are pooled onto each
        # k-point's irreducible representative before
        # anything reads them, so a run may economize
        # there while keeping all four for the post-SCF
        # spectra.  See DESIGN 1.2.
        if args.tetradiag is not None:
            self.tetra_diagonals[1] = args.tetradiag
            self.tetra_diagonals[2] = args.tetradiag
        if args.scftetradiag is not None:
            self.tetra_diagonals[1] = args.scftetradiag
        if args.pscftetradiag is not None:
            self.tetra_diagonals[2] = args.pscftetradiag

        # Symmetrization of atom-resolved results.  The
        # flag turns it OFF, since it is on by default,
        # and it exists for diagnosis: with it off, the
        # residual asymmetry becomes visible rather than
        # being averaged away.  See DESIGN 1.7.
        if args.nolatsym:
            self.symmetrize_lat_partials[1] = 0
            self.symmetrize_lat_partials[2] = 0

        # Direction resolution of the optical spectra, totals and
        # partials set independently.  See DESIGN 13.7.
        if args.optcdir is not None:
            self.cartesian_code_optc = args.optcdir
        if args.poptcdir is not None:
            self.cartesian_code_poptc = args.poptcdir

        # Shift applies to both mesh and density modes.
        if args.kpshift is not None:
            self.kp_shift = (
                f"{args.kpshift[0]} "
                f"{args.kpshift[1]} "
                f"{args.kpshift[2]}")

        # Exchange correlation.
        # The code in use -- the one given with -xccode, or else the
        #   default code of the rc file -- is checked against the table
        #   of codes before it is accepted.  The table lists every
        #   permitted combination of functional, spin polarization and
        #   relativistic corrections, so a code that is not in it asks
        #   for something the Fortran program cannot do; the user is
        #   shown the whole table so that the right code can be picked
        #   from it.  The table is opened in every run, because it also
        #   says whether the code's functional uses the gradient of the
        #   density, and the default spacing of the sample points
        #   depends on that (below).
        imago_data = os.getenv("IMAGO_DATA", "")
        if not imago_data:
            raise MakeinputError(
                "The exchange-correlation code is checked against the "
                "table of codes, but $IMAGO_DATA is not set.")
        xc_table_path = os.path.join(imago_data, "xc_code.dat")
        xc_table_text, codes_in_table, gradient_codes = read_xc_table(
            xc_table_path)
        if args.xccode is not None:
            wanted_code = int(args.xccode)
        else:
            wanted_code = int(self.xc_code)
        if wanted_code not in codes_in_table:
            raise MakeinputError(
                f"Exchange-correlation code {wanted_code} is not in "
                f"{xc_table_path}. The codes available are:\n\n"
                f"{xc_table_text}")
        self.xc_code = wanted_code
        if args.numvect is not None:
            self.num_samp_vectors = args.numvect
        if args.weight is not None:
            self.xc_in_weight = args.weight[0]
            self.xc_out_weight = args.weight[1]
        # The radial spacing of the sample points.  Three numbers given
        #   with -samp are used as given, whatever the functional.
        #   Otherwise the spacing is the rc file's default, of which
        #   there are two: a functional that uses the gradient of the
        #   density takes the finer one, because the fit of its
        #   potential is more sensitive to the spacing.
        if args.samp is not None:
            self.xc_in_samp = args.samp[0]
            self.xc_out_samp = args.samp[1]
            self.xc_spacing_samp = args.samp[2]
        elif wanted_code in gradient_codes:
            self.xc_spacing_samp = self.xc_spacing_samp_gradient

        # SCF execution.  A supplied -converg pins the SCF
        # convergence limit for this run, overriding the rc-sourced
        # converg_main default; an absent option leaves the rc value
        # in place (DESIGN 6.2.10, decision 3).
        if args.converg is not None:
            self.converg_main = args.converg
        # The three further convergence limits follow the same
        # contract: a supplied option overrides the rc-sourced value.
        if args.converg_energy is not None:
            self.converg_energy_main = args.converg_energy
        if args.converg_density is not None:
            self.converg_density_main = args.converg_density
        if args.converg_spin is not None:
            self.converg_spin_main = args.converg_spin

        # A supplied -thermsmear pins the thermal smearing sigma for
        # this run, overriding the rc-sourced therm_smear_main
        # default; an absent option leaves the rc value in place
        # (the same fall-back-to-rc contract as -converg above).
        if args.thermsmear is not None:
            self.therm_smear_main = args.thermsmear

        # Grouping methods: reduce.
        if args.reduce is not None:
            for sub_args in args.reduce:
                self._parse_reduce(sub_args)

        # Grouping methods: target.
        if args.target is not None:
            for sub_args in args.target:
                self._parse_target(sub_args)

        # Grouping methods: block.
        if args.block is not None:
            for sub_args in args.block:
                self._parse_block(sub_args)

        # XANES.
        if args.xanes is not None:
            self.xanes = 1
            self._parse_xanes(args.xanes)

        # SYBD path.
        if args.sybdpath is not None:
            self.sybd_path = args.sybdpath.lower()

        # Misc flags.
        if args.statefactor is not None:
            self.state_factor = args.statefactor
        if args.charge is not None:
            self.net_charge = args.charge
        # A core-hole (XANES) run changes its own electron count while
        #   it runs, and how that combines with a net charge has not
        #   been examined, so the two are refused together.
        if self.net_charge != 0 and self.xanes == 1:
            sys.exit("-charge cannot be combined with -xanes: a "
                     "core-hole run changes its own electron count, "
                     "and the two have not been examined together.")
        if args.bfcut is not None:
            self.bf_cutoff = args.bfcut
        if args.escort is not None:
            self.es_cutoff = args.escort
        if args.loeninput is not None:
            # Six values in LOEN-block order: the first four are integer
            #   (method code, the 2j1/2j2 pair, the neighbor-list cap) and
            #   the last two are real (radial cutoff in Bohr, angular
            #   weighting).  to_loen_input on the matcher side produces
            #   exactly this set (DESIGN 5.10.5), so makegroups can hand
            #   them straight through.
            code, twoj1, twoj2, max_neigh, cutoff, squeeze = args.loeninput
            self.loen_code = int(code)
            self.loen_twoj1 = int(twoj1)
            self.loen_twoj2 = int(twoj2)
            self.loen_max_neigh = int(max_neigh)
            self.loen_cutoff = float(cutoff)
            self.loen_angle_squeeze = float(squeeze)
            # An explicit -loeninput set marks this as a
            #   loen-descriptor build, so the fingerprint match is
            #   suppressed downstream (DESIGN 5.6.5 / 5.10.2).
            self.loen_input_mode = True
        if args.pdb:
            self.pdb = 1
        if args.cif_flag:
            self.cif = 1
        if args.basis_vis:
            self.do_basis_vis = 1
        if args.emu:
            self.emu = 1
        if args.nocore:
            self.no_core = 1

        # Slurm.
        if args.slurm is not None:
            self._parse_slurm(args.slurm)

    # ------------------------------------------------------------------
    # Sub-option parsers for compound flags
    # ------------------------------------------------------------------

    def _parse_reduce(self, tokens):
        """Parse sub-options for one -reduce invocation."""
        from makeinputrc import parameters_and_defaults
        rc = parameters_and_defaults()
        r = {
            "level":     rc["reduce_level"],
            "thick":     rc["reduce_thick"],
            "cutoff":    rc["reduce_cutoff"],
            "op":        rc["reduce_op"],
            "tolerance": rc["reduce_tolerance"],
            "selection": rc["reduce_selection"],
            # Scope restriction (DESIGN 5.6.4): the name of a -target /
            #   -block region to regroup within, None for the whole
            #   structure; scope_complement True regroups OUTSIDE it.
            "scope":            None,
            "scope_complement": False,
        }
        i = 0
        while i < len(tokens):
            tag = tokens[i]
            if tag == "-level":
                i += 1; r["level"] = int(tokens[i])
            elif tag == "-thick":
                i += 1; r["thick"] = float(tokens[i])
            elif tag == "-cutoff":
                i += 1; r["cutoff"] = float(tokens[i])
            elif tag == "-operand":
                i += 1; r["op"] = tokens[i].lower()
            elif tag == "-tolerance":
                i += 1; r["tolerance"] = float(tokens[i])
            elif tag == "-selection":
                i += 1; r["selection"] = int(tokens[i])
            elif tag.startswith("scope="):
                # A single token "scope=NAME" or "scope=~NAME"; the
                #   leading ~ selects the region's complement.
                value = tag[len("scope="):]
                r["scope_complement"] = value.startswith("~")
                r["scope"] = value[1:] if value.startswith("~") else value
            else:
                break
            i += 1
        self.reduces.append(r)
        self.methods.append(("reduce", len(self.reduces) - 1))

    def _parse_target(self, tokens):
        """Parse sub-options for one -target invocation."""
        from makeinputrc import parameters_and_defaults
        rc = parameters_and_defaults()
        t = {
            "radius":   rc["target_radius"],
            "zone":     rc["target_zone"],
            "op":       rc["target_op"],
            "relation": rc["target_relation"],
            "loc":      None,
            "loc_type": None,   # 1=atom, 2=xyz, 3=abc
            "name":     None,   # region name for a later scope= reference
        }
        i = 0
        while i < len(tokens):
            tag = tokens[i]
            if tag == "-atom":
                i += 1; t["loc"] = int(tokens[i]); t["loc_type"] = 1
            elif tag.startswith("name="):
                t["name"] = tag[len("name="):]
            elif tag == "-atxyz":
                t["loc"] = [float(tokens[i+1]), float(tokens[i+2]),
                            float(tokens[i+3])]
                t["loc_type"] = 2; i += 3
            elif tag == "-atabc":
                t["loc"] = [float(tokens[i+1]), float(tokens[i+2]),
                            float(tokens[i+3])]
                t["loc_type"] = 3; i += 3
            elif tag == "-sphere":
                i += 1; t["radius"] = float(tokens[i])
            elif tag == "-zone":
                i += 1; t["zone"] = tokens[i].lower()
            elif tag == "-operand":
                i += 1; t["op"] = tokens[i].lower()
            elif tag == "-relate":
                i += 1; t["relation"] = tokens[i].lower()
            else:
                break
            i += 1
        self.targets.append(t)
        self.methods.append(("target", len(self.targets) - 1))

    def _parse_block(self, tokens):
        """Parse sub-options for one -block invocation."""
        from makeinputrc import parameters_and_defaults
        rc = parameters_and_defaults()
        b = {
            "zone":     rc["block_zone"],
            "op":       rc["block_op"],
            "relation": rc["block_relation"],
            "borders":  None,   # [[from_a,to_a],[from_b,to_b],[from_c,to_c]]
            "name":     None,   # region name for a later scope= reference
        }
        i = 0
        while i < len(tokens):
            tag = tokens[i]
            if tag.startswith("name="):
                b["name"] = tag[len("name="):]
            elif tag == "-abc":
                b["borders"] = [
                    [tokens[i+1], tokens[i+2]],
                    [tokens[i+3], tokens[i+4]],
                    [tokens[i+5], tokens[i+6]],
                ]
                i += 6
            elif tag == "-zone":
                i += 1; b["zone"] = tokens[i].lower()
            elif tag == "-operand":
                i += 1; b["op"] = tokens[i].lower()
            elif tag == "-relate":
                i += 1; b["relation"] = tokens[i].lower()
            else:
                break
            i += 1
        self.blocks.append(b)
        self.methods.append(("block", len(self.blocks) - 1))

    def _parse_xanes(self, tokens):
        """Parse sub-options for -xanes."""
        i = 0
        while i < len(tokens):
            tag = tokens[i]
            if tag == "-sphere":
                i += 1; self.xanes_radius = float(tokens[i])
            elif tag == "-atom":
                i += 1
                while i < len(tokens) and not tokens[i].startswith("-"):
                    tok = tokens[i]
                    if ".." in tok:
                        lo, hi = tok.split("..")
                        self.xanes_atoms.extend(range(int(lo), int(hi) + 1))
                    else:
                        self.xanes_atoms.append(int(tok))
                    i += 1
                continue  # skip the i += 1 at the bottom
            else:
                break
            i += 1

    def _parse_slurm(self, tokens):
        """Parse sub-options for -slurm."""
        i = 0
        while i < len(tokens):
            tag = tokens[i]
            if tag == "-p":
                i += 1; self.partition = tokens[i]
            elif tag == "-a":
                i += 1; self.account = tokens[i]
            elif tag == "-t":
                i += 1; self.time = tokens[i]
            elif tag == "-m":
                i += 1; self.memory = tokens[i]
            elif tag == "-n":
                i += 1; self.ranks = int(tokens[i])
            elif tag == "-N":
                i += 1; self.nodes = int(tokens[i])
            else:
                break
            i += 1

    # ------------------------------------------------------------------
    # Record keeping
    # ------------------------------------------------------------------

    def record_clp(self, argv=None):
        """Append the command line used to the ``command`` file.

        This is a CLI-only side effect (DESIGN 6.3.5): it records the
        literal invocation for the user's later reference and is therefore
        called by the CLI wrapper (``main``), never by the API path, which
        has no meaningful argv.  ``argv`` defaults to ``sys.argv``.
        """
        if argv is None:
            argv = sys.argv
        with open("command", "a") as cmd:
            now = datetime.now()
            formatted_dt = now.strftime("%b. %d, %Y: %H:%M:%S")
            cmd.write(f"Date: {formatted_dt}\n")
            cmd.write("Cmnd:")
            for arg in argv:
                cmd.write(f" {arg}")
            cmd.write("\n\n")


# ---------------------------------------------------------------------------
# File-name constants
# ---------------------------------------------------------------------------

# Directory names.
INPUT_TEMP = ".inputTemp"
INPUTS_DIR = "inputs"

# Names used when the basis database is a fitted one (DESIGN 20,
#   PSEUDOCODE 46.2).  A fitted database holds, in the directory of each
#   element, the finished basis file that the fitter (interFit.py) wrote:
#   <element>.wf, <element>_nocore.wf and the fit record
#   <element>.fit.toml.  makeinput copies them into .inputTemp/ under the
#   prefixed names below, which differ from the contraction route's
#   "contract1_<element>.wf" so that a working directory used first with
#   one kind of database and then with the other cannot pick up a stale
#   file.  The presence of CONTRACT_INPUT_STEM + <element> in an element's
#   directory is the mark of the other kind, a contraction database.
FITTED_PREFIX        = "fitted_"
FITTED_NOCORE_PREFIX = "fitted_nocore_"
BASIS_FILE_EXT       = ".wf"
NOCORE_SUFFIX        = "_nocore"
FIT_RECORD_EXT       = ".fit.toml"
CONTRACT_INPUT_STEM  = "contract1_"
BASIS_RECORD_DIR     = "basis_record"

# File names for Imago input generation.
IMAGO_SKL      = "imago.skl"
IMAGO_FMI      = "imago.fract-mi"
IMAGO_CMI      = "imago.cart-mi"
IMAGO_DAT      = "imago.dat"
POTENTIAL      = "scfV.dat"
KP_SCF         = "kp-scf.dat"
KP_PSCF        = "kp-pscf.dat"
KP_IN_FILE     = "kpSpecs.dat"
KP_OUT_FILE    = "kpSpecs.out"
STRUCTURE      = "structure.dat"
EMU_CONF       = "emu.conf"
PSO_CONF       = "pso.conf"

# Tracking / submission files.
PBS_SUB        = "pbs"
LSF_SUB        = "lsf"
SLURM_SUB      = "slurm"
BASH_SUB       = "bash"
COMMAND_FILE   = "command"
SUMMARY_FILE   = "summary"
MEMORY_FILE    = "memory"
DAT_SKL_MAP    = "datSkl.map"
BATCH_LIST     = "batchList"

# File extensions for structure visualisation.
PDB_EXT        = ".pdb"
CIF_EXT        = ".cif"

# Size of one Imago double-precision number in bytes (set by IMAGO_DOUBLE
# environment variable, default 16 = Fortran COMPLEX*16).
IMAGO_DOUBLE   = int(os.getenv("IMAGO_DOUBLE", "16"))

# XANES edge tags (indexed 0..16).
EDGE_TAGS = [
    "",    "1s_", "2s_", "2p_", "3s_", "3p_", "4s_", "3d_",
    "4p_", "5s_", "4d_", "5p_", "6s_", "4f_", "5d_", "6p_", "7s_",
]

# XANES initial states table: init_xanes_states[n][l] = (first, last).
INIT_XANES_STATES = {
    1: {0: (1, 1)},                                          # 1s
    2: {0: (2, 2),   1: (3, 5)},                             # 2s, 2p
    3: {0: (6, 6),   1: (7, 9),   2: (10, 14)},             # 3s, 3p, 3d
    4: {0: (15, 15), 1: (16, 18), 2: (19, 23), 3: (24, 30)},# 4s-4f
    5: {0: (31, 31), 1: (32, 34), 2: (35, 39)},             # 5s, 5p, 5d
    6: {0: (40, 40), 1: (41, 43)},                           # 6s, 6p
    7: {0: (44, 44)},                                        # 7s
}


# ---------------------------------------------------------------------------
# Environment setup
# ---------------------------------------------------------------------------

def remove_old_input():
    """Delete stale input files from a previous run."""
    for f in [IMAGO_DAT, STRUCTURE, KP_SCF, KP_PSCF]:
        if os.path.exists(f):
            os.remove(f)
    for tag in EDGE_TAGS:
        fname = f"{tag}{POTENTIAL}"
        if os.path.exists(fname):
            os.remove(fname)


def setup_environment(settings):
    """Clean previous outputs, set up directories, resolve database paths."""
    print("      Cleaning up Previous Inputs")
    remove_old_input()

    print("      Initializing Directories")
    os.makedirs(INPUT_TEMP, exist_ok=True)

    # Resolve database paths (may already be set by CLI).
    imago_data = os.getenv("IMAGO_DATA", "")
    if not hasattr(settings, "atomic_bdb"):
        settings.atomic_bdb = os.path.join(imago_data, "atomicBDB")
    if not hasattr(settings, "atomic_pdb"):
        settings.atomic_pdb = os.path.join(imago_data, "atomicPDB")
    settings.sybd_db = os.path.join(imago_data, "sybdDB")
    settings.space_db = os.path.join(imago_data, "spaceDB")


# ---------------------------------------------------------------------------
# Main workflow steps -- stubs to be filled in progressively
# ---------------------------------------------------------------------------

def initialize_cell(settings, sc):
    """Read imago.skl, apply space group and supercell, init species.

    This subroutine reads the imago.skl skeleton input file and initialises
    all the parameters that define the structure.  The StructureControl
    method ``read_input_file`` handles the heavy lifting: parsing the
    skeleton, applying the space group, applying the supercell, creating
    the element list, creating the species data, mapping element numbers,
    and computing implicit information (potential alphas, valence states).

    After the structure is loaded we:
      1. Copy key structural data into the settings object for convenient
         access later (element/species/type IDs, lattice data, etc.).
      2. Initialise the type-ID arrays so that every atom starts with
         type 1 within its species (types may be reassigned later by the
         grouping methods: target, block, reduce, or XANES).
      3. Determine the default symmetric band structure (SYBD) path from
         the space group and lattice type, following the conventions of
         Setyawan and Curtarolo, Comp. Mat. Sci. 49, pp. 299-312 (2010).
      4. Set the default k-point mesh shift based on the lattice type.
      5. Move the space-group scratch files (sginput, sgoutput) into the
         .inputTemp directory so they are preserved with the other
         intermediate files.

    Parameters
    ----------
    settings : ScriptSettings
        The command-line / rc-file settings object.
    sc : StructureControl
        The structure control instance (will be populated by this call).
    """
    from structure_control import PI, BOHR_RAD

    # A small tolerance for floating-point lattice comparisons.
    epsilon = 1e-5

    # Read imago.skl and request to use the species defined in that file.
    # The use_file_species=True flag tells create_species_data to honour
    # the species tags in the skeleton (e.g. si1, si2) rather than
    # collapsing all atoms of each element into a single species.  This
    # preserves the user's explicit type assignments, which may then be
    # further refined by the grouping methods (target, block, reduce).
    sc.read_input_file(IMAGO_SKL, use_file_species=True)

    # ------------------------------------------------------------------
    # Transfer structural data into settings for convenient access.
    # In the Perl version these were global variables; here they live on
    # the settings object so that every downstream function can reach
    # them via the same ``settings`` reference that carries the CLI params.
    # ------------------------------------------------------------------

    # Scalar lattice / space-group metadata.
    settings.num_atoms         = sc.num_atoms
    settings.num_elements      = sc.num_elements
    settings.space_group_name  = sc.space_group_name
    settings.space_group_num   = sc.space_group_num
    settings.space_group_sub_num = sc.space_group_sub_num
    settings.lattice_type      = sc.lattice_type
    settings.do_full_cell      = sc.do_full_cell
    settings.min_pot_alpha     = sc.min_pot_alpha
    settings.max_num_pot_alphas = sc.max_num_pot_alphas
    settings.max_num_atom_alphas = sc.max_num_atom_alphas
    settings.max_num_vale_states = sc.max_num_vale_states

    # Per-atom arrays (1-indexed, index 0 = None).
    # We make copies so that the grouping methods can modify the local
    # versions (especially type IDs) without touching StructureControl.
    settings.atom_element_name = list(sc.atom_element_name)
    settings.atom_element_id   = list(sc.atom_element_id)
    settings.atom_species_id   = list(sc.atom_species_id)

    # Element list (1-indexed).
    settings.element_list = list(sc.element_list)

    # Species counts per element (1-indexed).
    settings.num_species = list(sc.num_species)

    # Initialise type IDs.  Every atom starts as type 1 within its
    # species.  atom_type_id is indexed [file_set][atom] where
    # file_set 0 is the base (non-XANES) configuration.  For XANES,
    # additional file sets will be appended later.
    settings.atom_type_id = [[None]]  # [0][0] placeholder
    for atom in range(1, settings.num_atoms + 1):
        settings.atom_type_id[0].append(1)

    # Initialise type counts per species per element.
    # num_types[file_set][element][species] — all start at 1.
    settings.num_types = [[None]]  # [0][0] placeholder
    for element in range(1, settings.num_elements + 1):
        elem_types = [None]
        for species in range(1, settings.num_species[element] + 1):
            elem_types.append(1)
        settings.num_types[0].append(elem_types)

    # ------------------------------------------------------------------
    # Determine the symmetric band structure (SYBD) path.
    # ------------------------------------------------------------------
    # The high-symmetry points of the first Brillouin zone (BZ) are given
    # in the sybd database in fractional coordinates of the reciprocal
    # space lattice vectors of the appropriate lattice type (conventional
    # or primitive).
    #
    # If an fcc cubic system is given and the primitive cell is used, then
    # the reciprocal lattice of the primitive cell is also used and so the
    # high symmetry points must come from the fcc reciprocal primitive
    # lattice.  If an fcc cubic system is given and the conventional
    # (full) cell is used, then the reciprocal lattice of the conventional
    # (full) cell is also used and so the high symmetry points must come
    # from the simple cubic reciprocal primitive lattice.  This holds for
    # the other crystal systems too.
    #
    # There are two cases: (1) no command line -sybdpath was given, so we
    # auto-detect from the space group and lattice; (2) the user gave an
    # explicit -sybdpath, so we use that directly.

    if settings.sybd_path == "":
        _auto_sybd_path(settings, sc, epsilon)

    # ------------------------------------------------------------------
    # K-point mesh shift.  makeinput records only the REQUEST: an
    # explicit -kpshift is passed through, and an unset shift stays
    # the AUTO sentinel "-1 -1 -1" written verbatim into the kp file.
    # imago resolves an AUTO request once the counts are known,
    # since the choice depends on their parity (DESIGN 3.2/3.9;
    # PSEUDOCODE 4d.1).  No shift is chosen here by crystal system.
    # ------------------------------------------------------------------

    # ------------------------------------------------------------------
    # Move the space-group scratch files into .inputTemp.
    # ------------------------------------------------------------------
    _safe_move("sginput", os.path.join(INPUT_TEMP, "sginput"))
    _safe_move("sgoutput", os.path.join(INPUT_TEMP, "sgoutput"))


def _safe_move(src, dst):
    """Move ``src`` to ``dst`` if ``src`` exists; otherwise do nothing.

    If ``src`` does not exist but ``dst`` already does, print a notice
    and leave ``dst`` untouched (matches Perl ``move`` behaviour).
    """
    if not os.path.exists(src):
        if os.path.exists(dst):
            print(f"      {src} not found but {dst} exists.  No move done.")
        return
    shutil.move(src, dst)


def _auto_sybd_path(settings, sc, epsilon):
    """Determine the SYBD path automatically from the space group.

    This implements the path-selection logic described by Setyawan and
    Curtarolo, Comp. Mat. Sci. 49, pp. 299-312 (2010).  The selection
    depends on the space group number, the lattice type (P, F, I, C, R,
    H, A, B), whether the full cell is being used, and in some cases
    the reciprocal-lattice angles and lattice-vector magnitudes.

    Parameters
    ----------
    settings : ScriptSettings
        Settings object — ``sybd_path`` will be set on return.
    sc : StructureControl
        Populated structure control instance.
    epsilon : float
        Tolerance for floating-point comparisons (~1e-5).
    """
    pi = math.pi
    sg   = settings.space_group_num
    lt   = settings.lattice_type
    full = settings.do_full_cell

    # Reciprocal-lattice angles (1-indexed: [1]=alpha*, [2]=beta*, [3]=gamma*).
    ar = sc.angle_recip

    # Full-cell magnitudes and angles (1-indexed).
    fcm = sc.full_cell_mag
    fca = sc.full_cell_angle

    # Primitive-cell angles (1-indexed).
    ang = sc.angle

    # ------------------------------------------------------------------
    # Triclinic  (SG 1–2)
    # ------------------------------------------------------------------
    if sg <= 2:
        if (ar[1] > pi/2 and ar[2] > pi/2 and ar[3] > pi/2
                and ar[3] == min(ar[1], ar[2], ar[3])):
            settings.sybd_path = "tric1a"
        elif (ar[1] < pi/2 and ar[2] < pi/2 and ar[3] < pi/2
                and ar[3] == max(ar[1], ar[2], ar[3])):
            settings.sybd_path = "tric1b"
        elif (ar[1] > pi/2 and ar[2] > pi/2 and abs(ar[3] - pi/2) < epsilon):
            settings.sybd_path = "tric2a"
        elif (ar[1] < pi/2 and ar[2] < pi/2 and abs(ar[3] - pi/2) < epsilon):
            settings.sybd_path = "tric2b"
        else:
            print("      No SYBD path identifiable.")
            print("      Expecting form as in Setyawan and Curtarolo")
            print("      Comp. Mat. Sci., v49, pp299-312, (2010)")
            print("      Defaulting to use 'tric1a' as the path.")
            settings.sybd_path = "tric1a"

    # ------------------------------------------------------------------
    # Monoclinic  (SG 3–15)
    # ------------------------------------------------------------------
    elif sg <= 15:
        # Assign a sybd path for P, A, B, F, and I all as a "standard"
        # monoclinic path.  Only for the C-centered case will we make
        # some distinctions.  In the future this will need to be fixed
        # for the other settings.
        if lt in ("P", "A", "B", "I", "F") or full:
            settings.sybd_path = "mono"
        elif ar[3] > pi / 2:
            settings.sybd_path = "monoc1"
        elif abs(ar[3] - pi / 2) < epsilon:
            settings.sybd_path = "monoc2"
        else:
            # ar[3] < pi/2 — need to distinguish monoc3, monoc4, monoc5.
            factor = (fcm[2] * math.cos(fca[1]) / fcm[3]
                      + fcm[2]**2 * math.sin(fca[1])**2 / fcm[1]**2)
            # Out of order for easier programming and computation.
            if abs(factor - 1) < epsilon:
                settings.sybd_path = "monoc4"
            elif factor < 1:
                settings.sybd_path = "monoc3"
            else:
                settings.sybd_path = "monoc5"

    # ------------------------------------------------------------------
    # Orthorhombic  (SG 16–74)
    # ------------------------------------------------------------------
    elif sg <= 74:
        # Assign a sybd path for P, A, and B.
        if lt in ("P", "A", "B") or full:
            settings.sybd_path = "ortho"
        elif lt == "I":
            settings.sybd_path = "orthoi"
        elif lt == "C":
            settings.sybd_path = "orthoc"
        else:
            # Face-centered orthorhombic.
            factor1 = 1.0 / fcm[1]**2
            factor2 = 1.0 / fcm[2]**2 + 1.0 / fcm[3]**2
            # Out of order for easier programming and computation.
            if abs(factor1 - factor2) < epsilon:
                settings.sybd_path = "orthof3"
            elif factor1 > factor2:
                settings.sybd_path = "orthof1"
            else:
                settings.sybd_path = "orthof2"

    # ------------------------------------------------------------------
    # Tetragonal  (SG 75–142)
    # ------------------------------------------------------------------
    elif sg <= 142:
        # Assign sybd path for P, F, and C.
        if lt in ("P", "F", "C") or full:
            settings.sybd_path = "tet"
        elif lt == "I":
            # Body-centered tetragonal.
            if fcm[3] < fcm[1]:
                settings.sybd_path = "teti1"
            else:
                settings.sybd_path = "teti2"

    # ------------------------------------------------------------------
    # Trigonal  (SG 143–167)
    # ------------------------------------------------------------------
    elif sg <= 167:
        if lt in ("P", "H"):
            settings.sybd_path = "hex"
        elif lt == "R" and settings.space_group_sub_num == 2 and full:
            # Hexagonal cell made of 3 rhombohedral cells.
            settings.sybd_path = "hex"
        else:
            # Rhombohedral cell.  The selection between rhomb1 and rhomb2
            # depends on the primitive-cell angle alpha.
            #
            # In the Setyawan and Curtarolo 2010 paper they propose two
            # variations for the rhombohedral symmetric band structure
            # path.  The selection of which path to use is said to depend
            # on the value of the cell angle alpha.  In the paper, the
            # angle alpha is defined as the interaxial angle between the
            # b and c axes of the conventional cell.  For trigonal systems
            # the conventional cell is nominally hexagonal and so the
            # angle alpha is defined to always be 90 degrees.  But, in
            # the paper the alpha dependence states that one path should
            # be taken when alpha > 90 and another path taken when the
            # angle alpha < 90 degrees.  There is no "equal to 90 degrees"
            # option specified.  The combination of those facts indicates
            # that the angle alpha for the rhombohedral cell should be the
            # angle alpha of the primitive cell which follows alpha = beta
            # = gamma for the rhombohedral primitive cell.  (Also, for
            # that cell a = b = c.)  Therefore, even though the paper says
            # that alpha should be understood as the angle from the
            # conventional cell we should take it in this case as the
            # angle from the primitive cell.  Specifically, that is
            # angle[1].
            if ang[1] < pi / 2:
                settings.sybd_path = "rhomb1"  # includes prim cells of R*_b groups
            else:
                settings.sybd_path = "rhomb2"

    # ------------------------------------------------------------------
    # Hexagonal  (SG 168–194)
    # ------------------------------------------------------------------
    elif sg <= 194:
        settings.sybd_path = "hex"

    # ------------------------------------------------------------------
    # Cubic  (SG 195–230)
    # ------------------------------------------------------------------
    elif sg <= 230:
        if full or lt == "P":
            settings.sybd_path = "sc"
        elif lt == "F":
            settings.sybd_path = "fcc"
        elif lt == "I":
            settings.sybd_path = "bcc"
        else:
            settings.sybd_path = "sc"


def assign_group(settings, sc, group_type):
    """Assign atoms to a group (species or types) by applying the requested
    grouping methods in the order they appeared on the command line.

    This subroutine walks through ``settings.methods`` — the ordered list of
    (method_name, index) tuples built during command-line parsing — and for
    each one checks whether its operand matches the current ``group_type``.
    If it does, the corresponding grouping function is called.

    The three grouping methods are:

    - **reduce**: Groups atoms by local-environment similarity using
      concentric spherical shells.  Only operates on species (not types).
    - **target**: Groups atoms based on proximity to a specific point
      (atom site, xyz, or abc coordinates).
    - **block**: Groups atoms based on whether they fall inside or outside
      a 3D slab defined by from/to values along each lattice direction.

    After all applicable methods have been applied, ``relax_group`` is
    called to renumber the species or types, filling in any gaps left by
    the assignment process.  (For example, if Si3 was reassigned and no
    atoms remain with that species, the numbering is compressed so there
    are no holes.)

    Before any grouping can happen, the interaction limit distance is set
    (to the maximum of all target radii, reduce cutoffs, and the XANES
    radius), target coordinates are prepared, and the minimum-distance
    matrix is computed.

    Parameters
    ----------
    settings : ScriptSettings
        The settings object carrying CLI parameters and mutable state
        (atom IDs, species counts, type counts, etc.).
    sc : StructureControl
        The populated structure control instance.
    group_type : str
        Either ``"species"`` or ``"types"``.  This subroutine is called
        twice from main — once for each operand.
    """
    # ------------------------------------------------------------------
    # Compute the interaction limit distance.  This is the maximum of
    # all target radii, all reduce cutoffs, and the XANES radius.  It
    # is passed to StructureControl so that the minimum-distance matrix
    # covers a large enough range.
    # ------------------------------------------------------------------
    limit_dist = 4.0
    for t in settings.targets:
        if t["radius"] > limit_dist:
            limit_dist = t["radius"]
    for r in settings.reduces:
        if r["cutoff"] > limit_dist:
            limit_dist = r["cutoff"]
    if settings.xanes == 1:
        if settings.xanes_radius > limit_dist:
            limit_dist = settings.xanes_radius
    sc.set_limit_dist(limit_dist)

    # ------------------------------------------------------------------
    # Prepare target coordinate data (fractional abc and direct xyz) if
    # any targets were requested and we haven't done so yet.
    # ------------------------------------------------------------------
    if len(settings.targets) > 0 and not getattr(settings, '_targets_prepared', False):
        prepare_targets(settings, sc)

    # ------------------------------------------------------------------
    # Build the minimum-distance matrix if any grouping method needs it
    # and we haven't built it yet.
    # ------------------------------------------------------------------
    needs_matrix = (len(settings.targets) > 0 or settings.xanes == 1
                    or len(settings.reduces) > 0)
    if needs_matrix and not getattr(settings, '_min_dist_made', False):
        make_min_dist_matrices(settings, sc)

    # ------------------------------------------------------------------
    # Walk the methods list, dispatching to the appropriate grouper when
    # the operand matches the current group_type.
    # ------------------------------------------------------------------
    current_reduce = 0
    current_target = 0
    current_block  = 0
    relaxation_needed = False

    for method_name, method_idx in settings.methods:
        if method_name == "reduce":
            r = settings.reduces[method_idx]
            if r["op"] == group_type:
                group_reduce(settings, sc, method_idx)
                relaxation_needed = True
            current_reduce += 1
        elif method_name == "target":
            t = settings.targets[method_idx]
            if t["op"] == group_type:
                group_target(settings, sc, method_idx)
                relaxation_needed = True
            current_target += 1
        elif method_name == "block":
            b = settings.blocks[method_idx]
            if b["op"] == group_type:
                group_block(settings, sc, method_idx)
                relaxation_needed = True
            current_block += 1

    # ------------------------------------------------------------------
    # Relax (renumber) the species or types to fill any gaps.  This is
    # only needed when target or block methods were used (reduce does
    # its own complete renumbering internally).  Only applied to file
    # set 0 (the base, non-XANES configuration).
    # ------------------------------------------------------------------
    if relaxation_needed:
        relax_group(settings, group_type, file_set=0)


# ---------------------------------------------------------------------------
# assign_group helper stubs — breadth-first with full documentation,
# to be filled in depth-first.
# ---------------------------------------------------------------------------

def prepare_targets(settings, sc):
    """Convert each target's location to both fractional-abc and direct-xyz.

    Each target on the command line was specified as one of:
      - An atom number (loc_type == 1): use that atom's coordinates.
      - A Cartesian x,y,z point (loc_type == 2): convert to fractional.
      - A fractional a,b,c point (loc_type == 3): convert to Cartesian.

    After this function, every target dict in ``settings.targets`` will
    have ``fract_abc`` (a 1-indexed [None, a, b, c] list) and
    ``direct_xyz`` (a 1-indexed [None, x, y, z] list) populated.

    This data is needed by ``make_min_dist_matrices`` to build the
    atom-to-target distance matrix, and by ``group_target`` to test
    each atom's distance to each target.

    Parameters
    ----------
    settings : ScriptSettings
        Must have ``settings.targets`` populated with loc/loc_type.
    sc : StructureControl
        Provides coordinate arrays and conversion methods.
    """
    print("      Preparing Targets for Inclusion in Distance Matrix")

    for t in settings.targets:
        # All cached coordinate vectors in t["fract_abc"] / t["direct_xyz"]
        # use the 1-indexed [None, v1, v2, v3] layout so they can be handed
        # to StructureControl helpers and the per-atom arrays without any
        # offset bookkeeping.
        if t["loc_type"] == 1:
            # Target is an atom number — copy that atom's coordinates.
            atom_idx = t["loc"]
            t["fract_abc"] = list(sc.fract_abc[atom_idx])
            t["direct_xyz"] = list(sc.direct_xyz[atom_idx])

        elif t["loc_type"] == 2:
            # Target given in Cartesian x, y, z (parsed as a 3-element list
            # of floats by the command-line parser).  Promote it to the
            # 1-indexed convention before calling the helper.
            raw_xyz = t["loc"]
            xyz = [None, raw_xyz[0], raw_xyz[1], raw_xyz[2]]
            t["direct_xyz"] = xyz

            # Convert xyz → fractional abc via the 1-indexed helper.
            t["fract_abc"] = sc.direct_xyz2fract_abc(xyz)

        elif t["loc_type"] == 3:
            # Target given in fractional a, b, c.
            # The Perl code divides the input values by mag to get fractional
            # coordinates, meaning the input is actually in direct-space abc
            # (Angstroms projected along lattice vectors).  Build a
            # 1-indexed fractional vector directly from that calculation so
            # the 1-indexed converter can consume it without any reshaping.
            abc_input = t["loc"]
            fract = [None] + [abc_input[axis - 1] / sc.mag[axis]
                              for axis in range(1, 4)]
            t["fract_abc"] = fract

            # Convert fractional → Cartesian xyz.
            t["direct_xyz"] = sc.fract_abc2direct_xyz(fract)

    settings._targets_prepared = True


def make_min_dist_matrices(settings, sc):
    """Build the minimum-distance matrix between all atoms (and targets).

    Wraps ``sc.create_min_dist_matrix`` using the atom fractional and
    Cartesian coordinates plus any target points.  After this call the
    distance matrix is accessible as ``sc.min_dist`` (atom-atom) and
    the extra rows/columns correspond to target points.

    The minimum-distance matrix accounts for periodic boundary conditions:
    for each pair, it finds the shortest distance considering all lattice
    translation images within the interaction limit distance.

    Also builds ``sc.self_min_dist`` — the distance from each atom to its
    own nearest periodic image.

    Parameters
    ----------
    settings : ScriptSettings
        Provides target coordinates (``targets[i]["fract_abc"]`` etc.)
        and ``num_atoms``.
    sc : StructureControl
        Provides ``fract_abc``, ``direct_xyz``, and the matrix builder.
    """
    # Build 1-indexed target coordinate arrays for the second item group.
    # Each target entry is itself a 1-indexed [None, v1, v2, v3] vector
    # built in prepare_targets, so the resulting two-level list is
    # 1-indexed on both the outer (target index) and inner (axis) axes.
    num_targets = len(settings.targets)
    target_fract_abc = [None]
    target_direct_xyz = [None]
    for t in settings.targets:
        target_fract_abc.append(t["fract_abc"])
        target_direct_xyz.append(t["direct_xyz"])

    # Call StructureControl's matrix builder.  Group 1 = atoms (defaults),
    # group 2 = target points.
    sc.create_min_dist_matrix(
        num_items2=num_targets,
        items2_abc=target_fract_abc,
        items2_xyz=target_direct_xyz,
    )

    settings._min_dist_made = True


def init_track_flag(settings, relation, op):
    """Initialise the tracking array for "alike" grouping operations.

    When the relation is "alike", atoms that match are all given the
    *same* new species/type number.  We need a flag array to record
    which elements (for species) or which element/species pairs (for
    types) have been touched, so that their counts can be incremented
    exactly once after all atoms have been processed.

    Returns
    -------
    track_flag : list
        For species ops: 1-indexed by element, initialised to 0.
        For type ops: 2D, 1-indexed [element][species], initialised to 0.
        Returns an empty list if relation is not "alike".
    """
    if relation != "alike":
        return []

    if op == "species":
        # 1-indexed by element: track_flag[element] = 0 or 1.
        track_flag = [None]
        for element in range(1, settings.num_elements + 1):
            track_flag.append(0)
        return track_flag

    elif op == "types":
        # 2D, 1-indexed: track_flag[element][species] = 0 or 1.
        track_flag = [None]
        for element in range(1, settings.num_elements + 1):
            species_flags = [None]
            for species in range(1, settings.num_species[element] + 1):
                species_flags.append(0)
            track_flag.append(species_flags)
        return track_flag

    return []


def compare_status_and_request(settings, status, zone, relation, op,
                               atom, track_flag, file_set=0):
    """Decide whether to extend the group for a given atom.

    Combines the atom's spatial status (inside=1 or outside=0 the
    target/block zone) with the requested zone (in/out) and relation
    (alike/diff) to decide whether ``extend_group`` should be called.

    The logic is straightforward:
      - If status == 1 (atom is inside) and zone == "in", extend.
      - If status == 0 (atom is outside) and zone == "out", extend.
      - Otherwise, do nothing for this atom.

    Parameters
    ----------
    settings : ScriptSettings
    status : int
        1 if the atom is inside the zone, 0 if outside.
    zone : str
        "in" or "out".
    relation : str
        "alike" or "diff".
    op : str
        "species" or "types".
    atom : int
        1-based atom index.
    track_flag : list
        The tracking array (see ``init_track_flag``).
    file_set : int
        Which XANES file set (0 = base).
    """
    # If the atom is inside the zone and we want "in", or outside and
    # we want "out", then extend the group for this atom.
    if (status == 1 and zone == "in") or (status == 0 and zone == "out"):
        extend_group(settings, op, atom, relation, file_set, track_flag)


def update_from_track_flag(settings, relation, op, track_flag, file_set=0):
    """Increment species/type counts for elements touched by "alike" ops.

    After all atoms have been processed by ``extend_group`` with the
    "alike" relation, the tracking flag array records which elements
    (or element/species pairs) received new alike assignments.  This
    function increments ``num_species`` or ``num_types`` by 1 for each
    flagged entry.

    Parameters
    ----------
    settings : ScriptSettings
    relation : str
        Only acts when "alike".
    op : str
        "species" or "types".
    track_flag : list
        The tracking array from ``init_track_flag``.
    file_set : int
        Which XANES file set (0 = base).
    """
    if relation != "alike":
        return

    if op == "species":
        for element in range(1, settings.num_elements + 1):
            if track_flag[element] == 1:
                settings.num_species[element] += 1
    elif op == "types":
        for element in range(1, settings.num_elements + 1):
            for species in range(1, settings.num_species[element] + 1):
                if track_flag[element][species] == 1:
                    settings.num_types[file_set][element][species] += 1


def extend_group(settings, op, atom, relation, file_set, track_flag):
    """Assign a new species or type number to a single atom.

    This is the core assignment operation called by ``group_target`` and
    ``group_block`` for each atom that passes the spatial test.

    For **species** operations:
      - The atom's species ID is set to (current num_species + 1).
      - If the relation is "diff", ``num_species`` is immediately
        incremented.
      - If the relation is "alike", the track_flag is set so that
        ``num_species`` will be incremented later (once, after all atoms
        sharing this "alike" assignment have been processed).

    For **types** operations:
      - Same logic but for type IDs within the atom's element/species.

    Parameters
    ----------
    settings : ScriptSettings
    op : str
        "species" or "types".
    atom : int
        1-based atom index.
    relation : str
        "alike" or "diff".
    file_set : int
        Which XANES file set (0 = base).
    track_flag : list
        The tracking array from ``init_track_flag``.
    """
    if op == "species":
        # Get this atom's element ID.
        elem_id = settings.atom_element_id[atom]

        # Assign species ID = current count + 1.
        settings.atom_species_id[atom] = settings.num_species[elem_id] + 1

        if relation == "diff":
            # Each "diff" atom gets its own unique species number.
            settings.num_species[elem_id] += 1
        else:
            # "alike" — flag for later bulk increment.
            track_flag[elem_id] = 1

        # Record that this new species has 1 type.  We may need to extend
        # the num_types list for this element if the species index is new.
        elem_types = settings.num_types[file_set][elem_id]
        new_species_idx = settings.num_species[elem_id]
        while len(elem_types) <= new_species_idx:
            elem_types.append(0)
        elem_types[new_species_idx] = 1

    elif op == "types":
        # Get this atom's element and species IDs.
        elem_id = settings.atom_element_id[atom]
        spec_id = settings.atom_species_id[atom]

        # Assign type ID = current count + 1.
        settings.atom_type_id[file_set][atom] = (
            settings.num_types[file_set][elem_id][spec_id] + 1)

        if relation == "diff":
            # Each "diff" atom gets its own unique type number.
            settings.num_types[file_set][elem_id][spec_id] += 1
        else:
            # "alike" — flag for later bulk increment.
            track_flag[elem_id][spec_id] = 1


def group_block(settings, sc, block_idx):
    """Group atoms by a 3D slab (block) in lattice coordinates.

    Tests each atom to see if its direct-abc position falls within the
    block borders.  The block is defined by from/to values along each
    lattice direction (a, b, c).  The special values 'a', 'b', 'c' for
    the "to" border are replaced by the corresponding lattice magnitude.

    Atoms that are inside (or outside, per the zone setting) the block
    are then processed by ``extend_group`` according to the relation
    (alike/diff) and operand (species/types).

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    block_idx : int
        Index into ``settings.blocks``.
    """
    block = settings.blocks[block_idx]
    op       = block["op"]
    zone     = block["zone"]
    relation = block["relation"]
    borders  = block["borders"]   # [[from_a,to_a],[from_b,to_b],[from_c,to_c]]

    epsilon = 1e-5

    # Initialise the tracking array for "alike" grouping.
    track_flag = init_track_flag(settings, relation, op)

    # Resolve any symbolic "to" border values.  The special tokens "a",
    # "b", "c" mean "extend to the full lattice magnitude in that
    # direction".  This lets the user say, for example,
    #   -block -abc 0.0 a 0.0 b 0.0 2.5
    # to create a slab that spans the full a and b dimensions but only
    # the first 2.5 Å in c.
    mag_labels = ["a", "b", "c"]
    for dim in range(3):
        if str(borders[dim][1]).lower() == mag_labels[dim]:
            borders[dim][1] = sc.mag[dim + 1]
        else:
            borders[dim][1] = float(borders[dim][1])
        borders[dim][0] = float(borders[dim][0])

    # Check each atom to determine its position relative to the block
    # borders.  ``sc.direct_abc[atom]`` is a 1-indexed row
    # ``[None, a, b, c]`` inherited from StructureControl; axis 1 is
    # the a coordinate, axis 2 is b, axis 3 is c.  The ``borders``
    # local is a local bookkeeping structure with 0-indexed outer
    # (axis) and inner (from/to) dimensions, so we bridge with
    # ``axis - 1`` on every border lookup.  This preserves Perl's
    # 1-indexed access into ``$directABC_ref->[$atom][1..3]``.
    # Collect the atoms geometrically inside the block so a later
    #   -reduce scope= can restrict its regrouping to (or outside) this
    #   region (DESIGN 5.6.4).
    region_atoms = set()

    for atom in range(1, settings.num_atoms + 1):
        abc = sc.direct_abc[atom]  # [None, a, b, c]

        # An atom is inside the block if its a, b, c coordinates all
        # fall within the from/to range (inclusive, with epsilon tolerance).
        inside = True
        for axis in range(1, 4):
            lo = borders[axis - 1][0] - epsilon
            hi = borders[axis - 1][1] + epsilon
            if not (lo <= abc[axis] <= hi):
                inside = False
                break
        status = 1 if inside else 0
        if inside:
            region_atoms.add(atom)

        compare_status_and_request(settings, status, zone, relation, op,
                                   atom, track_flag)

    # Finalise "alike" counts.
    update_from_track_flag(settings, relation, op, track_flag)

    # Register the named region for any later scope= reference.
    if block["name"] is not None:
        settings.named_regions[block["name"]] = region_atoms


def group_target(settings, sc, target_idx):
    """Group atoms by proximity to a target point.

    Uses the minimum-distance matrix to find each atom's distance to the
    target point.  Atoms within (or outside, per the zone setting) the
    target radius are processed by ``extend_group`` according to the
    relation (alike/diff) and operand (species/types).

    The target's distance to each atom is stored in the extra rows of the
    minimum-distance matrix (row = num_atoms + target_index).

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    target_idx : int
        Index into ``settings.targets``.
    """
    target = settings.targets[target_idx]
    op       = target["op"]
    zone     = target["zone"]
    relation = target["relation"]
    radius   = target["radius"]

    # Initialise the tracking array for "alike" grouping.
    track_flag = init_track_flag(settings, relation, op)

    # Check each atom's minimum distance to the target point.  The
    # target distances live in the extra rows of the min_dist matrix,
    # at row index (num_atoms + 1-based_target_index).  The target_idx
    # here is a 0-based index into settings.targets, so the 1-based
    # matrix row is num_atoms + target_idx + 1.
    target_row = settings.num_atoms + target_idx + 1

    # Collect the atoms geometrically inside the sphere so a later
    #   -reduce scope= can restrict its regrouping to (or outside) this
    #   region (DESIGN 5.6.4).  The region is the geometric set, recorded
    #   independently of the zone/relation/op grouping logic below.
    region_atoms = set()

    for atom in range(1, settings.num_atoms + 1):
        current_distance = sc.min_dist[target_row][atom]

        # An atom is "inside" the target sphere if its distance is
        # within the specified radius.
        if current_distance <= radius:
            status = 1
            region_atoms.add(atom)
        else:
            status = 0

        compare_status_and_request(settings, status, zone, relation, op,
                                   atom, track_flag)

    # Finalise "alike" counts.
    update_from_track_flag(settings, relation, op, track_flag)

    # Register the named region for any later scope= reference.
    if target["name"] is not None:
        settings.named_regions[target["name"]] = region_atoms


def _resolve_reduce_scope(settings, r):
    """Resolve a reduce flag's ``scope=`` into the set of in-scope atom
    indices, or ``None`` for the whole structure (DESIGN 5.6.4).

    ``scope=NAME`` restricts the regrouping to the atoms of the region
    ``NAME`` that an earlier ``-target``/``-block name=`` defined;
    ``scope=~NAME`` restricts it to the atoms *outside* that region; no
    scope at all means every atom.  A scope naming a region no earlier
    flag defined is a contract fault and raises (rather than silently
    regrouping nothing or everything), which would mask a typo or a
    flag-ordering mistake.
    """

    scope_name = r.get("scope")
    if scope_name is None:
        return None
    regions = settings.named_regions
    if scope_name not in regions:
        raise MakeinputError(
            f"-reduce scope names region {scope_name!r}, which no earlier "
            f"-target/-block name= defined; known regions: "
            f"{sorted(regions)}")
    region = regions[scope_name]
    if r.get("scope_complement"):
        return {atom for atom in range(1, settings.num_atoms + 1)
                if atom not in region}
    return set(region)


def group_reduce(settings, sc, reduce_idx):
    """Group atoms by local-environment similarity (reduce scheme).

    This is the most complex grouping method.  It classifies atoms of the
    same element into species based on how similar their local chemical
    environments are.  The idea is that two atoms which "see" the same
    arrangement of neighbors out to some distance should be treated as
    equivalent (same species) for the purposes of the calculation.

    Implementation note (C54)
    ~~~~~~~~~~~~~~~~~~~~~~~~~~
    The shell-building and the equivalence comparison described below now
    live in ``ReduceMatcher`` (the Phase-2 matcher protocol, ARCHITECTURE
    8.9): ``compute_query`` builds the per-atom shell codes and ``distance``
    applies the three tests, returning zero for an equivalent pair.  This
    function keeps only the species-assignment workflow -- walking the atoms,
    starting a new species for each unassigned atom, joining later atoms at
    zero distance, writing the ``reduceSummary`` diagnostic, and finalizing
    the per-element species and type counts.  The behavior is unchanged; the
    algorithm is just no longer duplicated in place.  The narrative below
    still describes that algorithm in full for readers.

    Overview of the algorithm
    ~~~~~~~~~~~~~~~~~~~~~~~~~
    The reduce scheme works in two major phases:

    **Phase 1 — Build shell configurations.**

    For every atom in the system, we construct a set of concentric
    spherical shells ("levels") describing its local neighborhood:

    1. Start with the full atom list.  Mark the atom itself as excluded
       (level = -1) and all others as unassigned (level = 0).
    2. For level 1, find the *closest* unassigned atom.  Record that
       distance as the "level distance".  Then mark every unassigned atom
       whose distance falls in the range [level_distance,
       level_distance + thick] *and* is within the overall cutoff as
       belonging to level 1.
    3. Repeat for level 2, 3, … up to the requested number of levels,
       each time only considering atoms not yet assigned to a level.

    The result for each atom is:
    - ``level_distance[atom][level]`` — the distance to the nearest
      neighbor that starts that shell.
    - ``reduced_atoms[atom][level]`` — the list of atoms in that shell.

    **Phase 2 — Compare and assign species.**

    Walk the atom list in order.  For each atom that has not yet been
    assigned a species (a "reduction atom", RA):

    1. Give it a new species ID (increment the species counter for its
       element).
    2. Compare it against every subsequent atom (the "comparison atom",
       CA) of the same element.  The CA is considered equivalent if it
       passes **all** of the following tests at every level:

       a. **Distance test** — the absolute difference in level distances
          between RA and CA must not exceed ``tolerance * RA_distance``.
       b. **Count test** — RA and CA must have the same number of
          neighbors in each shell.
       c. **Composition test** — the set of (element, species) pairs of
          the neighbors must be a permutation of each other.  This is
          checked by a greedy matching algorithm: for each RA neighbor,
          search the CA neighbor list for a match; if found, remove it
          from the CA list and continue.  If any RA neighbor cannot be
          matched, the atoms are not equivalent.

    3. If CA passes all tests, assign it the same species as RA.

    After all atoms are processed, the temporary species assignments are
    copied into the permanent arrays and the type counts are re-initialized
    to 1 (since reduce only operates on species, not types).

    Why "reduce"?
    ~~~~~~~~~~~~~
    The name comes from the idea of *reducing* a large number of nominally
    distinct atoms to a smaller set of equivalent species.  In a perfect
    crystal, all atoms of the same element and Wyckoff position would be
    reduced to a single species.  In an amorphous system, the reduction
    may produce many species if local environments differ significantly,
    or very few if the tolerance is loose.

    Diagnostic output
    ~~~~~~~~~~~~~~~~~
    A ``reduceSummary`` file is written with details of each atom's level
    distances and the element names of its shell neighbors.  This is
    invaluable for understanding why two atoms were or were not grouped
    together, and for tuning the reduce parameters.

    Parameters
    ----------
    settings : ScriptSettings
        The global settings object.  Key attributes used:

        - ``reduces[reduce_idx]`` : dict with keys:
            - ``"level"``     : int   — number of shells to build.
            - ``"thick"``     : float — thickness of each shell (Å).
            - ``"cutoff"``    : float — maximum distance to consider (Å).
            - ``"tolerance"`` : float — fractional tolerance for distance
              comparison (e.g. 0.05 means 5%).
            - ``"op"``        : str   — must be ``"species"`` (types not
              supported for reduce).
        - ``num_atoms``, ``num_elements`` : int
        - ``atom_element_id[atom]``   : int (1-indexed)
        - ``atom_species_id[atom]``   : int (1-indexed) — read for NN
          species identification, then overwritten with new assignments.
        - ``atom_element_name[atom]`` : str — used for diagnostic output.
        - ``num_species[element]``    : int (1-indexed) — overwritten.
        - ``num_types[file_set][element][species]`` : reset to 1.

    sc : StructureControl
        Provides ``sc.min_dist[atom1][atom2]`` — the minimum-image
        distance matrix (must already be computed via
        ``make_min_dist_matrices``).

    reduce_idx : int
        Index into ``settings.reduces`` identifying which reduce
        specification to apply.
    """

    r = settings.reduces[reduce_idx]
    num_levels = r["level"]
    op         = r["op"]

    # The reduce method currently only supports species grouping.  An
    #   unsupported op is a contract fault no retry can fix, so it raises
    #   MakeinputError rather than calling sys.exit, which would kill a
    #   kaleidoscope worker mid-build (DESIGN 6.3.1, 6.3.5).
    if op != "species":
        raise MakeinputError(
            "the reduce method currently supports only species "
            "grouping (got op=%r)" % op)

    num_atoms    = settings.num_atoms
    num_elements = settings.num_elements

    # The matcher protocol lives in the neutral matchers module
    #   (ARCHITECTURE 8.9); import it here, matching this file's
    #   convention of importing local modules inside the functions that
    #   use them.
    from matchers import (ReduceMatcher, ReduceStructureView,
                          bucket_by_fingerprint)

    # Build the shell-code fingerprint for every atom through the reduce
    #   matcher (ARCHITECTURE 8.9), which now owns the shell-build and
    #   comparison the two inline phases used to do.  The matcher reads
    #   the current per-atom identity from settings -- which an earlier
    #   grouping flag in this pass may already have changed -- and the
    #   periodic neighbour geometry from the StructureControl, so the
    #   shells count neighbours as they exist in space (DESIGN 5.11).
    matcher = ReduceMatcher()
    structure = ReduceStructureView(
        num_atoms=num_atoms,
        num_elements=num_elements,
        atom_element_id=settings.atom_element_id,
        atom_species_id=settings.atom_species_id,
        atom_element_name=settings.atom_element_name,
        direct_xyz=sc.direct_xyz,
        num_atoms_ext=sc.num_atoms_ext,
        ext_direct_xyz_list=sc.ext_direct_xyz_list,
        ext_to_central_item_map=sc.ext_to_central_item_map,
    )
    fingerprints = matcher.compute_query(structure, r)

    # Determine the in-scope atom set (DESIGN 5.6.4).  An unscoped reduce
    #   regroups every atom; a scoped one (scope=NAME / scope=~NAME)
    #   regroups only the atoms inside, or outside, a region an earlier
    #   -target/-block name= defined, leaving the rest with the species an
    #   earlier flag gave them.  None means "all atoms".
    scope_atoms = _resolve_reduce_scope(settings, r)

    # Record each in-scope atom's reduce fingerprint and the descriptor's
    #   defining parameters so the per-species potential pick (DESIGN
    #   5.6.5 precedence 2, in _obtain_pot_info) can match a species'
    #   environment against the augmented database without recomputing.
    #   The fingerprints are kept per ATOM, not per species, so they
    #   survive the species renumbering relax_group does after this:
    #   intra-species reduce fingerprints are identical by construction,
    #   so any member of a species is an exact representative of it.  Only
    #   in-scope atoms are recorded -- a species an out-of-scope position
    #   flag formed carries no reduce fingerprint and so takes the default
    #   potential, not an environment match.  The stored sub_spec carries
    #   only the four descriptor-defining keys (the same set a manifest
    #   reduce fingerprint declares), so it compares equal to an entry's
    #   recorded sub_spec under rule 8.
    if getattr(settings, "atom_reduce_fingerprint", None) is None:
        settings.atom_reduce_fingerprint = [None] * (num_atoms + 1)
    for atom in range(1, num_atoms + 1):
        if scope_atoms is None or atom in scope_atoms:
            settings.atom_reduce_fingerprint[atom] = fingerprints[atom]
    settings.reduce_match_sub_spec = {
        key: r[key] for key in ("level", "thick", "cutoff", "tolerance")}

    # Open the diagnostic summary file.
    reduce_fh = open("reduceSummary", "w")

    # ==================================================================
    # Assign species from the shell-code fingerprints.
    # ==================================================================

    # The temporary per-atom species assignment and per-element species
    #   counts.  When a scope is set, out-of-scope atoms keep the species
    #   an earlier flag assigned (seeded here); in-scope atoms are
    #   regrouped below.
    temp_atom_species_id = [0] * (num_atoms + 1)
    temp_num_species = [0] * (num_elements + 1)
    if scope_atoms is not None:
        for atom in range(1, num_atoms + 1):
            if atom not in scope_atoms:
                temp_atom_species_id[atom] = settings.atom_species_id[atom]

    # Clear the type counts — re-initialized to 1 after the new species
    # assignments are finalized.
    settings.num_types = []

    # Bucket the in-scope atoms of each element into species by their
    #   shell-code fingerprints.  bucket_by_fingerprint (DESIGN 5.6.4) is
    #   the single grouping routine the makegroups bispectrum flow also
    #   uses, so the two cannot drift apart.  Partitioning by element
    #   first keeps each element's species numbered from 1 and reflects
    #   that the reduce distance returns infinity across elements
    #   (cross-element atoms never merge).  The bucket's seed is the
    #   species' reduction atom: the routine compares a candidate as
    #   distance(seed, candidate) and ReduceMatcher.representative keeps
    #   the seed as the representative, so this reproduces the historical
    #   reduction-atom/comparison-atom pass -- including its directional,
    #   seed-as-reference tolerance band -- exactly.  When a scope leaves
    #   some of an element's atoms out, the new species are offset past
    #   the highest species those out-of-scope atoms already hold so the
    #   two sets never collide; relax_group compresses the numbering after
    #   the pass.
    atoms_of_element = {}
    for atom in range(1, num_atoms + 1):
        atoms_of_element.setdefault(
            settings.atom_element_id[atom], []).append(atom)

    for element in range(1, num_elements + 1):
        element_atoms = atoms_of_element.get(element, [])
        in_scope = [atom for atom in element_atoms
                    if scope_atoms is None or atom in scope_atoms]
        if not in_scope:
            # No atom of this element is regrouped; its species count is
            #   whatever the preserved out-of-scope assignments use.
            temp_num_species[element] = max(
                (temp_atom_species_id[atom] for atom in element_atoms),
                default=0)
            continue
        in_scope_set = set(in_scope)
        # Offset the new species past any the out-of-scope atoms of this
        #   element already carry (0 in the unscoped case).
        offset = max(
            (temp_atom_species_id[atom] for atom in element_atoms
             if atom not in in_scope_set), default=0)
        bucket_of = bucket_by_fingerprint(
            [fingerprints[atom] for atom in in_scope],
            matcher, matcher.default_similarity_floor)
        for position, atom in enumerate(in_scope):
            # bucket_of is 0-based; species numbers start after the offset.
            temp_atom_species_id[atom] = offset + bucket_of[position] + 1
        temp_num_species[element] = max(
            (temp_atom_species_id[atom] for atom in element_atoms),
            default=0)

    # Write the reduceSummary diagnostic: one block per species, keyed by
    #   its reduction atom -- the first atom, in atom order, carrying that
    #   (element, species).  Walking atoms in order and emitting on first
    #   sight reproduces the historical per-reduction-atom listing.
    seen_species = set()
    for atom in range(1, num_atoms + 1):
        species_key = (settings.atom_element_id[atom],
                       temp_atom_species_id[atom])
        if species_key in seen_species:
            continue
        seen_species.add(species_key)

        reduce_fh.write("---------------------------------------\n")
        reduce_fh.write(
            f"{atom} {settings.atom_element_name[atom]}"
            f"{temp_atom_species_id[atom]}\n"
        )

        # The reduction atom's per-level distances and shell neighbor
        #   element names, read straight from its shell-code fingerprint.
        ra_code = fingerprints[atom]
        for level in range(1, num_levels + 1):
            shell = ra_code.levels[level]
            reduce_fh.write(
                f"Distance to level {level} = {shell.distance}\n"
            )
            # The shell's neighbor element names, space-prefixed, exactly
            # as the historical summary listed them (atom-index order).
            level_atoms_str = ""
            for member_name in shell.member_names:
                level_atoms_str += f" {member_name}"
            reduce_fh.write(f"Atoms in level {level} :  {level_atoms_str}\n")

    # ==================================================================
    # Finalize: copy temporary results into the permanent arrays.
    # ==================================================================

    # Copy the atom species ID numbers.
    for atom in range(1, num_atoms + 1):
        settings.atom_species_id[atom] = temp_atom_species_id[atom]

    # Copy the number of species for each element.
    for element in range(1, num_elements + 1):
        settings.num_species[element] = temp_num_species[element]

    # Re-initialize the number of types for each species to 1 (since
    # reduce only assigns species, every species starts with one type).
    # num_types is indexed as [file_set][element][species], all 1-indexed.
    # We only populate file_set 0 here; XANES file sets are handled later.
    settings.num_types = [[None]]  # file_set 0, element index 0 placeholder
    for element in range(1, num_elements + 1):
        element_types = [None]  # species index 0 placeholder
        for species in range(1, settings.num_species[element] + 1):
            element_types.append(1)
        settings.num_types[0].append(element_types)

    reduce_fh.close()


def relax_group(settings, group_type, file_set=0):
    """Renumber species or types to fill gaps left by grouping operations.

    After target/block grouping, species or type IDs may have gaps (i.e.
    they are no longer contiguous).  For example, suppose a silicon element
    originally has species Si1 through Si9 assigned across its atoms, but
    after a target-based grouping operation only Si1, Si3, Si4, and Si9
    are still in use.  The sequence has holes at Si2, Si5–Si8.  This
    function compresses ("relaxes") the numbering so that all IDs are
    contiguous starting from 1.

    Why this matters
    ~~~~~~~~~~~~~~~~
    Downstream output routines (basis set printing, potential file lookup,
    etc.) iterate over ``1..num_species[element]`` or
    ``1..num_types[file_set][element][species]`` and expect every ID in
    that range to correspond to at least one atom.  Holes would cause
    empty entries in the output files and waste computational resources
    on non-existent groups.

    Algorithm (three passes)
    ~~~~~~~~~~~~~~~~~~~~~~~~
    The same logical pattern is used for both species and types, but
    types require one additional nesting level (per-species within each
    element).

    **Pass 1 — Flag.**  Build a boolean "flagger" array indexed by the
    current ID values.  Walk the atom list and set ``flagger[id] = 1``
    for every ID that is actually assigned to at least one atom.

    **Pass 2 — Map.**  Walk the flagger array in order.  Maintain a
    running counter that increments only when a flagged (in-use) ID is
    encountered.  Record the counter value at every position — this is
    the *new* compressed ID for that old ID.  Positions that were never
    flagged receive the same counter value as the previous position, but
    that is harmless because no atom will ever look up an unflagged ID.

    **Pass 3 — Apply.**  Walk the atom list again and replace each atom's
    old ID with the mapped (compressed) value.  Also update the
    ``num_species`` or ``num_types`` counts (the final counter value from
    Pass 2 gives the new count).

    Worked example (species)
    ~~~~~~~~~~~~~~~~~~~~~~~~
    Given silicon species after various grouping operations::

        In use:  Si1  Si3  Si4  Si9
        Flagger: [_, 1, 0, 1, 1, 0, 0, 0, 0, 1]   (index 0 unused)
        Map:     [_, 1, 1, 2, 3, 3, 3, 3, 3, 4]
        Result:  Si1→Si1, Si3→Si2, Si4→Si3, Si9→Si4

    Note that even IDs that do not really exist (e.g. Si2, Si7) receive a
    mapping number — it will be the same as the preceding entry.  However,
    that value will never be referenced because no atom carries those IDs.
    Consider index 2: species Si2 does not exist, so it could never be
    mapped to Si1.  Or consider Si7: it does not exist, so it would never
    be mapped to Si3.  But Si9 *does* exist and it will be mapped to Si4.

    Assumptions
    ~~~~~~~~~~~
    - If species are being relaxed, types have not yet been assigned
      (every atom still has type 1 for every file set).
    - If types are being relaxed, species have already been completely
      assigned and are themselves already relaxed.

    Parameters
    ----------
    settings : ScriptSettings
        The global settings object.  The following attributes are read
        and modified in place:

        - ``num_atoms`` : int — total number of atoms.
        - ``num_elements`` : int — total number of distinct elements.
        - ``atom_element_id[atom]`` : int — element index for each atom
          (1-indexed).
        - ``atom_species_id[atom]`` : int — species index for each atom
          (1-indexed).  Modified when ``group_type == "species"``.
        - ``atom_type_id[file_set][atom]`` : int — type index for each
          atom (1-indexed).  Reset to 1 when relaxing species; remapped
          when relaxing types.
        - ``num_species[element]`` : int — number of species per element
          (1-indexed).  Updated when ``group_type == "species"``.
        - ``num_types[file_set][element][species]`` : int — number of
          types per species per element per file set (1-indexed).
          Updated when ``group_type == "types"``.

    group_type : str
        ``"species"`` or ``"types"`` — which level of grouping to relax.
    file_set : int, optional
        Which input-file set (XANES index) to operate on.  Defaults to 0
        (the base file set used for non-XANES calculations).
    """

    if group_type == "species":
        _relax_species(settings, file_set)
    elif group_type == "types":
        _relax_types(settings, file_set)


def _relax_species(settings, file_set):
    """Compress species IDs for every element so they are contiguous from 1.

    This is the simpler of the two relax operations because species are
    indexed only by element (one level of nesting).  After compressing,
    every atom's type ID for the given file set is reset to 1, because
    type assignment has not yet occurred when species are being relaxed.

    See ``relax_group`` for the full algorithm description.
    """

    # --- Pass 1: Flag which species IDs are actually in use. ---
    # species_flagger[element][species] = 1 if at least one atom of that
    # element currently carries that species ID, 0 otherwise.
    # Both dimensions are 1-indexed (index 0 is a placeholder).
    species_flagger = [None]  # placeholder for index 0
    for element in range(1, settings.num_elements + 1):
        # Initialize flags for every possible species of this element.
        flags = [None]  # placeholder for index 0
        for species in range(1, settings.num_species[element] + 1):
            flags.append(0)
        species_flagger.append(flags)

    # Walk the atom list and flag every species that is encountered.
    for atom in range(1, settings.num_atoms + 1):
        elem = settings.atom_element_id[atom]
        spec = settings.atom_species_id[atom]
        species_flagger[elem][spec] = 1

    # --- Pass 2: Build the old-to-new species mapping. ---
    # species_map[element][old_species] = new_species.
    # The mapping counter increments only when a flagged species is found.
    # Unflagged (unused) species get the same map value as the previous
    # species, but that value will never be looked up by any atom.
    species_map = [None]  # placeholder for index 0
    for element in range(1, settings.num_elements + 1):
        # Initialize a counter for this element.  It increments each time
        # we encounter a species that actually exists (flag == 1).
        current_species_id = 0
        mapping = [None]  # placeholder for index 0

        for species in range(1, settings.num_species[element] + 1):
            # Since this species exists, increment the running counter.
            if species_flagger[element][species] == 1:
                current_species_id += 1

            # Record the current counter as the new ID for this old ID,
            # whether or not the old ID was actually in use.
            mapping.append(current_species_id)

        species_map.append(mapping)

        # As a side effect of this loop we can simultaneously fix the
        # number of species of this element — the final counter value
        # is exactly the count of distinct species that remain.
        settings.num_species[element] = current_species_id

    # --- Pass 3: Apply the mapping to every atom. ---
    for atom in range(1, settings.num_atoms + 1):
        elem = settings.atom_element_id[atom]
        old_spec = settings.atom_species_id[atom]
        settings.atom_species_id[atom] = species_map[elem][old_spec]

        # Types have not yet been assigned, so reset to 1.
        settings.atom_type_id[file_set][atom] = 1


def _relax_types(settings, file_set):
    """Compress type IDs for every species of every element so they are
    contiguous from 1.

    This procedure is one level more complicated than the species
    relaxation above.  Instead of remapping species for each element,
    we must remap types for each species of each element — an additional
    level of nesting.

    The algorithm is identical in structure (flag → map → apply), but the
    flagger and map arrays are indexed by ``[species][type]`` and are
    rebuilt from scratch for each element (cleared between elements to
    avoid stale data from a previous element leaking in).

    See ``relax_group`` for the full algorithm description.
    """

    for element in range(1, settings.num_elements + 1):

        # --- Pass 1: Flag which type IDs are in use for this element. ---
        # type_flagger[species][type] = 1 if at least one atom of this
        # element and species carries that type ID, 0 otherwise.
        type_flagger = [None]  # placeholder for index 0
        for species in range(1, settings.num_species[element] + 1):
            flags = [None]  # placeholder for index 0
            for t in range(1, settings.num_types[file_set][element][species] + 1):
                flags.append(0)
            type_flagger.append(flags)

        # Walk the atom list and flag every type that belongs to this element.
        for atom in range(1, settings.num_atoms + 1):
            if settings.atom_element_id[atom] == element:
                spec = settings.atom_species_id[atom]
                t = settings.atom_type_id[file_set][atom]
                type_flagger[spec][t] = 1

        # --- Pass 2: Build the old-to-new type mapping for this element. ---
        # This mapping scheme works just like the one for species above,
        # but with an extra nesting level: we build a separate mapping
        # for each species within this element.
        type_map = [None]  # placeholder for index 0
        for species in range(1, settings.num_species[element] + 1):
            # Initialize a counter for this species.  It increments each
            # time we encounter a type that actually exists (flag == 1).
            current_type_id = 0
            mapping = [None]  # placeholder for index 0

            for t in range(1, settings.num_types[file_set][element][species] + 1):
                # Since this type exists, increment the running counter.
                if type_flagger[species][t] == 1:
                    current_type_id += 1

                # Record the current counter as the new ID for this old ID,
                # whether or not the old ID was actually in use.
                mapping.append(current_type_id)

            type_map.append(mapping)

            # As a side effect, fix the number of types for this species
            # of this element — the final counter value is the count of
            # distinct types that remain.
            settings.num_types[file_set][element][species] = current_type_id

        # --- Pass 3: Apply the mapping to every atom of this element. ---
        for atom in range(1, settings.num_atoms + 1):
            if settings.atom_element_id[atom] == element:
                spec = settings.atom_species_id[atom]
                old_type = settings.atom_type_id[file_set][atom]
                settings.atom_type_id[file_set][atom] = type_map[spec][old_type]

        # The type_flagger and type_map are local to this element iteration
        # and will be rebuilt fresh for the next element (matching the Perl
        # "undef @typeFlagger; undef @typeMap" at the end of each element).


def assign_xanes_types(settings, sc):
    """Create per-atom type assignments for XANES calculations.

    In an X-ray Absorption Near-Edge Structure (XANES) calculation, one
    atom is "excited" — its core orbitals are included explicitly in the
    basis set rather than being orthogonalized out.  The atoms near the
    excited atom need to have distinct potential types so that their
    response to the core hole can be modeled accurately.

    How it works
    ~~~~~~~~~~~~
    For each XANES target atom (the "XA"), this function:

    1. **Copies** the base file-set type assignments (file set 0) into a
       new file set dedicated to this XA.  This means each XANES atom
       gets its own complete set of type assignments, independent of all
       others.

    2. **Walks** the atom list and checks each atom's distance from the
       XA.  If an atom is within ``xanes_radius``, it is given its own
       unique type via ``extend_group("types", ..., "diff", ...)``.
       Atoms outside the radius keep whatever type they had from the
       base file set.

    3. **Relaxes** the type numbering for this file set so that the type
       IDs are contiguous (no gaps), via ``relax_group("types", ...)``.

    The result is that every XANES target atom produces a separate set
    of input files where the atoms near the target each have unique
    potentials, while atoms far from the target share types as usual.

    Selecting the XANES atom list
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The list of atoms to excite is determined in one of two ways:

    - **Explicit** (``-atom`` sub-option within ``-xanes``): The user
      specifies exactly which atom numbers to excite.  These are stored
      in ``settings.xanes_atoms`` during command-line parsing.

    - **Automatic** (default): If no ``-atom`` list is given, the script
      automatically selects one representative atom from each species of
      each element.  Specifically, for each (element, species) pair, the
      *last* atom encountered in the atom list with that combination is
      chosen.  This is handled by ``_prepare_xanes_list()``.

    The automatic mode is the most common case for systematic XANES
    studies: it ensures that every chemically distinct site in the
    system is sampled exactly once, without the user having to manually
    identify the atom numbers.

    Distance matrix note
    ~~~~~~~~~~~~~~~~~~~~
    The Perl version had to handle a half-filled (upper-triangular)
    minimum-distance matrix by conditionally swapping atom indices.  The
    Python ``StructureControl.create_min_dist_matrix`` fills the full
    symmetric matrix, so we can access ``sc.min_dist[xa][atom]``
    directly regardless of index ordering.

    Parameters
    ----------
    settings : ScriptSettings
        Key attributes used:

        - ``xanes_atoms`` : list of int — explicit atom numbers to
          excite (empty list triggers auto-selection).
        - ``xanes_radius`` : float — radius (Å) of the sphere around
          each XA within which atoms get unique types.
        - ``num_atoms``, ``num_elements``, ``num_species`` : counts.
        - ``atom_element_id``, ``atom_species_id`` : per-atom IDs.
        - ``atom_type_id[file_set][atom]`` : modified for each XA
          file set.
        - ``num_types[file_set][element][species]`` : modified.

    sc : StructureControl
        Provides ``sc.min_dist[atom1][atom2]`` for distance lookups.
    """

    # When the -xanes option is given, the default behavior is to select
    # one atom of each species and create a separate set of input files
    # for it.  This can be modified by using the -atom option within
    # -xanes, in which case only the explicitly listed atoms are used.
    # When -atom is given, xanes_atoms is populated during CLI parsing.
    # When it is not given, xanes_atoms is left empty (length 0).
    if len(settings.xanes_atoms) == 0:
        _prepare_xanes_list(settings)

    num_xanes_atoms = len(settings.xanes_atoms)

    # For each atom in the XANES atom list, create a separate set of
    # type assignments.  The XANES atom (XA) is placed at the center
    # of a sphere of radius xanes_radius.  All atoms within that sphere
    # are given their own type.  This is applied independently for each
    # XA, producing a separate input-file set for each one.
    for xa_idx in range(num_xanes_atoms):
        # The file set index for this XANES atom.  File set 0 is the
        # base (non-XANES) configuration; XANES file sets are 1-indexed
        # (xa_idx + 1) matching the Perl convention where $xanesAtom
        # runs 1..$numXanesAtoms and is used directly as the file set.
        file_set = xa_idx + 1
        xa_atom = settings.xanes_atoms[xa_idx]

        # --- Initialize the type IDs for this file set by copying the
        # base (file set 0) assignments. ---
        # Extend atom_type_id to accommodate the new file set if needed.
        while len(settings.atom_type_id) <= file_set:
            settings.atom_type_id.append(
                [None] * (settings.num_atoms + 1)
            )
        for atom in range(1, settings.num_atoms + 1):
            settings.atom_type_id[file_set][atom] = \
                settings.atom_type_id[0][atom]

        # --- Initialize the num_types for this file set by copying the
        # base (file set 0) counts. ---
        while len(settings.num_types) <= file_set:
            settings.num_types.append(None)
        fs_types = [None]  # element index 0 placeholder
        for element in range(1, settings.num_elements + 1):
            elem_types = [None]  # species index 0 placeholder
            for species in range(1, settings.num_species[element] + 1):
                elem_types.append(settings.num_types[0][element][species])
            fs_types.append(elem_types)
        settings.num_types[file_set] = fs_types

        # --- Check each atom's distance from the XA.  If it is within
        # xanes_radius, assign it a unique type ("diff"). ---
        for atom in range(1, settings.num_atoms + 1):
            # The Python min_dist matrix is fully symmetric, so we can
            # reference sc.min_dist[xa_atom][atom] directly (unlike the
            # Perl version which had to conditionally swap indices for
            # the half-filled matrix).
            current_distance = sc.min_dist[xa_atom][atom]

            # Is the current atom inside the XANES sphere?
            if current_distance <= settings.xanes_radius:
                # Assign a unique type to this atom.  "diff" means each
                # atom gets its own type number.  track_flag is unused
                # for "diff" relations, so we pass an empty list.
                extend_group(settings, "types", atom, "diff",
                             file_set, [])

        # Allow the types to be relaxed to a contiguous sequence of
        # numbers for this file set.
        relax_group(settings, "types", file_set=file_set)


def _prepare_xanes_list(settings):
    """Auto-select one representative atom per species for XANES excitation.

    When the user does not explicitly specify which atoms to excite (via
    the ``-atom`` sub-option of ``-xanes``), this function builds the
    list automatically.  The strategy is simple: for each (element,
    species) pair, the *last* atom in the atom list that belongs to that
    pair is selected.

    Why "last"?  In practice the choice is arbitrary — any atom of a
    given species is equally representative.  Using the last one found
    is simply the natural result of overwriting as we walk the atom list
    forward.

    The resulting list is stored in ``settings.xanes_atoms`` as a flat,
    0-indexed Python list of 1-based atom numbers, ordered by element
    first, then species within each element.

    Parameters
    ----------
    settings : ScriptSettings
        Uses ``num_atoms``, ``num_elements``, ``num_species``,
        ``atom_element_id``, ``atom_species_id``.  Sets
        ``xanes_atoms``.
    """

    # Go through the list of atoms.  Record any atom number corresponding
    # to a given element and species.  After going through all atoms,
    # the last atom number for each species of each element will be
    # recorded as the XANES atom.
    xanes_temp = [None]  # 1-indexed by element
    for element in range(1, settings.num_elements + 1):
        elem_list = [None]  # 1-indexed by species
        for species in range(1, settings.num_species[element] + 1):
            elem_list.append(0)
        xanes_temp.append(elem_list)

    for atom in range(1, settings.num_atoms + 1):
        elem = settings.atom_element_id[atom]
        spec = settings.atom_species_id[atom]
        xanes_temp[elem][spec] = atom

    # Parse the 2D xanes_temp structure into a flat list of atom numbers,
    # ordered by element then species.
    settings.xanes_atoms = []
    for element in range(1, settings.num_elements + 1):
        for species in range(1, settings.num_species[element] + 1):
            settings.xanes_atoms.append(xanes_temp[element][species])


def initialize_emu(settings, sc):
    """Create EMU (Evolutionary Multi-objective Utility) configuration files.

    The purpose of this function is to prepare the working directory for an
    EMU optimisation run.  EMU uses particle-swarm optimisation (PSO) to
    explore structural candidates, and requires two small configuration
    files — ``emu.conf`` and ``pso.conf`` — that specify the search
    parameters.

    **What this function does, step by step:**

    1. **Wipe the project directory.**  All files produced by prior makeinput
       steps (structure.dat, imago.dat, kp files, potentials, etc.) are
       deleted.  Only the original skeleton file ``imago.skl`` is preserved:
       it is temporarily moved one level up, the project directory is cleared,
       and then it is moved back.

       .. warning::

          This is intentionally destructive.  The ``-emu`` flag is meant to
          be used at the very start of a new EMU flight, before any
          production files have been generated.  If you have results you
          want to keep, back them up **before** running with ``-emu``.

    2. **Write ``emu.conf``** with default EMU search parameters:

       - Number of swarms: how many independent swarms explore the
         configuration space simultaneously.
       - Number of candidates: the population size within each swarm.
       - Number of unique elements: the count of distinct chemical
         elements that are allowed to vary during the search.
       - Defect cutoff: a distance threshold (in Angstroms) below which
         two candidate atoms are considered to overlap, triggering a
         "defect" penalty.  Candidates with overlapping atoms are
         penalised to steer the search toward physically reasonable
         structures.

    3. **Write ``pso.conf``** with default PSO algorithm parameters:

       - Halting criterion: the convergence rule that decides when a
         swarm has found its optimum (1 = default stagnation-based
         stopping).
       - Number of concurrent threads: how many candidates are evaluated
         in parallel.
       - Number of swarms and candidates: duplicated here because the PSO
         engine reads its own configuration independently of EMU.
       - Number of atoms: taken from the skeleton so the PSO engine knows
         the dimensionality of the search space (3 coordinates per atom).

    Parameters
    ----------
    settings : ScriptSettings
        The command-line / rc-file settings object.  Only
        ``settings.num_atoms`` is read.
    sc : StructureControl
        The structure control instance (not modified, but present for API
        consistency with the other workflow functions).

    Side Effects
    ------------
    - Deletes **all** files in the current project directory except
      ``imago.skl``.
    - Creates ``emu.conf`` and ``pso.conf`` in the project directory.
    """

    # --- Step 1: Wipe the project directory, preserving only imago.skl ---
    #
    # The Perl original did:
    #   chdir "..";
    #   system("mv $proj_home/imago.skl emu_temp");
    #   system("rm -r $proj_home/*");
    #   system("mv emu_temp $proj_home/imago.skl");
    #   chdir "$proj_home";
    #
    # We replicate the same logic using Python's pathlib / shutil so that
    # the behaviour is platform-consistent and easier to audit.  The
    # project directory is simply the current working directory.

    import shutil
    from pathlib import Path

    proj_dir = Path.cwd()
    skl_name = IMAGO_SKL                      # "imago.skl"
    skl_path = proj_dir / skl_name

    # Temporarily move the skeleton out of harm's way.
    temp_skl = proj_dir.parent / "emu_temp"
    if skl_path.exists():
        shutil.move(str(skl_path), str(temp_skl))

    # Remove everything inside the project directory.  We iterate over
    # the contents rather than deleting the directory itself so that the
    # working directory remains valid.
    for child in proj_dir.iterdir():
        if child.is_dir():
            shutil.rmtree(child)
        else:
            child.unlink()

    # Restore the skeleton.
    if temp_skl.exists():
        shutil.move(str(temp_skl), str(skl_path))

    # --- Step 2: Write emu.conf with default EMU search parameters ---

    with open(EMU_CONF, "w") as f:
        f.write("Number of swarms               = 1\n")
        f.write("number of candidates           = 10\n")
        f.write("Number of unique elements      = 1\n")
        f.write("Defect cutoff                  = 0.900\n")

    # --- Step 3: Write pso.conf with default PSO algorithm parameters ---

    with open(PSO_CONF, "w") as f:
        f.write("Halting criterion              = 1\n")
        f.write("Number of concurrent threads   = 4\n")
        f.write("Number of swarms               = 1\n")
        f.write("Number of candidates           = 10\n")
        f.write(f"Number of atoms                = {settings.num_atoms}\n")


def print_imago(settings, sc):
    """Write all Imago output files (imago.dat, structure.dat, scfV, kp, etc.).

    This is the master output orchestrator.  It takes the structure that has
    been loaded, grouped, and (optionally) XANES-assigned, and produces every
    input file that the Imago Fortran programs need:

    * ``structure.dat`` — lattice vectors, atomic positions, and type IDs
    * ``imago.dat``     — the main control file for every Imago calculation
      phase (SCF, DOS, bond, SYBD, OPTC, PACS, field, LOEN, etc.)
    * ``scfV.dat``      — starting SCF potential in Gaussian form
    * ``kp-scf.dat`` and ``kp-pscf.dat`` — k-point meshes
    * ``memory``        — estimated peak memory for each Imago phase
    * ``datSkl.map``    — mapping between sorted (imago.dat) atom numbers and
      the original (imago.skl) atom numbers, plus each site's element
      symbol, species number, and potential-type number (the initial-
      potential producer reads these to assemble the DESIGN 5.2.1
      entry label; TODO C87)
    * ``imago.fract-mi`` and ``imago.cart-mi`` — re-written skeleton files
      with explicit species assignments (non-XANES only)
    * Job submission scripts (PBS / LSF / Slurm / bash)

    For XANES calculations the loop runs once for the base (no core-hole)
    configuration (file_set 0) and then once more for each XANES target atom
    (file_set 1, 2, ...).  Each XANES file set gets its own ``inputs/``
    directory which is then renamed to a descriptive per-atom directory.

    The steps within each iteration are:

    1. Compute cumulative type counts so that per-element/species type IDs
       can be mapped to a single sequential numbering.
    2. Sort atoms by element, then species, then type (three successive stable
       sorts) and record the old-to-new mapping.
    3. Write ``structure.dat`` (cell vectors and sorted atom positions).
    4. Count the number of atoms belonging to each sequential type.
    5. Write ``imago.dat`` (basis sets, potentials, control parameters).
    6. Copy k-point files into the ``inputs/`` directory.
    7. Compute and write memory estimates for each Imago phase.
    8. (Non-XANES only) Write ``imago.fract-mi`` and ``imago.cart-mi``.
    9. Optionally produce PDB and/or CIF visualisation files.
    10. For XANES, move ``inputs/`` into a per-target directory and build a
        ``batchList`` file.
    11. Write the job submission script.

    Parameters
    ----------
    settings : ScriptSettings
        Fully initialised settings object (CLI + rc + cell data).
    sc : StructureControl
        The structure control instance with lattice, atom positions, etc.
    """

    from structure_control import PI, BOHR_RAD

    num_xanes_atoms = len(settings.xanes_atoms)

    # Open a file listing XANES subdirectories for batch submission.
    batch_fh = None
    if num_xanes_atoms > 0:
        batch_fh = open(BATCH_LIST, "w")

    # ---- Step 1: Convert lattice and positions to atomic units --------
    # The Imago Fortran programs expect Bohr, not Angstroms.
    _convert_a_to_au(settings, sc)

    # ---- Step 2: Generate k-point meshes (once for all file sets) -----
    _make_kp(settings, sc)

    # ---- Step 3: Prepare the basis set for each unique element --------
    # The basis database is either a contraction database, in which case
    # the contract program is run for each element, or a fitted database,
    # in which case the finished basis files are copied (DESIGN 20).
    _prepare_basis(settings, sc)

    # ---- Step 4: Copy potential information from the database ----------
    _obtain_pot_info(settings, sc)

    # ---- Step 5: Loop over file sets (base + XANES targets) -----------
    # The project name is the basename of the current working directory,
    # matching the Perl ``$proj_home``.
    proj_home = os.path.basename(os.getcwd())

    for h in range(0, num_xanes_atoms + 1):
        if h == 0:
            print("      Working on standard input files")
        else:
            print(f"      Working on xanes input file set {h}")

        # Create the inputs directory for this file set.
        os.makedirs(INPUTS_DIR, exist_ok=True)

        # Keep the pedigree of a fitted basis with this file set.  This
        # is done for every file set because, for XANES, each set's
        # inputs directory is moved away before the next one is made.
        # It does nothing when the basis came from a contraction database.
        _record_fitted_basis(settings)

        # 5a. Cumulative type counts.
        cumulative_num_types, total_num_types = _get_cumulative_types(settings, h)

        # 5b. Sort atoms by element → species → type.
        (sorted_elem_id, sorted_spec_id, sorted_type_id,
         sorted_fract_abc, sorted_direct_abc, sorted_direct_xyz,
         sorted_xanes_atoms, index_map) = _sort_atoms(
            settings, sc, h, cumulative_num_types)

        # 5c. Write structure.dat.
        _print_structure(settings, sc, h, sorted_elem_id, sorted_spec_id,
                         sorted_type_id, sorted_direct_xyz,
                         cumulative_num_types, total_num_types)

        # 5d. Count atoms per sequential type.
        num_atoms_of_type = _get_num_atoms_of_type(
            settings, h, sorted_elem_id, sorted_spec_id,
            sorted_type_id, cumulative_num_types, total_num_types)

        # 5e. Write imago.dat (the main control file).
        (num_total_core_states, num_total_vale_states,
         num_core_xanes, xanes_control,
         max_num_atom_alphas, pot_dim, nuc_charge) = _print_imago_input(
            settings, sc, h, sorted_elem_id, sorted_spec_id,
            sorted_type_id, sorted_xanes_atoms, cumulative_num_types,
            total_num_types, num_atoms_of_type)

        # 5f. Copy k-point files into the inputs directory.
        _get_kp()

        # 5g. Compute memory estimates for each basis type
        # and write them.  In density mode the k-point count
        # is not known at this stage so we skip memory
        # estimation entirely.
        if not settings.use_kp_density:
            _compute_and_print_mem(
                settings, sc, h,
                num_total_core_states,
                num_total_vale_states,
                total_num_types,
                num_atoms_of_type,
                max_num_atom_alphas,
                pot_dim, nuc_charge)

        # 5h. (Non-XANES only) Write imago.mi skeleton files.
        if h == 0:
            _make_imago_mi(settings, sc, sorted_elem_id, sorted_spec_id,
                           sorted_fract_abc, sorted_direct_xyz,
                           IMAGO_FMI)
            _make_imago_mi(settings, sc, sorted_elem_id, sorted_spec_id,
                           sorted_fract_abc, sorted_direct_xyz,
                           IMAGO_CMI)

        # 5i. Determine the name for this file set's output directory.
        if h == 0:
            current_name = proj_home
        else:
            xa = sorted_xanes_atoms[h]
            current_name = (
                f"{settings.element_list[sorted_elem_id[xa]]}"
                f"{sorted_spec_id[xa]}"
                f"_{settings.xanes_atoms[h - 1]}")

        # 5j. Optionally produce structure visualisation files.
        if settings.pdb == 1:
            _make_pdb(sc, h, current_name, sorted_elem_id,
                      sorted_spec_id, sorted_fract_abc, sorted_direct_xyz)
        if settings.cif == 1:
            _make_cif(sc, settings, h, current_name, sorted_elem_id,
                      sorted_spec_id, sorted_type_id, sorted_fract_abc)

        # 5k. For XANES, move inputs into a per-target directory.
        if settings.xanes == 1:
            current_dir_name = current_name
            if os.path.exists(current_dir_name):
                shutil.rmtree(current_dir_name)
            os.makedirs(current_dir_name, exist_ok=True)
            shutil.move(INPUTS_DIR, current_dir_name)
            if settings.cif == 1:
                cif_file = current_name + CIF_EXT
                if os.path.exists(cif_file):
                    shutil.move(cif_file, current_dir_name)
            if settings.pdb == 1:
                pdb_file = current_name + PDB_EXT
                if os.path.exists(pdb_file):
                    shutil.move(pdb_file, current_dir_name)
            if h > 0 and batch_fh is not None:
                batch_fh.write(f"{current_dir_name}   0\n")

        # 5l. Write the submission script.
        if settings.xanes == 1:
            _make_sub_file(settings, h, current_name, current_dir_name,
                           proj_home, num_core_xanes, xanes_control)
        else:
            _make_sub_file(settings, h, current_name, ".",
                           proj_home, num_core_xanes, xanes_control)

        # Store per-file-set data that print_summary will need.
        # We save it on settings so it persists after print_imago returns.
        if not hasattr(settings, '_summary_data'):
            settings._summary_data = {}
        num_electrons, num_states_used = _get_elec_and_states(
            settings, nuc_charge, num_total_core_states,
            num_total_vale_states)
        settings._summary_data[h] = {
            'num_total_vale_states': list(num_total_vale_states),
            'num_total_core_states': list(num_total_core_states),
            'pot_dim': pot_dim,
            'num_electrons': num_electrons,
            'num_states_used': list(num_states_used),
            'total_num_types': total_num_types,
            'sorted_xanes_atoms': list(sorted_xanes_atoms),
        }

    # Store the project home name for print_summary.
    settings._proj_home = proj_home

    # Close the batch list if we opened it.
    if batch_fh is not None:
        batch_fh.close()


# ---------------------------------------------------------------------------
# print_imago helper functions
# ---------------------------------------------------------------------------

def _convert_a_to_au(settings, sc):
    """Convert lattice vectors and atomic positions from Angstroms to Bohr.

    The Imago Fortran programs work exclusively in atomic units (Bohr radii).
    The structure control object stores everything in Angstroms after reading
    the imago.skl skeleton.  This function divides all lengths by the Bohr
    radius (0.5291772180 Å) to convert to atomic units in-place.

    Specifically, the following quantities are converted:
      * ``sc.mag[1..3]``              — lattice vector magnitudes
      * ``sc.real_lattice``           — 3×3 lattice vectors
      * ``sc.full_cell_real_lattice`` — 3×3 conventional-cell snapshot
        captured by apply_space_group() (kept in sync with the working
        lattice so downstream consumers find both arrays in Bohr)
      * ``sc.direct_abc``             — Cartesian-scaled fract. positions
      * ``sc.direct_xyz``             — Cartesian positions

    Note: ``sc.fract_abc`` (pure fractional coordinates) is dimensionless
    and does NOT need conversion.

    Parameters
    ----------
    settings : ScriptSettings
        Not modified; only ``settings.num_atoms`` is read.
    sc : StructureControl
        Modified in-place.
    """
    from structure_control import BOHR_RAD

    for abc in range(1, 4):
        sc.mag[abc] /= BOHR_RAD
        for xyz in range(1, 4):
            sc.real_lattice[abc][xyz] /= BOHR_RAD
            sc.full_cell_real_lattice[abc][xyz] /= BOHR_RAD

    for atom in range(1, settings.num_atoms + 1):
        for axis in range(1, 4):
            sc.direct_abc[atom][axis] /= BOHR_RAD
            sc.direct_xyz[atom][axis] /= BOHR_RAD


def _make_kp(settings, sc):
    """Generate k-point files for SCF and post-SCF meshes.

    Two modes are supported.  In both modes, Imago builds
    the full k-point mesh internally and performs IBZ
    symmetry reduction using embedded point group operations.
    This gives Imago complete knowledge of the mesh topology
    and symmetry maps, which is required for correct
    computation of decomposition properties (effective
    charge, bond order, PDOS).

    **Mesh mode** (default, ``use_kp_density`` is False):
      Writes a style-code-1 k-point file for each group
      (SCF and post-SCF) containing the per-axis k-point
      counts, a shift, and the point group operations.
      Imago reads the axial counts and builds the mesh.

    **Density mode** (``use_kp_density`` is True):
      Writes a style-code-2 k-point file for each group
      containing a volume density, a shift, and the point
      group operations.  Imago computes the per-axis mesh
      counts from the density and reciprocal cell geometry.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    """

    kp_group_file = ["", KP_SCF, KP_PSCF]  # 1-indexed
    settings.kp_num = [0, 0, 0]

    # The conventional-cell snapshot (Bohr) and the
    # skeleton's full/prim flag are the same in either
    # mode -- both get written into every kp file so the
    # consumer side (imago) can form its change-of-basis
    # matrix and pick the right transform path.  See
    # DESIGN 2.7 and the docstrings in
    # _write_point_ops_block / computeRealPointOps for
    # the consumer-side math.
    cell_mode = "full" if sc.do_full_cell else "prim"
    conv_lattice = sc.full_cell_real_lattice

    # Every k-point file -- mesh, density, or Gamma -- embeds the
    # point group operations so imago can perform IBZ symmetry
    # reduction at runtime, so extract them once here.  They are
    # taken straight from the space group database in their native
    # conventional-cell-abc fractional form and written verbatim
    # (byte-identical to share/spaceDB/<sg>) along with the
    # conventional lattice and the cell-mode flag; imago rebases
    # them at runtime via the change-of-basis matrix
    # C = invRealVectors^T * convLattice.  See DESIGN 2.7 for the
    # diagnostic background that motivated moving the conjugation
    # onto the consumer side.
    #
    # A supercell made of plain copies needs nothing more from this
    # writer: the same operations and the same single conventional
    # cell are written, and imago keeps the operations that the
    # supercell's lattice has (PSEUDOCODE 4b.3).  A MIRRORED
    # supercell is a different crystal from the one the space group
    # describes, so for it the structure hands back the identity
    # alone (PSEUDOCODE 4b.1), and the run is then reduced by no
    # symmetry.  Say so, because a mesh that is not reduced costs
    # more than the user may expect.
    point_ops, frac_trans = _extract_point_ops(sc)
    if sc.supercell_is_mirrored():
        print("      The supercell is mirrored, so the space group no "
              "longer describes it:")
        print("      the k-point files carry the identity operation "
              "only.")

    if settings.use_kp_density:
        print("      Generating KPoints (density mode).")
    else:
        # Mesh mode writes style-code-1 files; imago builds the full
        # mesh internally from the axial counts and performs IBZ
        # reduction.  This replaces the legacy workflow that called
        # the external makeKPoints program.
        print("      Generating KPoints (mesh mode).")

    kp_mesh = [None, settings.kp_mesh_scf, settings.kp_mesh_pscf]

    for kp_group in range(1, 3):
        dest = os.path.join(INPUT_TEMP, kp_group_file[kp_group])
        if settings.kp_gamma[kp_group]:
            # Canonical Gamma point (requested via the "0" sentinel,
            # -kp 0 0 0 / -kpd 0 or a per-group variant).  It is
            # always written as a single 1x1x1 style-1 mesh with a
            # zero shift, regardless of which flag requested it, so
            # there is exactly one Gamma representation.  imago.py's
            # check_gamma_kp recognizes this form and selects the
            # gamma-specialized executable (imagoG).  See DESIGN 3.6.
            _write_mesh_kp_file(
                dest, [None, 1, 1, 1], "0 0 0",
                point_ops, frac_trans, conv_lattice, cell_mode,
                settings.kp_intg_code[kp_group],
                settings.tetra_diagonals[kp_group],
                settings.symmetrize_lat_partials[kp_group])
        elif settings.use_kp_density:
            # Style-code-2: a volume density; imago derives the axial
            # counts at runtime from the reciprocal cell geometry.
            _write_density_kp_file(
                dest, settings.kp_density[kp_group], settings.kp_shift,
                point_ops, frac_trans, conv_lattice, cell_mode,
                settings.kp_intg_code[kp_group],
                settings.tetra_diagonals[kp_group],
                settings.symmetrize_lat_partials[kp_group])
        else:
            # Style-code-1: explicit axial counts plus the shift.  A
            # "1 1 1" mesh here is a general single-point request --
            # imago drops the shift on a one-point axis, so it samples
            # the origin, but on the general executable; use the "0"
            # sentinel for the canonical Gamma file.
            _write_mesh_kp_file(
                dest, kp_mesh[kp_group], settings.kp_shift,
                point_ops, frac_trans, conv_lattice, cell_mode,
                settings.kp_intg_code[kp_group],
                settings.tetra_diagonals[kp_group],
                settings.symmetrize_lat_partials[kp_group])
    # No kpSpecs.dat is produced (the legacy makeKPoints path is gone).


def _extract_point_ops(sc):
    """Extract point group operations from the space
    group database, for the cell that ``sc`` holds.

    The space group database file has this format:
      - Line 1: description (e.g. ``"F Fm3~m"``)
      - Line 2: root space group number, sub-number
      - Line 3: numSpaceOps, numShifts
      - Then for each of the numSpaceOps operations:
          blank line, 3x3 rotation matrix (3 lines),
          translation vector (1 line)

    The first ``numSpaceOps / numShifts`` operations
    are the pure point group operations (no centering
    translations).  We extract only these.  Each
    operation consists of a 3x3 rotation matrix and a
    fractional translation vector.  For symmorphic
    space groups the translations are all zero; for
    non-symmorphic groups (e.g. Fd-3m) some operations
    carry non-zero translations (screw axes, glide
    planes).

    Parameters
    ----------
    sc : StructureControl
        The loaded structure.  Its space group names the
        database file, and its supercell request decides
        whether the space group still describes it.

    Returns
    -------
    tuple of (list, list)
        ``point_ops`` — each element is a 3x3 matrix
        (list of 3 rows, each row a list of 3 floats).
        ``frac_trans`` — each element is a list of 3
        floats giving the fractional translation for
        that operation.

    The parse itself lives once, in the shared
    :func:`symmetry.read_conv_abc_point_ops` (PSEUDOCODE
    4b.4), and the choice of which operations a loaded
    cell may be given lives once, in
    :meth:`StructureControl.operations_for_loaded_cell`
    (PSEUDOCODE 4b.1): the space group's own operations,
    or the identity alone for a mirrored supercell.  The
    k-point writer here and the initial-potential
    producer both go through that method, so the
    operations the producer seeds its mesh climb from
    cannot drift from the ones this writer emits.
    """
    return sc.operations_for_loaded_cell()


def _write_mesh_kp_file(dest_path, kp_mesh,
                        kp_shift, point_ops,
                        frac_trans, conv_lattice,
                        cell_mode, intg_code=0,
                        tetra_diagonals=4,
                        symmetrize_partials=1):
    """Write a style-code-1 k-point file for mesh
    mode.

    This file is read by ``readKPoints`` in
    ``kpoints.f90``.  It tells Imago to build the
    k-point mesh internally from explicit per-axis
    counts, then perform IBZ symmetry reduction using
    the embedded point group operations.

    This replaces the legacy workflow that called the
    external ``makeKPoints`` program to produce a
    style-code-0 explicit k-point list.  By writing
    style code 1, Imago builds the full mesh
    internally and has complete knowledge of the mesh
    topology and symmetry maps needed for correct
    decomposition properties (effective charge, bond
    order, PDOS).

    The file format matches the style-code-1 branch
    of ``readKPoints``:
      - ``KPOINT_STYLE_CODE`` = 1
      - ``KPOINT_INTG_CODE``  = integration method
        (0 = Gaussian/histogram, 1 = LAT, etc.)
      - ``NUM_KP_A_B_C`` = per-axis k-point counts
      - ``KP_SHIFT_A_B_C`` = the a, b, c shift values
      - ``NUM_POINT_OPS`` = number of point group ops
      - ``POINT_OPS`` label, then for each operation a
        3x3 rotation matrix (3 lines) followed by a
        3-component fractional translation vector
        (1 line), with blank-line separators between
        operations.  Entries are emitted verbatim from
        ``share/spaceDB/<sg>`` in their native
        conventional-cell-abc fractional form -- no
        producer-side similarity transform.
      - ``CONV_LATTICE`` label, then 3 lines giving the
        conventional cell in Bohr (one row per lattice
        vector, xyz columns); needed by the consumer to
        form the change-of-basis matrix.
      - ``CELL_MODE`` label, then a single token
        ``full`` or ``prim`` matching the skeleton's
        lattice-mode flag; selects the identity
        shortcut versus full conjugation on the
        consumer side.

    See the Fortran ``computeRecipPointOps`` /
    ``computeRealPointOps`` docstrings (and DESIGN 2.7)
    for the matching consumer-side math.

    Parameters
    ----------
    dest_path : str
        Full path to the output file (e.g.
        ``.inputTemp/kp-scf.dat``).
    kp_mesh : list of int
        1-indexed axial counts ``[None, na, nb, nc]`` giving the
        number of k-points along each reciprocal axis.  Slot 0 is an
        unused sentinel matching the module-wide convention.
    kp_shift : str
        Space-separated shift values
        (e.g. ``"0.5 0.5 0.5"``).
    point_ops : list of list[list[float]]
        Point group rotation matrices in conventional-
        cell-abc form, as returned by
        ``_extract_point_ops``.  Each entry is a list
        of 3 file-line rows of 3 floats.
    frac_trans : list of list[float]
        Per-operation translation vectors in
        conventional-cell-abc fractions, as returned
        by ``_extract_point_ops``.
    conv_lattice : list of list
        Conventional-cell snapshot in the
        StructureControl 1-indexed layout (Bohr):
        ``conv_lattice[abc_axis][xyz_axis]`` for
        ``abc_axis``, ``xyz_axis`` in 1..3.  Sourced
        from ``sc.full_cell_real_lattice`` after the
        Angstrom-to-Bohr conversion in
        ``_convert_a_to_au``.
    cell_mode : str
        Either ``"full"`` or ``"prim"``, mirroring the
        skeleton's lattice-mode flag (i.e.
        ``sc.do_full_cell``).
    intg_code : int, optional
        K-point integration method code.  0 = Gaussian
        /histogram (default), 1 = LAT (linear analytic
        tetrahedron).  Higher integers are reserved for
        future methods.
    """
    with open(dest_path, "w") as f:
        f.write("KPOINT_STYLE_CODE\n")
        f.write("1\n")
        f.write("KPOINT_INTG_CODE\n")
        f.write(f"{intg_code}\n")
        _write_tetra_settings_block(
            f, tetra_diagonals, symmetrize_partials)
        f.write("NUM_KP_A_B_C\n")
        f.write(f"{kp_mesh[1]} {kp_mesh[2]}"
                f" {kp_mesh[3]}\n")
        f.write("KP_SHIFT_A_B_C\n")
        f.write(f"{kp_shift}\n")
        _write_point_ops_block(
            f, point_ops, frac_trans,
            conv_lattice, cell_mode)


def _write_density_kp_file(dest_path, density,
                           kp_shift, point_ops,
                           frac_trans, conv_lattice,
                           cell_mode,
                           intg_code=0,
                           tetra_diagonals=4,
                           symmetrize_partials=1):
    """Write a style-code-2 k-point file for density
    mode.

    This file is read by ``readKPoints`` in
    ``kpoints.f90``.  It tells Imago to compute the
    per-axis k-point mesh internally using
    ``computeAxialKPoints``, based on the minimum
    k-point volume density and the reciprocal cell
    geometry.  It also embeds the point group
    operations so that Imago can perform IBZ symmetry
    reduction at runtime.

    The file format matches the style-code-2 branch
    of ``readKPoints``:
      - ``KPOINT_STYLE_CODE`` = 2
      - ``KPOINT_INTG_CODE``  = integration method
        (0 = Gaussian/histogram, 1 = LAT, etc.)
      - ``MIN_KP_LINE_DENSITY`` = the volume density
        (label is historical; the value is kpoints
        per unit reciprocal-space volume in Bohr^-3)
      - ``KP_SHIFT_A_B_C`` = the a, b, c shift values
      - ``NUM_POINT_OPS`` = number of point group ops
      - ``POINT_OPS`` label, then for each operation a
        3x3 rotation matrix (3 lines) followed by a
        3-component fractional translation vector
        (1 line), with blank-line separators between
        operations.  Entries are emitted verbatim from
        ``share/spaceDB/<sg>`` in their native
        conventional-cell-abc fractional form -- no
        producer-side similarity transform.
      - ``CONV_LATTICE`` label, then 3 lines giving the
        conventional cell in Bohr; needed by the
        consumer to form the change-of-basis matrix.
      - ``CELL_MODE`` label, then a single token
        ``full`` or ``prim`` mirroring the skeleton's
        lattice-mode flag.

    See the Fortran ``computeRecipPointOps`` /
    ``computeRealPointOps`` docstrings (and DESIGN 2.7)
    for the matching consumer-side math.

    Parameters
    ----------
    dest_path : str
        Full path to the output file (e.g.
        ``.inputTemp/kp-scf.dat``).
    density : float
        The minimum k-point volume density (kpoints
        per unit reciprocal-space volume, Bohr^-3).
    kp_shift : str
        Space-separated shift values
        (e.g. ``"0.5 0.5 0.5"``).
    point_ops : list of list[list[float]]
        Point group rotation matrices in conventional-
        cell-abc form, as returned by
        ``_extract_point_ops``.  Each entry is a list
        of 3 file-line rows of 3 floats.
    frac_trans : list of list[float]
        Per-operation translation vectors in
        conventional-cell-abc fractions, as returned
        by ``_extract_point_ops``.
    conv_lattice : list of list
        Conventional-cell snapshot in the
        StructureControl 1-indexed layout (Bohr).
        Sourced from ``sc.full_cell_real_lattice``.
    cell_mode : str
        Either ``"full"`` or ``"prim"``, mirroring the
        skeleton's lattice-mode flag (i.e.
        ``sc.do_full_cell``).
    intg_code : int, optional
        K-point integration method code.  0 = Gaussian
        /histogram (default), 1 = LAT (linear analytic
        tetrahedron).  Higher integers are reserved for
        future methods.
    """
    with open(dest_path, "w") as f:
        f.write("KPOINT_STYLE_CODE\n")
        f.write("2\n")
        f.write("KPOINT_INTG_CODE\n")
        f.write(f"{intg_code}\n")
        _write_tetra_settings_block(
            f, tetra_diagonals, symmetrize_partials)
        f.write("MIN_KP_LINE_DENSITY\n")
        f.write(f"{density}\n")
        f.write("KP_SHIFT_A_B_C\n")
        f.write(f"{kp_shift}\n")
        _write_point_ops_block(
            f, point_ops, frac_trans,
            conv_lattice, cell_mode)


def _write_tetra_settings_block(f, tetra_diagonals,
                                symmetrize_partials):
    """Write the two tetrahedron-integration settings to
    an open kp file, immediately after
    ``KPOINT_INTG_CODE``.

    Both are written for every k-point file regardless of
    the integration method, so that there is one file
    format rather than one per method; imago reads them
    unconditionally and ignores them when Gaussian
    integration was requested.

    ``NUM_TETRA_DIAGONALS`` says how many of a grid box's
    four long diagonals the decomposition cuts along.  Six
    tetrahedra sharing any one diagonal tile the box, but
    all six share that diagonal and a box has four, so a
    symmetry operation carrying the chosen one onto
    another produces a decomposition with nothing in
    common with the original.  Cutting all four ways and
    giving each tetrahedron a quarter weight averages four
    valid decompositions into one the point group carries
    onto itself.  See DESIGN 1.2.

    ``SYMMETRIZE_LAT_PARTIALS`` says whether to average
    atom-resolved results over the point group before
    writing them.  This reaches the lattices the
    decomposition alone cannot, hexagonal and rhombohedral
    among them, where a six-fold rotation does not map a
    grid box onto a grid box at all.  See DESIGN 1.7.

    Parameters
    ----------
    f : file object
        Open k-point file, positioned after the
        integration code.
    tetra_diagonals : int
        4 (default) or 1.
    symmetrize_partials : int
        1 = on (default), 0 = off.
    """
    f.write("NUM_TETRA_DIAGONALS\n")
    f.write(f"{tetra_diagonals}\n")
    f.write("SYMMETRIZE_LAT_PARTIALS\n")
    f.write(f"{symmetrize_partials}\n")


def _write_point_ops_block(f, point_ops, frac_trans,
                           conv_lattice, cell_mode):
    """Write the point-group operations block plus the
    ``CONV_LATTICE`` and ``CELL_MODE`` metadata blocks
    to an open kp file.

    This shared helper writes the ``NUM_POINT_OPS`` /
    ``POINT_OPS`` sections (used by both style-code-1
    and style-code-2 k-point files) followed by the two
    new metadata blocks introduced under DESIGN 2.7's
    conv-abc on-disk format.  The format matches what
    ``readKPoints`` in ``kpoints.f90`` expects:

      1. ``NUM_POINT_OPS`` label, count line.
      2. ``POINT_OPS`` label, then for each operation a
         3x3 rotation matrix (3 lines) followed by its
         fractional translation vector (1 line), with
         blank-line separators between operations.
         Values are conv-abc fractions copied verbatim
         from ``share/spaceDB/<sg>``.
      3. ``CONV_LATTICE`` label, then 3 lines giving
         the conventional cell in Bohr (one row per
         lattice vector, xyz columns).  Required by the
         consumer to form the change-of-basis matrix
         ``C = invRealVectors^T * convLattice`` (see
         DESIGN 2.7 and the Fortran
         ``computeRealPointOps`` docstring).
      4. ``CELL_MODE`` label, then a single token --
         ``full`` if the skeleton requested the full
         conventional cell, ``prim`` if it requested a
         primitive reduction.  The consumer uses this
         flag to choose between an identity-shortcut
         copy (``full``: ``M_loaded == M_conv``, so
         ``C = I``) and the full conjugation path
         (``prim``).

    Parameters
    ----------
    f : file object
        An open file handle to write to.
    point_ops : list of list[list[float]]
        Point group rotation matrices in conventional-
        cell-abc form (verbatim from spaceDB).  Each
        entry is a list of 3 file-line rows of 3
        floats.
    frac_trans : list of list[float]
        Per-operation translation vectors in
        conventional-cell-abc fractions (verbatim from
        spaceDB).
    conv_lattice : list of list
        Conventional-cell matrix in the
        StructureControl 1-indexed layout (Bohr):
        ``conv_lattice[abc_axis][xyz_axis]`` for
        ``abc_axis``, ``xyz_axis`` in 1..3.
    cell_mode : str
        Either ``"full"`` or ``"prim"``.
    """
    f.write("NUM_POINT_OPS\n")
    f.write(f"{len(point_ops)}\n")
    f.write("POINT_OPS\n")
    for i, matrix in enumerate(point_ops):
        if i > 0:
            f.write("\n")
        for row in matrix:
            f.write(f"  {row[0]:12.8f}"
                    f"  {row[1]:12.8f}"
                    f"  {row[2]:12.8f}\n")
        t = frac_trans[i]
        f.write(f"  {t[0]:12.8f}"
                f"  {t[1]:12.8f}"
                f"  {t[2]:12.8f}\n")

    # Emit the conventional-cell matrix in Bohr.  The
    # StructureControl layout is 1-indexed:
    # ``conv_lattice[abc][xyz]`` for ``abc``, ``xyz``
    # in 1..3, with slot 0 set to None.  Write one row
    # per conventional lattice vector, columns x, y, z
    # -- this matches imago's realVectors row layout
    # and the readKPoints CONV_LATTICE parser.
    f.write("CONV_LATTICE\n")
    for abc in range(1, 4):
        f.write(f"  {conv_lattice[abc][1]:18.12f}"
                f"  {conv_lattice[abc][2]:18.12f}"
                f"  {conv_lattice[abc][3]:18.12f}\n")

    # Emit the cell-mode flag.  The consumer uses this
    # token to take the identity shortcut (full) or
    # invoke the full similarity-transform path (prim)
    # in computeRealPointOps / computeRecipPointOps.
    f.write("CELL_MODE\n")
    f.write(f"{cell_mode}\n")


def _print_kp_in_file(settings, sc, kp_mesh_request, kp_group):
    """Write the ``kpSpecs.dat`` input file for the makekpoints program.

    The file contains:
      1. The real-space lattice vectors (3×3, in Bohr).
      2. The symmetry operations for this space group (read from the
         space group database).
      3. The k-point mesh dimensions (e.g. ``4 4 4``).
      4. The k-point shift string (e.g. ``0.5 0.5 0.5``).
      5. A gamma flag: 1 if this is a single-k-point gamma calculation
         (mesh is 1×1×1 AND the user explicitly requested it), 0 otherwise.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    kp_mesh_request : list of int
        1-indexed axial counts ``[None, nx, ny, nz]`` for the mesh in
        this group.
    kp_group : int
        1 = SCF, 2 = PSCF.
    """

    # Determine if this is a gamma-only calculation.  The condition is
    # that the mesh is 1×1×1 AND the user explicitly set the k-points
    # on the command line (captured by kp_note being "(Gamma)").  The
    # request is 1-indexed, so compare slots 1..3.
    if (kp_mesh_request[1] == 1 and kp_mesh_request[2] == 1 and
            kp_mesh_request[3] == 1 and
            settings.kp_note[kp_group] == "(Gamma)"):
        do_gamma = 1
    else:
        do_gamma = 0

    with open(KP_IN_FILE, "w") as kp:
        # Lattice vectors.
        for abc in range(1, 4):
            kp.write(f"{sc.real_lattice[abc][1]} "
                     f"{sc.real_lattice[abc][2]} "
                     f"{sc.real_lattice[abc][3]}\n")

        # Space group symmetry operations from the database.
        sg_path = os.path.join(settings.space_db, settings.space_group_name)
        with open(sg_path, "r") as sg:
            kp.write(sg.read())

        # Mesh parameters (read from slots 1..3 of the 1-indexed
        # request list).
        kp.write(f" {kp_mesh_request[1]} {kp_mesh_request[2]}"
                 f" {kp_mesh_request[3]}\n")
        kp.write(f"{settings.kp_shift}\n")
        kp.write(f"{do_gamma}\n")


def _table_element_name(sc, elem_name):
    """Return the table of elements' own spelling of an element's name.

    The element names of a structure come from a file that someone else
    may have written, and the basis step joins them into file paths.  So
    a name is never used as it arrived.  It is looked up in the table of
    elements that the structure object carries, and the text returned is
    the table's entry, which this program's own data file supplied.  A
    name that is not in the table is refused before any path exists
    (ARCHITECTURE 13, "validate by rebuilding"; PSEUDOCODE 46.3).

    Parameters
    ----------
    sc : StructureControl
        Supplies ``element_data``, the table of elements.
    elem_name : str
        An element name as the structure gave it (any letter case).

    Returns
    -------
    str
        The lower-case element symbol taken from the table.

    Raises
    ------
    MakeinputError
        If the name is not the symbol of any element in the table.
    """
    atomic_number = sc.element_data.get_element_z(elem_name)
    if atomic_number is None:
        raise MakeinputError(
            f"{elem_name!r} is not in the table of elements, so no basis "
            f"can be looked up for it")
    return sc.element_data.element_names[atomic_number]


def _classify_basis_db(settings, sc):
    """Decide whether the basis database is a fitted or a contraction one.

    A basis database holds one directory per element.  In a *contraction*
    database (the kind ``makeBDB.py`` makes) that directory holds inputs
    to the ``contract`` program, such as ``si/contract1_si``.  In a
    *fitted* database it holds a finished basis file that ``interFit.py``
    wrote from Grasp2K orbitals, ``si/si.wf``.  The finished file is the
    mark of a fitted database; no separate marker file exists that could
    be forgotten or could disagree with the contents (DESIGN 20.2).

    The decision is made for the whole structure at once, and it must be
    unanimous.  A calculation that took a fitted basis for one element
    and a contracted one for another would be attributed to one database
    and would measure neither, so that case stops the program rather than
    being repaired by drawing the missing elements from somewhere else.
    An incomplete fitted database is reported the same way.

    This function must be called from the directory makeinput was started
    in, BEFORE the basis step changes into ``.inputTemp/``: it turns the
    database's path into an absolute one, and a relative path means
    "relative to where the command was issued" (DESIGN 20.5).

    Parameters
    ----------
    settings : ScriptSettings
        Supplies ``atomic_bdb``, ``num_elements`` and ``element_list``
        (the last indexed from one).
    sc : StructureControl
        Supplies the table of elements.

    Returns
    -------
    tuple of (str, bool)
        The absolute path of the database, and ``True`` if it is a fitted
        database or ``False`` if it is a contraction database.

    Raises
    ------
    MakeinputError
        If an element's directory holds both kinds, or if some elements
        of the structure have a fitted basis and others do not.
    """
    database = os.path.abspath(settings.atomic_bdb)

    # Sort the structure's elements by whether the database holds a
    #   finished (fitted) basis file for them.
    with_fitted = []
    without_fitted = []
    for element in range(1, settings.num_elements + 1):
        name = _table_element_name(sc, settings.element_list[element])
        element_dir = os.path.join(database, name)
        has_fitted = os.path.isfile(
            os.path.join(element_dir, name + BASIS_FILE_EXT))
        has_contract = os.path.isfile(
            os.path.join(element_dir, CONTRACT_INPUT_STEM + name))

        # The two kinds of database are kept in separate directories.  A
        #   directory that holds both cannot say which basis was meant.
        if has_fitted and has_contract:
            raise MakeinputError(
                f"{element_dir} holds both a fitted basis "
                f"({name}{BASIS_FILE_EXT}) and a contraction input "
                f"({CONTRACT_INPUT_STEM}{name}); the two kinds of basis "
                f"database are kept in separate directories")

        if has_fitted:
            with_fitted.append(name)
        else:
            without_fitted.append(name)

    # A structure has at least one element, so the two lists are never
    #   both empty.
    if not without_fitted:
        return database, True
    if not with_fitted:
        return database, False
    raise MakeinputError(
        f"the basis database {database} has a fitted basis for "
        f"{', '.join(with_fitted)} but none for "
        f"{', '.join(without_fitted)}; a calculation takes every element "
        f"from one database")


def _copy_fitted_basis(settings, sc, database):
    """Take every element's basis from a fitted basis database.

    This is the basis step for a fitted database (DESIGN 20.3,
    PSEUDOCODE 46.5).  It stands where ``_contract_basis`` stands for a
    contraction database and leaves behind exactly what that function
    leaves: the basis files present in ``.inputTemp/``, and the tables
    ``settings.basis_files`` and ``settings.basis_files_nc`` filled for
    every element and species.  ``_print_basis_set``, which reads them
    later, cannot tell which of the two functions ran.

    The differences from the contraction route are these:

    * No program is run.  The fitter already produced the file in the
      layout the engine reads, so it is copied as it is.
    * Every species of an element uses the one file.  A fitted database
      has a single basis per element, so ``-subbasis`` (which picks among
      numbered contraction inputs) has nothing to pick and is refused,
      as is ``-basisVis`` (which asks ``contract`` for plot files).
    * The copy is always made, replacing any file of the same name that
      an earlier run left in ``.inputTemp/``, so that the database named
      on the command line is the one that is used.
    * The record of each fit (``<element>.fit.toml``) is copied too.  It
      holds the settings and the measures of the fit, and it is what
      lets a calculation state the pedigree of its basis (VISION
      Principle 17).  A basis with no record is refused.
    * The record is read for one fact: whether the fit met its
      tolerance (``[fit] passed``).  A fit that did not is used all the
      same, with a printed warning that names the element and the
      record.  A record that is not valid TOML is refused.

    The basis with no core (``<element>_nocore.wf``, in which the core
    orbitals are listed with the valence ones) is needed in the same two
    cases as on the contraction route: under ``-nocore``, where it is
    stored under the ordinary name, and for XANES, where the atom whose
    core electron is excited must have its core orbitals in the valence
    section.  Only in those cases must the file exist.

    Unlike ``_contract_basis`` this function does not change directory.

    Parameters
    ----------
    settings : ScriptSettings
        Read: ``basis_sub_out``, ``do_basis_vis``, ``no_core``,
        ``xanes_atoms``, ``num_elements``, ``element_list``,
        ``num_species``.  Written: ``basis_files``, ``basis_files_nc``,
        ``fit_records``, ``fitted_basis_db``.
    sc : StructureControl
        Supplies the table of elements.
    database : str
        Absolute path of the fitted database, from ``_classify_basis_db``,
        which has already found ``<element>.wf`` for every element.

    Raises
    ------
    MakeinputError
        For ``-subbasis`` or ``-basisVis``, a missing or unreadable fit
        record, or a missing no-core file when one is needed.
    """
    print("      Copying Fitted Elemental Wave Functions")
    print(f"      Fitted basis database: {database}")

    # Refuse the options that act on the contract program.
    if settings.basis_sub_out:
        raise MakeinputError(
            f"-subbasis picks among contraction inputs; the fitted basis "
            f"database {database} has one basis per element")
    if settings.do_basis_vis == 1:
        raise MakeinputError(
            f"-basisVis asks the contract program for plots; the contract "
            f"program is not run with the fitted basis database {database}")

    # The no-core variant is needed for -nocore and for XANES.
    need_nocore = (settings.no_core == 1 or len(settings.xanes_atoms) > 0)

    # Initialise the basis file name arrays (1-indexed [element][species]).
    settings.basis_files = [None]
    settings.basis_files_nc = [None]
    settings.fit_records = []

    for element in range(1, settings.num_elements + 1):
        name = _table_element_name(sc, settings.element_list[element])
        element_dir = os.path.join(database, name)

        # The three files of this element in the database.
        with_core_path = os.path.join(element_dir, name + BASIS_FILE_EXT)
        no_core_path = os.path.join(
            element_dir, name + NOCORE_SUFFIX + BASIS_FILE_EXT)
        record_path = os.path.join(element_dir, name + FIT_RECORD_EXT)

        # The names of their copies in .inputTemp/.
        copy_with_core = FITTED_PREFIX + name + BASIS_FILE_EXT
        copy_no_core = FITTED_NOCORE_PREFIX + name + BASIS_FILE_EXT
        copy_record = FITTED_PREFIX + name + FIT_RECORD_EXT

        if not os.path.isfile(record_path):
            raise MakeinputError(
                f"the fitted basis of {name} has no fit record "
                f"{record_path}")

        # The record says whether the fit met its tolerance.  A fit
        #   that did not is still a basis a person may want to run --
        #   to see how bad it is, for one -- so it is used as it is,
        #   but never without saying so (PSEUDOCODE 48.5).  Only the
        #   plain word `true` counts as passed: a record that does
        #   not say is treated as one that says no.  The record is
        #   read with tomllib, which can only yield values, and the
        #   one value taken from it is compared and never used.
        try:
            with open(record_path, "rb") as record_file:
                fit_record = tomllib.load(record_file)
        except tomllib.TOMLDecodeError as fault:
            raise MakeinputError(
                f"the fit record {record_path} of {name} cannot be "
                f"read: {fault}")
        fit_table = fit_record.get("fit")
        fit_passed = (isinstance(fit_table, dict)
                      and fit_table.get("passed") is True)
        if not fit_passed:
            print(f"      WARNING: the fit of {name} did not pass its "
                  f"tolerance ({record_path}). The basis is used as "
                  f"it is.")

        if need_nocore and not os.path.isfile(no_core_path):
            raise MakeinputError(
                f"this calculation needs the basis of {name} with no core, "
                f"and {no_core_path} does not exist")

        # Under -nocore the no-core basis is stored under the ordinary
        #   name, exactly as the contraction route stores it.
        if settings.no_core == 1:
            source_path = no_core_path
        else:
            source_path = with_core_path
        shutil.copyfile(source_path,
                        os.path.join(INPUT_TEMP, copy_with_core))
        if need_nocore:
            shutil.copyfile(no_core_path,
                            os.path.join(INPUT_TEMP, copy_no_core))
        shutil.copyfile(record_path, os.path.join(INPUT_TEMP, copy_record))
        settings.fit_records.append(copy_record)

        # Every species of the element uses the one file.  The no-core
        #   name is recorded whether or not that copy was made, as the
        #   contraction route records it; it is read only for an atom
        #   whose core is excited, and then the copy exists.
        elem_files = [None]
        elem_files_nc = [None]
        for species in range(1, settings.num_species[element] + 1):
            elem_files.append(copy_with_core)
            elem_files_nc.append(copy_no_core)
        settings.basis_files.append(elem_files)
        settings.basis_files_nc.append(elem_files_nc)

    # Mark the calculation as one that drew from a fitted database.
    settings.fitted_basis_db = database


def _record_fitted_basis(settings):
    """Copy the fit records of a fitted basis into ``inputs/``.

    Called once for each file set, directly after its ``inputs/``
    directory is made.  The records were staged in ``.inputTemp/`` by
    ``_copy_fitted_basis`` because ``inputs/`` does not yet exist when
    the basis step runs.  They are stored in ``inputs/basis_record/``
    under the names the fitter gave them (``si.fit.toml``), so that the
    calculation keeps the pedigree of its basis even if the database is
    later changed or removed (DESIGN 20.4, PSEUDOCODE 46.6).

    When the basis came from a contraction database this does nothing.

    Parameters
    ----------
    settings : ScriptSettings
        Read: ``fitted_basis_db`` and ``fit_records``.
    """
    if settings.fitted_basis_db == "":
        return

    record_dir = os.path.join(INPUTS_DIR, BASIS_RECORD_DIR)
    os.makedirs(record_dir, exist_ok=True)
    for copy_record in settings.fit_records:
        # "fitted_si.fit.toml" -> "si.fit.toml".
        plain_name = copy_record[len(FITTED_PREFIX):]
        shutil.copyfile(os.path.join(INPUT_TEMP, copy_record),
                        os.path.join(record_dir, plain_name))


def _prepare_basis(settings, sc):
    """Prepare the basis of every element from the basis database.

    The database that ``-basisdb`` names (or the default one) is of one
    of two kinds, and each has its own way of producing the basis files
    that ``imago.dat`` will contain (DESIGN 20, PSEUDOCODE 46.7):

    * a contraction database -> ``_contract_basis`` runs the ``contract``
      program for each element;
    * a fitted database -> ``_copy_fitted_basis`` copies the finished
      files.

    The path of the database is made absolute here, once, because
    ``_contract_basis`` changes into ``.inputTemp/`` before it reads the
    database and a relative path would then point at the wrong place.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    """
    database, is_fitted = _classify_basis_db(settings, sc)
    settings.atomic_bdb = database
    if is_fitted:
        _copy_fitted_basis(settings, sc, database)
    else:
        _contract_basis(settings, sc)


def _contract_basis(settings, sc):
    """Contract basis sets for every unique element/species pair.

    For each element/species combination, this function:
      1. Determines the correct basis set file name (possibly modified by
         ``-subbasis`` substitutions on the command line).
      2. Copies the contraction input from the atomic basis database into
         ``.inputTemp/contract.dat`` and runs the external ``contract``
         program.
      3. Renames the output files to include the element name.
      4. If XANES calculations are requested, repeats the contraction for
         the "nocore" variant of the basis set (where core orbitals are
         explicitly included in the valence so that the core hole can be
         created).

    The resulting ``.wf`` (wave function), ``.dat`` (contraction data),
    and ``.out`` (contraction log) files live in ``.inputTemp/`` and are
    referenced later when writing ``imago.dat``.

    The function also records the file names for each element/species pair
    in ``settings.basis_files`` and ``settings.basis_files_nc``.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    """
    import subprocess

    print("      Contracting Elemental Wave Functions")

    num_xanes_atoms = len(settings.xanes_atoms)

    # Parse basis substitutions: each entry may be "si" (element only) or
    # "si2" (element + species number).
    basis_sub_element = []
    basis_sub_species = []
    for idx, out_val in enumerate(settings.basis_sub_out):
        import re
        m = re.match(r'^([a-zA-Z]+)(\d+)?$', out_val)
        if m:
            basis_sub_element.append(m.group(1))
            basis_sub_species.append(int(m.group(2)) if m.group(2) else 0)
        else:
            basis_sub_element.append(out_val)
            basis_sub_species.append(0)

    # Enter .inputTemp for easier writing.
    orig_dir = os.getcwd()
    os.chdir(INPUT_TEMP)

    # Initialise the basis file name arrays (1-indexed [element][species]).
    settings.basis_files = [None]
    settings.basis_files_nc = [None]
    for element in range(1, settings.num_elements + 1):
        elem_files = [None]
        elem_files_nc = [None]
        for species in range(1, settings.num_species[element] + 1):
            # Default basis file names.
            elem_name = settings.element_list[element]
            curr_basis = f"contract1_{elem_name}"
            curr_basis_nc = f"nocore_contract1_{elem_name}"

            # Apply any substitutions.
            for s_idx in range(len(settings.basis_sub_out)):
                if (basis_sub_element[s_idx].lower() == elem_name.lower() and
                        (basis_sub_species[s_idx] == species or
                         basis_sub_species[s_idx] == 0)):
                    in_num = settings.basis_sub_in[s_idx]
                    curr_basis = f"contract{in_num}_{elem_name}"
                    curr_basis_nc = f"nocore_contract{in_num}_{elem_name}"

            # Check if this basis file has already been contracted.
            if not os.path.exists(f"{curr_basis}.wf"):
                # Copy the contraction input file.
                db_dir = os.path.join(settings.atomic_bdb, elem_name)
                if settings.no_core == 0:
                    shutil.copy2(os.path.join(db_dir, curr_basis),
                                 "contract.dat")
                else:
                    shutil.copy2(os.path.join(db_dir, curr_basis_nc),
                                 "contract.dat")

                # Copy the isolated-atom potential function.
                shutil.copy2(os.path.join(db_dir, "gauss.fit"), "gauss.fit")

                # Run the contraction program.
                cmd = f"{settings.contract_exec} {settings.do_basis_vis}"
                subprocess.run(cmd, shell=True, check=True)

                # Rename the results files.
                _safe_move("contract.out", f"{curr_basis}.out")
                _safe_move("contract.dat", f"{curr_basis}.dat")
                _safe_move("waveFn.dat", f"{curr_basis}.wf")
                if settings.do_basis_vis == 1:
                    _safe_move("waveFn.plot", f"{curr_basis}.plot")

                # Repeat for the nocore variant if XANES is active.
                if num_xanes_atoms > 0:
                    shutil.copy2(os.path.join(db_dir, curr_basis_nc),
                                 "contract.dat")
                    subprocess.run(
                        f"{settings.contract_exec} 0",
                        shell=True, check=True)
                    _safe_move("contract.out", f"{curr_basis_nc}.out")
                    _safe_move("contract.dat", f"{curr_basis_nc}.dat")
                    _safe_move("waveFn.dat", f"{curr_basis_nc}.wf")

            # Record the file names for this element/species pair.
            elem_files.append(f"{curr_basis}.wf")
            elem_files_nc.append(f"{curr_basis_nc}.wf")

        settings.basis_files.append(elem_files)
        settings.basis_files_nc.append(elem_files_nc)

    # Clean up the temporary potential file.
    if os.path.exists("gauss.fit"):
        os.remove("gauss.fit")

    # Return to the project directory.
    os.chdir(orig_dir)


def _species_query_fingerprint(settings, element_id, species_id, matcher):
    """Summarize one ``(element, species)``'s atoms into a single query
    fingerprint for the environment match (DESIGN 5.6.5 precedence 2).

    Reads the per-atom reduce fingerprints ``group_reduce`` stored on
    ``settings`` and hands the matcher every member of this species so it
    can form an order-independent representative (for ``ReduceMatcher``,
    the first member -- exact, since intra-species reduce fingerprints are
    identical by construction).  Returns ``None`` when no reduce scheme
    ran or when none of this species' atoms carry a fingerprint (a
    position-grouped or explicitly tagged species), which sends the pick
    to the default entry.
    """

    atom_fingerprints = getattr(
        settings, "atom_reduce_fingerprint", None)
    if atom_fingerprints is None:
        return None
    return _summarize_species(
        matcher, atom_fingerprints, settings, element_id, species_id)


def _summarize_species(matcher, per_atom, settings,
                       element_id, species_id):
    """Collapse one ``(element, species)``'s atoms into a single
    representative query fingerprint (DESIGN 5.6.5 step 2).

    ``per_atom`` is a 1-indexed list of per-atom descriptors (index
    0 unused).  Every atom of the species contributes its
    descriptor, and the matcher collapses them into one
    order-independent representative through its ``representative``
    method, so the chosen potential never depends on the order the
    atoms happen to appear in.  Returns ``None`` when the species
    has no usable descriptor (an empty member set), which sends the
    pick to the default entry.
    """

    members = [per_atom[atom]
               for atom in range(1, settings.num_atoms + 1)
               if settings.atom_element_id[atom] == element_id
               and settings.atom_species_id[atom] == species_id
               and per_atom[atom] is not None]
    if not members:
        return None
    return matcher.representative(members)


def _subspec_cache_key(sub_spec):
    """Build a hashable, order-independent key for a descriptor
    ``sub_spec``.

    A file-dictated query is computed once over the whole structure
    and reused for every species sharing the same ``sub_spec``; this
    key lets that cache compare two sub-specs by their keys and
    values regardless of key order.
    """

    return tuple(sorted(sub_spec.items()))


def _resolve_species_query(settings, sc, ipdb, aug_db, element,
                           species, elem_name, user_scheme_active,
                           reduce_sub_spec, file_reduce_descriptors,
                           loen_site_cache):
    """Resolve the ``(matcher, sub_spec, query)`` triple the
    fingerprint match (DESIGN 5.6.5 precedence 2) needs for one
    ``(element, species)``, under the run's active regime.

    Two regimes fix the descriptor family and sub_spec differently:

    * **User scheme.**  The user grouped with ``-reduce``, so the
      match honors that choice: the reduce family at the user's
      stored sub_spec, reusing the per-atom shell codes the
      grouping pass already computed.  When the database carries no
      fingerprint at that sub_spec the species misses and takes the
      default entry -- the database never overrules the user.

    * **File-dictated.**  The species came from crystallography or
      from explicit tags, with no environment scheme on the command
      line, so the database decides through its ``preferred``
      records: bispectrum when the element carries a preferred
      bispectrum record, otherwise reduce.  Exactly one family and
      one sub_spec; the single query that family needs is computed
      on demand -- reduce in-process from the geometry, bispectrum
      from a loen run.

    Returns ``(None, None, None)`` when no fingerprint family
    applies -- the database offers no preferred record, or the
    species has no usable descriptor -- leaving the pick to fall
    through to the default-tagged entry.
    """

    from matchers import ReduceMatcher, MATCHERS

    if user_scheme_active:
        matcher = ReduceMatcher()
        query = _species_query_fingerprint(
            settings, element, species, matcher)
        return matcher, reduce_sub_spec, query

    # File-dictated: the database's preferred records pick the
    # family, bispectrum first then reduce, with no cascade beyond
    # the single chosen family.
    preferred = ipdb.find_preferred(aug_db, "bispectrum")
    if preferred is None:
        preferred = ipdb.find_preferred(aug_db, "reduce")
    if preferred is None:
        return None, None, None

    matcher = MATCHERS[preferred.method]()
    sub_spec = preferred.sub_spec
    if matcher.needs_loen_run:
        query = _file_bispectrum_query(
            settings, matcher, sub_spec, species, elem_name,
            loen_site_cache)
    else:
        query = _file_reduce_query(
            settings, sc, matcher, sub_spec, element, species,
            file_reduce_descriptors)
    return matcher, sub_spec, query


def _file_reduce_query(settings, sc, matcher, sub_spec, element,
                       species, descriptor_cache):
    """Compute a file-dictated reduce representative for one
    ``(element, species)`` (DESIGN 5.6.5 step 2).

    No reduce scheme ran, so there are no stored per-atom shell
    codes to reuse; this builds them fresh over the whole structure
    at the database's preferred sub_spec, then summarizes this
    species' atoms into one representative.  The shell codes depend
    only on the sub_spec, so they are computed at most once per
    sub_spec and cached for every species and element that reads
    them.
    """

    from matchers import ReduceStructureView

    cache_key = _subspec_cache_key(sub_spec)
    per_atom = descriptor_cache.get(cache_key)
    if per_atom is None:
        # Reduce shells are built from the periodic neighbour
        # geometry (DESIGN 5.11); build the distance matrix now if
        # no earlier grouping flag already did (a purely crystalline
        # run never needed it before this point), because the same
        # pass populates the extended-cell arrays the walk reads.
        if not getattr(settings, "_min_dist_made", False):
            make_min_dist_matrices(settings, sc)
        structure_view = ReduceStructureView(
            num_atoms               = settings.num_atoms,
            num_elements            = settings.num_elements,
            atom_element_id         = settings.atom_element_id,
            atom_species_id         = settings.atom_species_id,
            atom_element_name       = settings.atom_element_name,
            direct_xyz              = sc.direct_xyz,
            num_atoms_ext           = sc.num_atoms_ext,
            ext_direct_xyz_list     = sc.ext_direct_xyz_list,
            ext_to_central_item_map = sc.ext_to_central_item_map,
        )
        per_atom = matcher.compute_query(structure_view, sub_spec)
        descriptor_cache[cache_key] = per_atom
    return _summarize_species(
        matcher, per_atom, settings, element, species)


def _file_bispectrum_query(settings, matcher, sub_spec, species,
                           elem_name, site_cache):
    """Compute a file-dictated bispectrum representative for one
    ``(element, species)`` (DESIGN 5.6.5 step 2).

    The bispectrum descriptor is produced by the Imago ``loen``
    pass, so this runs that pass once over the whole structure --
    through the shared makegroups loen seam -- and caches the
    resulting per-site descriptor records by sub_spec.  Each site
    carries its own ``(element, species)``, so the representative
    for this species is the matcher's summary over exactly the
    sites that share its element and species.  Returns ``None``
    when no site matches, sending the pick to the default entry.
    """

    from makegroups import loen_site_descriptors

    cache_key = _subspec_cache_key(sub_spec)
    sites = site_cache.get(cache_key)
    if sites is None:
        sites = loen_site_descriptors(
            os.path.join(os.getcwd(), IMAGO_SKL), sub_spec)
        site_cache[cache_key] = sites
    members = [site.vector for site in sites
               if site.element.lower() == elem_name.lower()
               and site.species == species]
    if not members:
        return None
    return matcher.representative(members)


def _select_augmented_pot_entry(ipdb, db, pot_override, elem_name,
                                query=None, matcher=None,
                                sub_spec=None, species=None):
    """Pick one ``PotentialEntry`` from an element's augmented db for a
    single ``(element, species)`` (DESIGN 5.6.5).

    Precedence, top to bottom:

    * **1 -- manual override.**  When ``pot_override`` (the ``-pot
      LABEL`` value) is given, return the entry with that label.  A
      label absent from this element's database is a *hard error*: a
      deliberate override must never silently fall back to a different
      potential.
    * **2 -- environment fingerprint match.**  Active only when the
      caller supplies a ``query`` representative, the ``matcher``, and
      the descriptor ``sub_spec``.  The caller (:func:`_obtain_pot_info`)
      fixes those three by regime (DESIGN 5.6.5): the user's family and
      sub_spec when a ``-reduce`` scheme grouped the species, otherwise
      the database's ``preferred`` record (bispectrum first, then
      reduce) for a file-dictated crystalline or pre-assigned species.
      Among the entries that carry a comparable ``(method, sub_spec)``
      fingerprint, pick the one whose recorded fingerprint minimizes
      ``matcher.match_distance``; accept it only if that distance is
      within the matcher's ``default_similarity_floor``, otherwise warn
      (naming the species and the best-but-rejected entry) and fall
      through to precedence 3.
    * **3 -- default tag.**  Otherwise return the database's
      default-tagged entry, guaranteed to exist and be unique by
      validation rule 7.

    Parameters
    ----------
    ipdb : module
        The imported ``initial_potential_db`` library module.
    db : ipdb.ElementDatabase
        The element's loaded database.
    pot_override : str or None
        The ``-pot LABEL`` value, or None.
    elem_name : str
        Element symbol, used in messages.
    query, matcher, sub_spec : optional
        The species' representative fingerprint, the active matcher, and
        the descriptor sub_spec.  All three together enable precedence 2;
        any left None disables it (the reduced flow of PSEUDOCODE 11.3.0).
    species : int, optional
        The species number, used only in the precedence-2 warning.
    """

    # Precedence 1: manual override.
    if pot_override is not None:
        try:
            return ipdb.lookup(db, pot_override)
        except KeyError:
            # A -pot override that names no existing entry is a contract
            #   fault no retry can fix, so it raises MakeinputError rather
            #   than calling sys.exit, which would kill a kaleidoscope
            #   worker mid-build (DESIGN 6.3.1, 6.3.5).
            raise MakeinputError(
                f"-pot {pot_override!r} was not found in the augmented "
                f"potential database for element {elem_name!r}.  A "
                f"manual -pot override must name an entry that exists "
                f"in the database for every element it applies to.")

    # Precedence 2: environment fingerprint match.
    if query is not None and matcher is not None and sub_spec is not None:
        best_entry = None
        best_distance = float("inf")
        candidates_existed = False
        for entry in db.potentials:
            try:
                record = ipdb.find_fingerprint(
                    entry, matcher.name, sub_spec)
            except KeyError:
                continue        # no comparable fingerprint on this entry
            candidates_existed = True
            distance = matcher.match_distance(
                query, matcher.extract_query_vector(record.payload))
            if distance < best_distance:
                best_distance = distance
                best_entry = entry
        if (best_entry is not None
                and best_distance <= matcher.default_similarity_floor):
            return best_entry
        # Warn only when there WAS something to match against but nothing
        #   landed within the floor -- naming the best-but-rejected entry
        #   when a finite best exists (a near miss), or reporting no match
        #   at all when every candidate was incomparable (the reduce
        #   distance is binary, so a non-match is infinite).  When the
        #   database carries no comparable fingerprint at all, this is the
        #   ordinary reduced flow, so it falls through to the default
        #   silently.
        if candidates_existed:
            where = f"element {elem_name!r}"
            if species is not None:
                where += f" species {species}"
            floor = matcher.default_similarity_floor
            if best_entry is not None:
                print(f"WARNING: the closest fingerprint match for "
                      f"{where} is entry {best_entry.label!r} at distance "
                      f"{best_distance}, beyond the similarity floor "
                      f"{floor}; using the default-tagged entry instead.")
            else:
                print(f"WARNING: no stored fingerprint matched {where} "
                      f"within the similarity floor {floor}; using the "
                      f"default-tagged entry instead.")

    # Precedence 3: default tag.
    return ipdb.default_entry(db)


def _write_legacy_pot_files_from_entry(db, entry, pot_path,
                                       coeff_path):
    """Render a ``PotentialEntry`` into legacy pot/coeff files.

    The augmented database stores potentials in the TOML schema of
    DESIGN 5.2, but the downstream imago.dat writer
    (:func:`_print_scf_pot`) and Imago's ``scfV.dat`` reader both
    expect the historical fixed-line ``pot``/``coeff`` text format.
    Rather than branch those consumers, the augmented path
    materializes an equivalent pair of legacy files in
    ``.inputTemp/`` from the chosen entry; everything downstream is
    then the byte-for-byte same code path as a legacy-database
    element.

    The ``pot`` file is the eight-line block the writer reads
    positionally: a header tag, the nuclear charge ``Z`` and the
    nuclear-potential alpha, the covalent radius, the Gaussian
    count, and the ALPHAS min/max range.  The ``coeff`` file is a
    count line followed by one line per Gaussian term.

    Imago's ``scfV.dat`` reader consumes only column 1 (the
    coefficient) of each term line; the alpha in column 2 and the
    trailing three columns are read into placeholders and ignored
    (the authoritative alphas come from imago.dat).  Columns 2-5
    are therefore filled with the entry's alpha and zeros, purely
    to preserve the five-value line shape that the list-directed
    Fortran read expects.
    """

    with open(pot_path, "w", newline="\n") as pot_fh:
        pot_fh.write("NUCLEAR_CHARGE__ALPHA\n")
        pot_fh.write(f"{float(db.nuclear_z):f} "
                     f"{db.nuclear_alpha:f}\n")
        pot_fh.write("COVALENT_RADIUS\n")
        pot_fh.write(f"{db.covalent_radius:f}\n")
        pot_fh.write("NUM_ALPHAS\n")
        pot_fh.write(f"{entry.num_gaussians}\n")
        pot_fh.write("ALPHAS\n")
        pot_fh.write(f"{entry.alpha_min:.6e} "
                     f"{entry.alpha_max:.6e}\n")

    with open(coeff_path, "w", newline="\n") as coeff_fh:
        coeff_fh.write(f"   {entry.num_gaussians}\n")
        for coefficient, alpha in zip(entry.coefficients,
                                      entry.alphas):
            coeff_fh.write(
                f" {coefficient:.10E} {alpha:.10E}"
                f" 0.000000E+00 0.000000E+00 0.000000E+00\n")


def _obtain_pot_info(settings, sc):
    """Provide each element/species with its pot/coeff files.

    For every element/species pair this records, in
    ``settings.pot_files`` and ``settings.coeff_files``, the name
    of a ``pot``/``coeff`` file pair living in ``.inputTemp/`` that
    the imago.dat writer (:func:`_print_scf_pot`) later consumes.
    The file pair is produced by one of three paths, in precedence
    order (DESIGN 5.6; PSEUDOCODE 11.3.0):

    1. **-subpot substitution wins.**  If a ``-subpot`` option
       targets this element/species, the legacy ``pot<N>``/
       ``coeff<N>`` files are copied as before.  A ``-subpot``
       target overrides the augmented database for the atoms it
       names.
    2. **Augmented database.**  Otherwise, if the element carries
       an ``s_gaussian_pot.toml`` database, one entry is chosen
       per ``(element, species)`` -- a ``-pot LABEL`` override, an
       environment-fingerprint match, or the default-tagged entry
       (see :func:`_select_augmented_pot_entry` for the precedence
       and :func:`_resolve_species_query` for how the fingerprint
       query is formed) -- and materialized into legacy-format
       files via :func:`_write_legacy_pot_files_from_entry`.  Each
       species gets its own file pair, since two species of one
       element can match different stored potentials.
    3. **Legacy default.**  Otherwise the ``pot1``/``coeff1``
       files are copied.  If ``-pot`` was requested but this
       element has no database, a warning is emitted and the
       legacy default is used for that element.

    A ``pot``/``coeff`` pair is written into ``.inputTemp/`` only
    once per distinct tag and reused on later hits, so repeated
    species of the same resolved entry share one file pair.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    """
    import re
    import initial_potential_db as ipdb

    # Run-level fingerprint-pick state, decided once and shared
    # across every element (DESIGN 5.6.5).  Matching is on unless
    # -nofingerprint was given.  The "user scheme" is the active
    # environment scheme the user grouped with -- in makeinput
    # that is reduce, whose per-atom descriptors and sub_spec the
    # grouping pass stored on settings.  When none was given, the
    # species are file-dictated (crystalline or pre-assigned) and
    # the database's preferred records drive the match instead.
    fingerprinting_enabled = not getattr(
        settings, "no_fingerprint", False)
    reduce_sub_spec = getattr(
        settings, "reduce_match_sub_spec", None)
    user_scheme_active = reduce_sub_spec is not None
    # Lazily-built caches for the file-dictated query descriptors.
    # A file-dictated query is computed over the whole structure
    # once per sub_spec and reused for every species (rule 11
    # keeps the preferred sub_spec uniform across the database):
    # reduce shell codes per atom, and the loen bispectrum sites.
    file_reduce_descriptors = {}
    loen_site_cache = {}

    # Parse potential substitutions (-subpot).  A -subpot target
    # takes precedence over the augmented database for the
    # element/species it names.
    pot_sub_element = []
    pot_sub_species = []
    for out_val in settings.pot_sub_out:
        m = re.match(r'^([a-zA-Z]+)(\d+)?$', out_val)
        if m:
            pot_sub_element.append(m.group(1))
            pot_sub_species.append(int(m.group(2)) if m.group(2) else 0)
        else:
            pot_sub_element.append(out_val)
            pot_sub_species.append(0)

    settings.pot_files = [None]
    settings.coeff_files = [None]
    for element in range(1, settings.num_elements + 1):
        elem_pots = [None]
        elem_coeffs = [None]
        elem_name = settings.element_list[element]
        db_dir = os.path.join(settings.atomic_pdb, elem_name)

        # Per-element augmented-database preflight (PSEUDOCODE
        # 11.3.b).  Load the element's s_gaussian_pot.toml once if
        # present; the entry pick now happens per (element, species)
        # inside the species loop (DESIGN 5.6.5), because two species of
        # one element may match different stored potentials by their
        # environment fingerprints.
        aug_path = os.path.join(
            settings.atomic_pdb, elem_name.lower(),
            "s_gaussian_pot.toml")
        aug_db = None
        if os.path.exists(aug_path):
            aug_db = ipdb.load(aug_path)
        elif settings.pot_override is not None:
            # The user asked for a database entry, but this element
            # has none; fall back to the legacy files rather than
            # abort, and say so.
            print(f"WARNING: -pot {settings.pot_override!r} was "
                  f"requested, but element {elem_name!r} has no "
                  f"augmented potential database ({aug_path}); "
                  f"using legacy pot1/coeff1 for this element.")

        for species in range(1, settings.num_species[element] + 1):
            # Does a -subpot substitution target this
            # element/species?  If so it wins outright.
            curr_pot = "pot1"
            curr_coeff = "coeff1"
            subpot_hit = False
            for s_idx in range(len(settings.pot_sub_out)):
                if (pot_sub_element[s_idx].lower() == elem_name.lower() and
                        (pot_sub_species[s_idx] == species or
                         pot_sub_species[s_idx] == 0)):
                    in_num = settings.pot_sub_in[s_idx]
                    curr_pot = f"pot{in_num}"
                    curr_coeff = f"coeff{in_num}"
                    subpot_hit = True

            if aug_db is not None and not subpot_hit:
                # ---- Augmented path: pick THIS species' entry (DESIGN
                #      5.6.5 -- -pot override, else an environment
                #      fingerprint match, else the default-tagged entry)
                #      and materialize legacy-format files from it.  Each
                #      (element, species) gets its own file pair, since
                #      different species may resolve to different entries.
                #
                #      Resolve the matcher, sub_spec, and representative
                #      query for the fingerprint match (precedence 2).
                #      Skipped -- leaving all three None so the pick
                #      falls to the override or the default entry -- when
                #      matching is off, a -pot override already settles
                #      the choice, or this is a loen-descriptor build,
                #      each of which also avoids a needless loen run.
                #
                #      The loen-build skip is what closes the recursion
                #      (DESIGN 5.6.5 / 5.10.2): in the file-dictated
                #      regime the match may compute a bispectrum query by
                #      launching a loen-descriptor build -- another
                #      makeinput run with -loeninput -- whose own pick
                #      would launch the next, without end.  A -loeninput
                #      build (settings.loen_input_mode) therefore never
                #      matches; it takes the default entry, which is
                #      correct because the bispectrum is geometric and
                #      the potential is irrelevant to the descriptor.
                matcher = None
                sub_spec = None
                query = None
                if (fingerprinting_enabled
                        and settings.pot_override is None
                        and not settings.loen_input_mode):
                    matcher, sub_spec, query = _resolve_species_query(
                        settings, sc, ipdb, aug_db, element, species,
                        elem_name, user_scheme_active, reduce_sub_spec,
                        file_reduce_descriptors, loen_site_cache)
                aug_entry = _select_augmented_pot_entry(
                    ipdb, aug_db, settings.pot_override, elem_name,
                    query=query, matcher=matcher,
                    sub_spec=sub_spec, species=species)
                pot_tagged = f"pot_aug_{elem_name}_{species}"
                coeff_tagged = f"coeff_aug_{elem_name}_{species}"
                pot_dst = os.path.join(INPUT_TEMP, pot_tagged)
                coeff_dst = os.path.join(INPUT_TEMP, coeff_tagged)
                if not os.path.exists(pot_dst):
                    _write_legacy_pot_files_from_entry(
                        aug_db, aug_entry, pot_dst, coeff_dst)
                    print(f"INFO: using augmented potential entry "
                          f"{aug_entry.label!r} for element "
                          f"{elem_name!r} species {species}.")
            else:
                # ---- Legacy path: copy pot<N>/coeff<N> as before
                #      (the default pot1, or the -subpot target).
                pot_tagged = f"{curr_pot}_{elem_name}"
                coeff_tagged = f"{curr_coeff}_{elem_name}"
                pot_dst = os.path.join(INPUT_TEMP, pot_tagged)
                if not os.path.exists(pot_dst):
                    shutil.copy2(
                        os.path.join(db_dir, curr_pot), pot_dst)
                    shutil.copy2(
                        os.path.join(db_dir, curr_coeff),
                        os.path.join(INPUT_TEMP, coeff_tagged))

            elem_pots.append(pot_tagged)
            elem_coeffs.append(coeff_tagged)

        settings.pot_files.append(elem_pots)
        settings.coeff_files.append(elem_coeffs)


def _get_cumulative_types(settings, file_set):
    """Compute cumulative type counts through elements and species.

    The Imago programs use a single sequential numbering for types across
    all elements and species.  For example, if element 1 has 3 types and
    element 2 has 2 types, the sequential type IDs are 1-3 for element 1
    and 4-5 for element 2.  The "cumulative" count for an element/species
    pair is the number of types that precede it in this sequence.

    Parameters
    ----------
    settings : ScriptSettings
    file_set : int
        Which file set (0 = base, 1+ = XANES target).

    Returns
    -------
    cumulative_num_types : list of lists
        ``cumulative_num_types[element][species]`` = number of types
        preceding this element/species pair.  1-indexed.
    total_num_types : int
        Total number of types across all elements/species for this file set.
    """
    counter = 0
    total = 0
    cumulative = [None]
    for element in range(1, settings.num_elements + 1):
        elem_cum = [None]
        for species in range(1, settings.num_species[element] + 1):
            elem_cum.append(counter)
            nt = settings.num_types[file_set][element][species]
            counter += nt
            total += nt
        cumulative.append(elem_cum)
    return cumulative, total


def _sort_atoms(settings, sc, file_set, cumulative_num_types):
    """Sort atoms by element, species, and type; produce the index map.

    Atoms must be ordered by element → species → type for the imago
    Fortran programs.  This function performs three successive stable sorts
    (by type, then species, then element) and produces sorted versions of
    all key per-atom arrays plus the old↔new index mapping.

    The Perl version used StructureControl::stableSort with in-place swap
    tracking.  Here we use Python's built-in ``sorted()`` which is already
    stable (Timsort), composing the three sorts with a compound key.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    file_set : int
    cumulative_num_types : list of lists

    Returns
    -------
    sorted_elem_id, sorted_spec_id, sorted_type_id : lists
        1-indexed (index 0 = 0 sentinel).
    sorted_fract_abc, sorted_direct_abc, sorted_direct_xyz : lists
        1-indexed, each entry is a 4-element list [None, x, y, z].
    sorted_xanes_atoms : list
        Maps file_set → sorted atom number for the XANES target.
    index_map : list
        ``index_map[sorted_pos] = original_atom_number``.
    """
    num_atoms = settings.num_atoms

    # Build a list of (original_atom, sort_key) and sort it.
    # Sort key: (element_id, species_id, type_id) — primary, secondary, tertiary.
    atoms = list(range(1, num_atoms + 1))
    atoms.sort(key=lambda a: (
        settings.atom_element_id[a],
        settings.atom_species_id[a],
        settings.atom_type_id[file_set][a]
    ))

    # Build the index map: index_map[new_pos] = old_atom_number.
    # Position 0 is a sentinel.
    index_map = [0]  # index 0
    for a in atoms:
        index_map.append(a)

    # Build sorted arrays.
    sorted_elem_id = [0]
    sorted_spec_id = [0]
    sorted_type_id = [0]
    sorted_fract_abc = [[None, 0.0, 0.0, 0.0]]
    sorted_direct_abc = [[None, 0.0, 0.0, 0.0]]
    sorted_direct_xyz = [[None, 0.0, 0.0, 0.0]]

    for new_pos in range(1, num_atoms + 1):
        old = index_map[new_pos]
        sorted_elem_id.append(settings.atom_element_id[old])
        sorted_spec_id.append(settings.atom_species_id[old])
        sorted_type_id.append(settings.atom_type_id[file_set][old])
        sorted_fract_abc.append([
            None,
            sc.fract_abc[old][1],
            sc.fract_abc[old][2],
            sc.fract_abc[old][3],
        ])
        sorted_direct_abc.append([
            None,
            sc.direct_abc[old][1],
            sc.direct_abc[old][2],
            sc.direct_abc[old][3],
        ])
        sorted_direct_xyz.append([
            None,
            sc.direct_xyz[old][1],
            sc.direct_xyz[old][2],
            sc.direct_xyz[old][3],
        ])

    # Map original XANES atom numbers to their sorted positions.
    num_xanes = len(settings.xanes_atoms)
    sorted_xanes_atoms = [0] * (num_xanes + 1)
    if file_set == 0:
        pass  # all zeros
    else:
        target = settings.xanes_atoms[file_set - 1]  # 0-indexed list → 1-based atom
        for new_pos in range(1, num_atoms + 1):
            if index_map[new_pos] == target:
                sorted_xanes_atoms[file_set] = new_pos
                break

    # Write the datSkl.map file.  Beyond the DAT# <-> SKELETON#
    #   atom-number mapping, each row records the site's element
    #   symbol, OLCAO species number, and potential-type number.
    #   The initial-potential database producer reads these back at
    #   harvest to assemble the DESIGN 5.2.1 entry label
    #   <reference_id>-<element><species>-t<type>-a<site> without
    #   re-deriving the species/type assignment, which is settled
    #   here during input preparation (TODO C87).  Older readers
    #   that only consume the first two columns (the dat<->skl
    #   numbering) are unaffected: they split on whitespace and the
    #   extra columns trail to the right.
    map_path = os.path.join(INPUTS_DIR, DAT_SKL_MAP)
    with open(map_path, "w") as f:
        f.write(f"{'DAT#':>10s} {'SKELETON#':>10s} "
                f"{'ELEMENT':>10s} {'SPECIES':>10s} "
                f"{'TYPE':>10s}\n")
        for new_pos in range(1, num_atoms + 1):
            old_atom = index_map[new_pos]
            element_symbol = (
                settings.atom_element_name[old_atom].lower())
            f.write(f"{new_pos:10d} {old_atom:10d} "
                    f"{element_symbol:>10s} "
                    f"{sorted_spec_id[new_pos]:10d} "
                    f"{sorted_type_id[new_pos]:10d}\n")

    return (sorted_elem_id, sorted_spec_id, sorted_type_id,
            sorted_fract_abc, sorted_direct_abc, sorted_direct_xyz,
            sorted_xanes_atoms, index_map)


def _get_num_atoms_of_type(settings, file_set, sorted_elem_id,
                           sorted_spec_id, sorted_type_id,
                           cumulative_num_types, total_num_types):
    """Count the number of atoms belonging to each sequential type.

    Parameters
    ----------
    settings : ScriptSettings
    file_set : int
    sorted_elem_id, sorted_spec_id, sorted_type_id : lists (1-indexed)
    cumulative_num_types : list of lists (1-indexed)
    total_num_types : int

    Returns
    -------
    num_atoms_of_type : list
        ``num_atoms_of_type[seq_type]`` = count.  1-indexed.
    """
    nat = [0] * (total_num_types + 1)  # 1-indexed

    for atom in range(1, settings.num_atoms + 1):
        seq_type = (sorted_type_id[atom] +
                    cumulative_num_types[sorted_elem_id[atom]]
                                        [sorted_spec_id[atom]])
        nat[seq_type] += 1

    return nat


def _print_structure(settings, sc, file_set, sorted_elem_id, sorted_spec_id,
                     sorted_type_id, sorted_direct_xyz,
                     cumulative_num_types, total_num_types):
    """Write the ``structure.dat`` file.

    This file tells the Imago Fortran programs where the atoms are and
    how they are typed.  It contains:

    * ``CELL_VECTORS`` — the 3×3 real-space lattice matrix (in Bohr).
    * ``NUM_ATOM_SITES`` — the total number of atoms.
    * ``NUM_TYPE_X_Y_Z_ELEM`` — for each atom: sequential number,
      sequential type ID, Cartesian x/y/z (Bohr), and element symbol.
    * ``NUM_POTENTIAL_SITES`` — same block repeated for potential sites
      (in Imago the atom sites and potential sites are identical).

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    file_set : int
    sorted_elem_id, sorted_spec_id, sorted_type_id : lists (1-indexed)
    sorted_direct_xyz : list of lists (1-indexed)
    cumulative_num_types : list of lists (1-indexed)
    total_num_types : int
    """
    path = os.path.join(INPUTS_DIR, STRUCTURE)
    with open(path, "w") as f:
        # Cell vectors.
        f.write("CELL_VECTORS\n")
        for abc in range(1, 4):
            f.write(f"{sc.real_lattice[abc][1]:26.18f}"
                    f"{sc.real_lattice[abc][2]:26.18f}"
                    f"{sc.real_lattice[abc][3]:26.18f}\n")

        # Number of atom sites.
        f.write("NUM_ATOM_SITES\n")
        f.write(f"{settings.num_atoms:<5d}\n")

        # Atom positions.
        f.write("NUM_TYPE_X_Y_Z_ELEM\n")
        for atom in range(1, settings.num_atoms + 1):
            seq_type = (sorted_type_id[atom] +
                        cumulative_num_types[sorted_elem_id[atom]]
                                            [sorted_spec_id[atom]])
            elem = settings.element_list[sorted_elem_id[atom]]
            f.write(f"{atom:5d} {seq_type:5d} "
                    f"{sorted_direct_xyz[atom][1]:20.14f} "
                    f"{sorted_direct_xyz[atom][2]:20.14f} "
                    f"{sorted_direct_xyz[atom][3]:20.14f} "
                    f"{elem:>2s}\n")

        # Potential sites (identical to atom sites in Imago).
        f.write("NUM_POTENTIAL_SITES\n")
        f.write(f"{settings.num_atoms:<5d}\n")
        f.write("NUM_TYPE_X_Y_Z_ELEM\n")
        for atom in range(1, settings.num_atoms + 1):
            seq_type = (sorted_type_id[atom] +
                        cumulative_num_types[sorted_elem_id[atom]]
                                            [sorted_spec_id[atom]])
            elem = settings.element_list[sorted_elem_id[atom]]
            f.write(f"{atom:5d} {seq_type:5d} "
                    f"{sorted_direct_xyz[atom][1]:20.14f} "
                    f"{sorted_direct_xyz[atom][2]:20.14f} "
                    f"{sorted_direct_xyz[atom][3]:20.14f} "
                    f"{elem:>2s}\n")


def _print_imago_input(settings, sc, file_set,
                       sorted_elem_id, sorted_spec_id, sorted_type_id,
                       sorted_xanes_atoms, cumulative_num_types,
                       total_num_types, num_atoms_of_type):
    """Write ``imago.dat`` — the main Imago control file.

    This is the largest output file produced by makeinput.  It contains
    everything the Imago programs need beyond the structure and k-points:

    * Title
    * Atomic orbital basis set for each type (from contracted wave functions)
    * Potential function for each type (SCF starting potential)
    * Exchange-correlation mesh parameters
    * State counts and electron count
    * SCF convergence parameters
    * DOS, bond, SYBD, OPTC, NLOP, SIGE, PACS, field, LOEN parameters
    * END_OF_DATA marker

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    file_set : int
    sorted_elem_id, sorted_spec_id, sorted_type_id : lists (1-indexed)
    sorted_xanes_atoms : list
    cumulative_num_types : list of lists (1-indexed)
    total_num_types : int
    num_atoms_of_type : list (1-indexed)

    Returns
    -------
    num_total_core_states : list
        [0, MB, FB, EB] total core states per basis set type.
    num_total_vale_states : list
        [0, MB, FB, EB] total valence states per basis set type.
    num_core_xanes : int
        Number of core orbitals that could be excited (for XANES).
    xanes_control : list
        XANES excitation control strings (1-indexed).
    max_num_atom_alphas : int
        Maximum number of atom Gaussian alphas across all types.
    pot_dim : int
        Total number of potential terms in this file set.
    nuc_charge : float
        Total nuclear charge in the system.
    """
    from math import floor

    imago_path = os.path.join(INPUTS_DIR, IMAGO_DAT)
    imago_fh = open(imago_path, "w")

    # Title.
    imago_fh.write("TITLE\n")
    title_str = " ".join(sc.system_title[1:])
    imago_fh.write(f"{title_str}\n")
    imago_fh.write("END_TITLE\n")

    # Number of atom types.
    imago_fh.write("NUM_ATOM_TYPES\n")
    imago_fh.write(f"{total_num_types:<5d}\n")

    # Write each type's basis set and extract state count information.
    (num_total_core_states, num_total_vale_states,
     num_core_xanes, xanes_control, max_num_atom_alphas) = \
        _print_basis_set(
            settings, sc, file_set, imago_fh,
            sorted_elem_id, sorted_spec_id, sorted_type_id,
            sorted_xanes_atoms, cumulative_num_types,
            total_num_types, num_atoms_of_type)

    # Number of potential types.
    imago_fh.write("NUM_POTENTIAL_TYPES\n")
    imago_fh.write(f"{total_num_types:<5d}\n")

    # Write each type's potential function.
    pot_dim, nuc_charge = _print_scf_pot(
        settings, sc, file_set, imago_fh,
        sorted_elem_id, sorted_spec_id, sorted_type_id,
        sorted_xanes_atoms, cumulative_num_types,
        total_num_types, num_atoms_of_type)

    # Exchange correlation mesh.
    imago_fh.write("PRINT_XC_MESH\n")
    imago_fh.write("0\n")
    imago_fh.write("NUM_ANGULAR_SAMPLE_VECTORS\n")
    imago_fh.write(f"{settings.num_samp_vectors}\n")
    imago_fh.write("WTIN_WTOUT\n")
    imago_fh.write(f"{settings.xc_in_weight} {settings.xc_out_weight}\n")
    imago_fh.write("RADIAL_SAMPLE-IN_OUT_SPACING\n")
    imago_fh.write(f"{settings.xc_in_samp} {settings.xc_out_samp}"
                   f" {settings.xc_spacing_samp}\n")

    # Compute the number of electrons and states.
    num_electrons, num_states_used = _get_elec_and_states(
        settings, nuc_charge, num_total_core_states, num_total_vale_states)

    # Shared input data section.
    imago_fh.write("SHARED_INPUT_DATA\n")

    # Space group.
    imago_fh.write("SPACE_GROUP\n")
    imago_fh.write(f"{settings.space_group_num} {settings.space_group_sub_num}\n")

    # Cutoffs.
    imago_fh.write("BASISFUNCTION_AND_ELECTROSTATIC_CUTOFFS\n")
    imago_fh.write(f"    1.00000000E-{settings.bf_cutoff}"
                   f"    1.00000000E-{settings.es_cutoff}\n")

    # States.
    imago_fh.write("NUM_STATES_TO_USE\n")
    imago_fh.write(f"{num_states_used[1]} {num_states_used[2]}"
                   f" {num_states_used[3]}\n")

    # Electrons.
    imago_fh.write("NUM_ELECTRONS\n")
    imago_fh.write(f"{int(num_electrons)}\n")

    # Net charge of the cell, in units of the proton charge.  Written
    #   for every cell, zero included: the engine counts the electrons
    #   of the neutral cell from its own data and stops unless
    #   NUM_ELECTRONS equals that count less this charge, so an
    #   electron count edited by hand cannot make a charged cell that
    #   nobody asked for.
    imago_fh.write("NET_CHARGE\n")
    imago_fh.write(f"{int(settings.net_charge)}\n")

    # Thermal smearing.
    imago_fh.write("THERMAL_SMEARING_SIGMA__SIGMA_CUTOFF\n")
    imago_fh.write(f"{settings.therm_smear_main} 11.5\n")

    # Fermi level search limit.
    imago_fh.write("FERMI_LEVEL_SEARCH_LIMIT\n")
    imago_fh.write("13.6\n")

    # Main (SCF) input data.
    imago_fh.write("MAIN_INPUT_DATA\n")
    imago_fh.write("LAST_ITERATION\n")
    imago_fh.write(f"{settings.num_iter_main}\n")
    imago_fh.write("CONVERGENCE_TEST\n")
    imago_fh.write(f"{settings.converg_main}\n")
    # The limits on the change of the total energy, the valence
    #   density and the magnetic moments between SCF iterations.  The
    #   engine reads these three entries in this order directly after
    #   CONVERGENCE_TEST.  Zero means "reported, not required".  Each
    #   number is rebuilt from a float so that only a number can be
    #   written, whatever the rc file or the option supplied.
    imago_fh.write("CONVERGENCE_TEST__ENERGY\n")
    imago_fh.write(f"{float(settings.converg_energy_main)!r}\n")
    imago_fh.write("CONVERGENCE_TEST__DENSITY\n")
    imago_fh.write(f"{float(settings.converg_density_main)!r}\n")
    imago_fh.write("CONVERGENCE_TEST__SPIN\n")
    imago_fh.write(f"{float(settings.converg_spin_main)!r}\n")
    imago_fh.write("XC_CODE\n")
    imago_fh.write(f"{settings.xc_code}\n")
    imago_fh.write("FEEDBACK_LEVEL\n")
    imago_fh.write("2\n")
    imago_fh.write("RELAXATION_FACTOR\n")
    imago_fh.write("0.2\n")
    imago_fh.write("EACH_ITER_FLAGS__TDOS\n")
    imago_fh.write(f"{settings.iter_tdos}\n")
    imago_fh.write("PLUSUJ_FORM__NUM_ITEMS\n")
    imago_fh.write("0 0      ! 0,1,2: elements, types, atoms; num items\n")
    imago_fh.write("ID__U__J\n")
    imago_fh.write("NUM_SPLIT_TYPES__DEFAULT_SPLIT\n")
    imago_fh.write(f"0 {settings.spin_main}\n")
    imago_fh.write("TYPE_ID__SPIN_SPLIT_FACTOR\n")

    # Dipole input data.
    imago_fh.write("DIPOLE_INPUT_DATA\n")
    imago_fh.write("DIPOLE_CENTER\n")
    imago_fh.write("0.0 0.0 0.0    ! FractABC: center about which"
                   " to compute the dipole.\n")

    # DOS input data.
    imago_fh.write("DOS_INPUT_DATA\n")
    imago_fh.write(f"{settings.e_delta_dos} {settings.sigma_dos}"
                   f"              ! DOS Delta Energy, DOS sigma broadening"
                   f" (FWHM)\n")
    imago_fh.write(f"{settings.emin_dos} {settings.emax_dos}"
                   f"                 ! DOS EMIN and EMAX\n")
    imago_fh.write(f"{settings.detail_code_pdos}"
                   f" ! PDOS ctrl flag: 0 t; 1 a total; 2 a nl; 3 a nlm\n")

    # Bond input data.
    imago_fh.write("BOND_INPUT_DATA\n")
    imago_fh.write(f"{settings.max_len_bond}"
                   f"                     ! MAXIMUM BOND LENGTH\n")
    imago_fh.write(f"{settings.e_delta_bond} {settings.sigma_bond}"
                   f"               ! BOND Delta Energy,"
                   f" BOND sigma broadening\n")
    imago_fh.write(f"{settings.emin_bond} {settings.emax_bond}"
                   f"                  ! BOND EMIN and EMAX\n")
    imago_fh.write(f"{settings.output_bondq}"
                   f"        ! Flag for BONDQ output style 0=new a; 1=old t\n")
    imago_fh.write(f"{settings.bond_3c}"
                   f"                         ! Flag for 3C-BOND\n")
    imago_fh.write(f"{settings.max_neighbor_bond}"
                   f"                     ! Max # neighbor atoms\n")

    # SYBD input data.
    imago_fh.write("SYBD_INPUT_DATA\n")
    _process_sybd_path(settings, sc, imago_fh)

    # MTOP input data.  kp_mesh_pscf is 1-indexed; the three mesh
    # counts live in slots 1..3.
    imago_fh.write("MTOP_INPUT_DATA\n")
    imago_fh.write(f"{settings.kp_mesh_pscf[1]} {settings.kp_mesh_pscf[2]}"
                   f" {settings.kp_mesh_pscf[3]} # PSCF\n")
    imago_fh.write("0.0 0.0 0.0 # Shift\n")

    # PACS (XANES/ELNES) input data.
    imago_fh.write("PACS_INPUT_DATA\n")
    imago_fh.write(f"{sorted_xanes_atoms[file_set]}"
                   f"                       ! Excited atom number\n")
    imago_fh.write(f"{settings.e_delta_pacs} {settings.sigma_pacs}"
                   f"               ! PACS delta Energy,"
                   f" PACS sigma factor\n")
    imago_fh.write(f"{settings.onset_slack_pacs}"
                   f" {settings.energy_window_pacs}"
                   f"               ! Energy slack before onset,"
                   f" energy window\n")
    imago_fh.write(f"{num_core_xanes}"
                   f"                    ! Number of possible core"
                   f" orbitals to excite\n")
    for orbital in range(1, num_core_xanes + 1):
        imago_fh.write(f"{xanes_control[orbital]}"
                       f" -1 ! QN_n QN_l Init1 Init2 TEDiff\n")

    # Optical properties input data.
    imago_fh.write("OPTC_INPUT_DATA\n")
    imago_fh.write(f"{settings.e_cutoff_optc}"
                   f"                    ! OPTC energy cutoff\n")
    imago_fh.write(f"{settings.e_trans_optc}"
                   f"                     ! OPTC energy trans\n")
    imago_fh.write(f"{settings.e_delta_optc}"
                   f"                     ! OPTC delta energy\n")
    imago_fh.write(f"{settings.sigma_optc}"
                   f"                      ! OPTC broadening\n")
    imago_fh.write(f"{settings.detail_code_poptc}"
                   f"                ! POPTC 0N;1t;2tnl;3a;4anl\n")
    imago_fh.write(f"{settings.cartesian_code_optc}"
                   f"                ! OPTC dir 0iso;1xyz;2tensor\n")
    imago_fh.write(f"{settings.cartesian_code_poptc}"
                   f"                ! POPTC dir 0iso;1xyz;2tensor\n")

    # Nonlinear optical properties.
    imago_fh.write("NLOP_INPUT_DATA\n")
    imago_fh.write(f"{settings.e_cutoff_nlop}"
                   f"                    ! NLOP energy cutoff\n")
    imago_fh.write(f"{settings.e_trans_nlop}"
                   f"                     ! NLOP energy trans\n")
    imago_fh.write(f"{settings.e_delta_nlop}"
                   f"                     ! NLOP delta energy\n")
    imago_fh.write(f"{settings.sigma_nlop}"
                   f"                      ! NLOP broadening\n")

    # Sigma(E) input data.
    imago_fh.write("SIGE_INPUT_DATA\n")
    imago_fh.write(f"{settings.e_cutoff_sige}"
                   f"                    ! SIGE energy cutoff\n")
    imago_fh.write(f"{settings.e_trans_sige}"
                   f"                     ! SIGE energy trans\n")
    imago_fh.write(f"{settings.e_delta_sige}"
                   f"                     ! SIGE delta energy\n")
    imago_fh.write(f"{settings.sigma_sige}"
                   f"                      ! SIGE broadening\n")

    # Field input data.
    imago_fh.write("FIELD_INPUT_DATA\n")
    imago_fh.write("10 10 10"
                   "                      ! a,b,c # of mesh points\n")
    imago_fh.write("-100000.0 100000.0"
                   "            ! min,max range of energy\n")
    imago_fh.write("1 1 1 1"
                   "                       ! 0/1 for psi, psi^2, rho, pot\n")
    imago_fh.write("1"
                   "                             ! 1=Produce XDMF+HDF5 output\n")
    imago_fh.write("1"
                   "                             ! 1=Produce 1D profile output\n")
    imago_fh.write("1"
                   "                             ! 1=Produce dipole output\n")

    # Local environment (LOEN) input data.  The cutoff is the radial
    #   reach of the neighbor list (Bohr): it must enclose at least the
    #   first coordination shell of every atom, including large, loosely
    #   bonded cations whose first shell sits farther out, or those atoms
    #   get an empty neighbor list and an all-zero (useless) descriptor.
    #   9.0 Bohr (about 4.76 Angstrom) comfortably encloses first shells
    #   across atom sizes; max_neigh (50) caps the per-site neighbor list
    #   and must be large enough for that reach -- a denser shell within
    #   9.0 Bohr can hold a few dozen neighbors.
    #   The six values come from the settings (built-in defaults above, or
    #   the -loeninput override an orchestrator like makegroups.py supplies);
    #   the engine reads the leading number(s) on each line and treats the
    #   trailing "! ..." as a comment, so only one separating space is
    #   required before it.
    imago_fh.write("LOEN_INPUT_DATA\n")
    imago_fh.write(f"{settings.loen_code}"
                   "                          ! Method: 1 Bispec. Comp.\n")
    imago_fh.write(f"{settings.loen_twoj1} {settings.loen_twoj2}"
                   "                        ! Bispec-Comp.: 2j1 2j2\n")
    imago_fh.write(f"{settings.loen_max_neigh} {settings.loen_cutoff} "
                   f"{settings.loen_angle_squeeze}"
                   "                ! max_neigh cutoff angleSqueeze\n")

    # End of data marker.
    imago_fh.write("END_OF_DATA\n")

    imago_fh.close()

    return (num_total_core_states, num_total_vale_states,
            num_core_xanes, xanes_control,
            max_num_atom_alphas, pot_dim, nuc_charge)


def _print_basis_set(settings, sc, file_set, imago_fh,
                     sorted_elem_id, sorted_spec_id, sorted_type_id,
                     sorted_xanes_atoms, cumulative_num_types,
                     total_num_types, num_atoms_of_type):
    """Write the basis set section of imago.dat and extract state counts.

    For each (element, species, type) triplet, this function:
    1. Determines the correct basis set file (normal or nocore for XANES).
    2. Writes the ``ATOM_TYPE_ID__SEQUENTIAL_NUMBER`` header and the type
       label.
    3. Appends the entire contracted wave-function file.
    4. Parses the file to extract:
       - The number of Gaussian terms per orbital angular momentum channel.
       - The number of core and valence orbitals.
       - The number of core and valence states for each basis set size
         (minimal, full, extended).
    5. For XANES target atoms, determines which core orbitals could be
       excited.

    Parameters
    ----------
    (see _print_imago_input for parameter descriptions)

    Returns
    -------
    num_total_core_states, num_total_vale_states : lists [0, MB, FB, EB]
    num_core_xanes : int
    xanes_control : list (1-indexed)
    max_num_atom_alphas : int
    """
    from math import floor

    # If this is not a XANES file set, ensure num_core_xanes starts at 0.
    if file_set == 0:
        num_core_xanes = 0
    else:
        num_core_xanes = 0  # will be updated if needed

    # Initialise total state counts for MB, FB, EB.
    num_total_core_states = [0, 0, 0, 0]
    num_total_vale_states = [0, 0, 0, 0]
    max_num_atom_alphas = settings.max_num_atom_alphas
    xanes_control = [None]  # 1-indexed, filled for XANES

    for element in range(1, settings.num_elements + 1):
        for species in range(1, settings.num_species[element] + 1):
            for type_id in range(1, settings.num_types[file_set][element][species] + 1):
                seq_type = type_id + cumulative_num_types[element][species]

                # Determine if this type is the XANES target atom's type.
                is_xanes = 0
                if (settings.xanes == 1 and file_set > 0 and
                        sorted_xanes_atoms[file_set] > 0):
                    xa = sorted_xanes_atoms[file_set]
                    if (sorted_elem_id[xa] == element and
                            sorted_spec_id[xa] == species and
                            sorted_type_id[xa] == type_id):
                        is_xanes = 1

                # Select the appropriate basis file and label.
                if is_xanes == 1:
                    curr_basis = settings.basis_files_nc[element][species]
                    elem_name = settings.element_list[element]
                    type_label = f"C{elem_name}{species}_{type_id}"
                    incl_core_basis = settings.basis_files[element][species]
                else:
                    curr_basis = settings.basis_files[element][species]
                    elem_name = settings.element_list[element]
                    type_label = f"{elem_name}{species}_{type_id}"

                # Write the header.
                imago_fh.write("ATOM_TYPE_ID__SEQUENTIAL_NUMBER\n")
                imago_fh.write(f"{element:<5d} {species:<5d} {type_id:<5d}"
                               f"     {seq_type}\n")
                imago_fh.write("ATOM_TYPE_LABEL\n")
                imago_fh.write(f"{type_label}\n")

                # Append the basis file contents.
                basis_path = os.path.join(INPUT_TEMP, curr_basis)
                with open(basis_path, "r") as bf:
                    basis_lines = bf.readlines()
                imago_fh.writelines(basis_lines)

                # Parse the basis file for state information.
                # Line 0: header line (skip)
                # Line 1: number of terms per orbital angular momentum
                line_idx = 1
                num_terms = [int(x) for x in basis_lines[line_idx].split()]
                num_term_lines = []
                for nt in num_terms:
                    if nt % 4 == 0:
                        num_term_lines.append(nt // 4)
                    else:
                        num_term_lines.append(nt // 4 + 1)

                if num_terms[0] > max_num_atom_alphas:
                    max_num_atom_alphas = num_terms[0]

                # Skip: alphas header (1 line) + alpha values
                line_idx += 1  # now on alphas header
                line_idx += 1  # now on first alpha line
                line_idx += num_term_lines[0]  # past alpha lines

                # Core orbitals header + count
                line_idx += 1  # "NUM_CORE_ORBITALS" or similar header
                core_vals = [int(x) for x in basis_lines[line_idx].split()]
                num_core_orbitals = core_vals[0]  # MB count (same for all)

                # Get core states.
                if num_core_orbitals > 0:
                    num_core_states = _get_orbital_states(
                        basis_lines, line_idx + 1, num_core_orbitals,
                        num_term_lines)
                else:
                    num_core_states = [0, 0, 0, 0]

                # Skip past core orbital data to get to valence.  When there
                # is at least one core orbital, the file layout after the
                # NUM_CORE_RADIAL_FNS count line is:
                #     NL_RADIAL_FUNCTIONS  (header)
                #     <per-orbital data lines>
                #     NUM_VALE_RADIAL_FNS  (header)
                # Elements with zero core orbitals (e.g. hydrogen) omit the
                # NL_RADIAL_FUNCTIONS header entirely and jump straight from
                # the NUM_CORE_RADIAL_FNS count line to NUM_VALE_RADIAL_FNS,
                # so the skip in that case is just the single count line.
                if num_core_orbitals > 0:
                    skip = _count_orbital_lines(
                        basis_lines, line_idx + 1, num_core_orbitals,
                        num_term_lines)
                    line_idx += 1 + skip  # past NL_RADIAL_FUNCTIONS + data
                else:
                    line_idx += 1  # step past the "0 0 0" count line only

                # Valence orbitals header + count
                line_idx += 1  # header line
                vale_vals = [int(x) for x in basis_lines[line_idx].split()]
                num_vale_orbitals = vale_vals[2] if len(vale_vals) > 2 else vale_vals[0]  # EB

                if num_vale_orbitals > 0:
                    num_vale_states = _get_orbital_states(
                        basis_lines, line_idx + 1, num_vale_orbitals,
                        num_term_lines)
                else:
                    num_vale_states = [0, 0, 0, 0]

                # Accumulate total states.
                for basis_set in range(1, 4):
                    num_total_core_states[basis_set] += (
                        num_core_states[basis_set] *
                        num_atoms_of_type[seq_type])
                    num_total_vale_states[basis_set] += (
                        num_vale_states[basis_set] *
                        num_atoms_of_type[seq_type])

                # For XANES target atoms, determine excitable core orbitals.
                if is_xanes == 1:
                    incl_path = os.path.join(INPUT_TEMP, incl_core_basis)
                    with open(incl_path, "r") as ibf:
                        incl_lines = ibf.readlines()

                    # Parse the included-core file to find core orbital specs.
                    il = 1  # terms line
                    i_terms = [int(x) for x in incl_lines[il].split()]
                    i_term_lines = []
                    for it in i_terms:
                        if it % 4 == 0:
                            i_term_lines.append(it // 4)
                        else:
                            i_term_lines.append(it // 4 + 1)

                    # Skip to core orbital count.
                    il += 1 + 1 + i_term_lines[0]  # header + alphas header + alphas
                    il += 1  # core orbitals header
                    i_core_vals = [int(x) for x in incl_lines[il].split()]
                    num_core_xanes = i_core_vals[0]

                    # Read NL_RADIAL_FUNCTIONS header.
                    il += 1

                    xanes_control = [None]
                    for orbital in range(1, num_core_xanes + 1):
                        # Number of components for this orbital.
                        il += 1
                        comp_vals = [int(x) for x in incl_lines[il].split()]
                        num_components = comp_vals[0]

                        for component in range(1, num_components + 1):
                            il += 1
                            vals = incl_lines[il].split()
                            qn_n = int(vals[0])
                            qn_l = int(vals[1])

                            # Look up initial XANES states.
                            if (qn_n in INIT_XANES_STATES and
                                    qn_l in INIT_XANES_STATES[qn_n]):
                                init1, init2 = INIT_XANES_STATES[qn_n][qn_l]
                            else:
                                init1, init2 = 0, 0

                            xanes_control.append(
                                f"{qn_n} {qn_l} {init1} {init2}")

                            # Skip coefficient lines.
                            if qn_l < len(i_term_lines):
                                il += i_term_lines[qn_l]

    return (num_total_core_states, num_total_vale_states,
            num_core_xanes, xanes_control, max_num_atom_alphas)


def _get_orbital_states(basis_lines, start_line, num_orbitals, num_term_lines):
    """Count the number of states represented by a set of orbitals.

    This parses the NL_RADIAL_FUNCTIONS section of a contracted wave-function
    file.  Each orbital has a "basis tag" (1=MB, 2=FB, 3=EB) indicating
    which basis set sizes include it.  The number of states contributed by
    each orbital component is found in the orbital specification line
    (field index 3), divided by 2 (because the file stores spin-degenerate
    counts, e.g. s states have numStates=2 representing 1 spatial state).

    Parameters
    ----------
    basis_lines : list of str
        The full file contents.
    start_line : int
        Line index of the NL_RADIAL_FUNCTIONS header.
    num_orbitals : int
    num_term_lines : list of int
        Number of coefficient lines per angular momentum channel.

    Returns
    -------
    num_states : list
        [0, MB_states, FB_states, EB_states].
    """
    num_states = [0, 0, 0, 0]
    il = start_line  # NL_RADIAL_FUNCTIONS header
    il += 1  # skip header

    for orbital in range(num_orbitals):
        vals = basis_lines[il].split()
        num_components = int(vals[0])
        basis_tag = int(vals[1])
        il += 1

        for component in range(num_components):
            vals = basis_lines[il].split()
            qn_l = int(vals[1])
            n_states = int(vals[3])
            il += 1

            for basis_set in range(1, 4):
                if basis_tag <= basis_set:
                    num_states[basis_set] += n_states // 2

            # Skip coefficient lines.
            if qn_l < len(num_term_lines):
                il += num_term_lines[qn_l]

    return num_states


def _count_orbital_lines(basis_lines, start_line, num_orbitals,
                         num_term_lines):
    """Count the number of lines occupied by orbital data.

    Used to skip past the core orbital section to reach the valence section.

    Parameters
    ----------
    basis_lines : list of str
    start_line : int
        Line index of the NL_RADIAL_FUNCTIONS header.
    num_orbitals : int
    num_term_lines : list of int

    Returns
    -------
    int
        Total number of lines (including the header).
    """
    il = start_line
    il += 1  # NL_RADIAL_FUNCTIONS header

    for orbital in range(num_orbitals):
        vals = basis_lines[il].split()
        num_components = int(vals[0])
        il += 1

        for component in range(num_components):
            vals = basis_lines[il].split()
            qn_l = int(vals[1])
            il += 1
            if qn_l < len(num_term_lines):
                il += num_term_lines[qn_l]

    return il - start_line


def _print_scf_pot(settings, sc, file_set, imago_fh,
                   sorted_elem_id, sorted_spec_id, sorted_type_id,
                   sorted_xanes_atoms, cumulative_num_types,
                   total_num_types, num_atoms_of_type):
    """Write the SCF potential section of imago.dat and the scfV.dat file.

    For each (element, species, type) triplet:
    1. Write the ``POTENTIAL_TYPE_ID__SEQUENTIAL_NUMBER`` header and label
       into ``imago.dat``.
    2. Read the potential function definition from the database file and
       write it into ``imago.dat``, applying any potential modifications
       if ``-modpot`` was specified on the command line.
    3. Read the potential coefficients and accumulate them for ``scfV.dat``.
    4. Track the total nuclear charge and potential dimension.

    The ``scfV.dat`` file contains the starting SCF potential in Gaussian
    analytical form.  It has spin-up and spin-down sections (both identical
    to start) and a stub for +U/+J terms.

    Parameters
    ----------
    (see _print_imago_input)

    Returns
    -------
    pot_dim : int
        Total number of potential Gaussian terms.
    nuc_charge : float
        Total nuclear charge summed over all atoms.
    """
    scf_path = os.path.join(INPUTS_DIR, POTENTIAL)
    scf_fh = open(scf_path, "w")

    scf_fh.write(f"NUM_TYPES {total_num_types}\n")

    nuc_charge = 0.0
    pot_dim = 0
    scf_coeffs = []

    for element in range(1, settings.num_elements + 1):
        for species in range(1, settings.num_species[element] + 1):
            for type_id in range(1, settings.num_types[file_set][element][species] + 1):
                seq_type = type_id + cumulative_num_types[element][species]
                elem_name = settings.element_list[element]

                # Determine XANES label.
                is_xanes = 0
                if (settings.xanes == 1 and file_set > 0 and
                        sorted_xanes_atoms[file_set] > 0):
                    xa = sorted_xanes_atoms[file_set]
                    if (sorted_elem_id[xa] == element and
                            sorted_spec_id[xa] == species and
                            sorted_type_id[xa] == type_id):
                        is_xanes = 1

                if is_xanes == 1:
                    type_label = f"C{elem_name}{species}_{type_id}"
                else:
                    type_label = f"{elem_name}{species}_{type_id}"

                imago_fh.write("POTENTIAL_TYPE_ID__SEQUENTIAL_NUMBER\n")
                imago_fh.write(f"{element:<5d} {species:<5d} {type_id:<5d}"
                               f"     {seq_type}\n")
                imago_fh.write("POTENTIAL_TYPE_LABEL\n")
                imago_fh.write(f"{type_label}\n")

                # Read the potential function definition.
                pot_file = settings.pot_files[element][species]
                pot_path = os.path.join(INPUT_TEMP, pot_file)
                with open(pot_path, "r") as pf:
                    pot_lines = pf.readlines()

                # Line 0: species header
                imago_fh.write(pot_lines[0])

                # Line 1: nuclear charge line
                imago_fh.write(pot_lines[1])
                charge_vals = pot_lines[1].split()
                nuc_charge += float(charge_vals[0]) * num_atoms_of_type[seq_type]

                # Lines 2-4: covalent radius, value, num alphas
                imago_fh.write(pot_lines[2])
                imago_fh.write(pot_lines[3])
                imago_fh.write(pot_lines[4])

                # Lines 5-6-7: num terms, ALPHAS label, alpha range
                # Check for potential modification.
                if (settings.mod_element_name.lower() ==
                        elem_name.lower() and settings.mod_pot == 1):
                    imago_fh.write(f"{settings.num_mod_terms}\n")
                    pot_dim += settings.num_mod_terms
                    imago_fh.write("ALPHAS\n")
                    imago_fh.write(f"{settings.min_mod_term:14.8e}"
                                   f"  {settings.max_mod_term:14.8e}\n")
                else:
                    imago_fh.write(pot_lines[5])
                    nt_vals = pot_lines[5].split()
                    pot_dim += int(nt_vals[0])
                    imago_fh.write(pot_lines[6])
                    imago_fh.write(pot_lines[7])

                # Read the coefficient file.
                coeff_file = settings.coeff_files[element][species]
                coeff_path = os.path.join(INPUT_TEMP, coeff_file)
                with open(coeff_path, "r") as cf:
                    temp_coeffs = cf.readlines()

                # Apply potential modification to coefficients if needed.
                if (settings.mod_element_name.lower() ==
                        elem_name.lower() and settings.mod_pot == 1):
                    n_existing = len(temp_coeffs) - 1  # first line is count
                    if settings.num_mod_terms < n_existing:
                        temp_coeffs = temp_coeffs[:settings.num_mod_terms + 1]
                        temp_coeffs[0] = f" {settings.num_mod_terms}\n"
                    elif settings.num_mod_terms > n_existing:
                        for _ in range(n_existing, settings.num_mod_terms):
                            temp_coeffs.append(
                                "    0.00000000        0.00000000"
                                " 0.0 0.0 0.0\n")
                        temp_coeffs[0] = f" {settings.num_mod_terms}\n"

                scf_coeffs.extend(temp_coeffs)

    # Write spin-up, spin-down, and +U/+J stub.
    scf_fh.write(" TOTAL__OR__SPIN_UP\n")
    scf_fh.writelines(scf_coeffs)
    scf_fh.write(" SPIN_DN\n")
    scf_fh.writelines(scf_coeffs)
    scf_fh.write("NUM__PLUSUJ__TERMS\n")
    scf_fh.write("0\n")
    scf_fh.write(" TOTAL__OR__SPIN_UP\n")
    scf_fh.write(" SPIN_DN\n")

    scf_fh.close()

    return pot_dim, nuc_charge


def _get_elec_and_states(settings, nuc_charge, num_total_core_states,
                         num_total_vale_states):
    """Compute the number of electrons and states to use.

    After orthogonalization, the number of electrons in the calculation is
    the total nuclear charge minus the core-state charge, less the net
    charge of the cell (settings.net_charge, in units of the proton charge,
    so that a charge of +1 removes one electron).  The number of
    states for each basis size is the lesser of (num_electrons × state_factor)
    and the total number of valence states.  It is derived from the charged
    count, so a cell with an electron added is given the states to hold it.

    Every user of the electron count (the deck, the memory estimate and the
    summary) calls this function, so the charge is applied here and nowhere
    else.  A charge that leaves no valence electron stops the script.

    Parameters
    ----------
    settings : ScriptSettings
    nuc_charge : float
    num_total_core_states : list [0, MB, FB, EB]
    num_total_vale_states : list [0, MB, FB, EB]

    Returns
    -------
    num_electrons : int
    num_states_used : list [0, MB, FB, EB]
    """
    neutral_electrons = int(nuc_charge - num_total_core_states[1] * 2)
    num_electrons = neutral_electrons - settings.net_charge
    if num_electrons < 1:
        sys.exit(f"A net charge of {settings.net_charge} leaves "
                 f"{num_electrons} valence electrons in a cell that "
                 f"holds {neutral_electrons} when neutral.")

    num_states_used = [0, 0, 0, 0]
    for basis in range(1, 4):
        if num_electrons * settings.state_factor < num_total_vale_states[basis]:
            if num_electrons % 2 == 0:
                num_states_used[basis] = int(num_electrons * settings.state_factor)
            else:
                num_states_used[basis] = int(num_electrons * settings.state_factor) + 1
        else:
            num_states_used[basis] = num_total_vale_states[basis]

    return num_electrons, num_states_used


# ---------------------------------------------------------------------
# Safe evaluation of the arithmetic found in a SYBD path file.
#
# A SYBD database file (share/sybdDB/<lattice>) states its high-symmetry
# k-point path in terms of small algebraic expressions, because the path
# vertices of a monoclinic or triclinic cell depend on the cell's own
# lattice parameters.  A file therefore holds lines such as
#
#     eta = (1.0 - b / c * cos(alpha)) / (2.0 * sin(alpha)**2)
#
# and coordinate fields such as "1.00000000-phi".  Both must be worked
# out numerically before the k-point path can be written.
#
# These expressions are DATA, but unlike the literals handled elsewhere
# they are genuine arithmetic, so ast.literal_eval is not enough: real
# operators and the trigonometric functions have to be supported.  What
# follows is therefore a small evaluator that walks the parsed syntax
# tree itself and computes only the node kinds named below.  Anything a
# SYBD file has no business containing -- an attribute lookup, a
# subscript, a comprehension, a call to anything but the whitelisted
# math functions -- has no branch here and is refused.
#
# The reason for the care: these files live in $IMAGO_DATA/sybdDB, and
# the path name is chosen automatically from the cell's symmetry, so a
# user does not necessarily know which file a run will read.  Handing
# their contents to the built-in eval would let a doctored database file
# run arbitrary code during ordinary input generation.
# ---------------------------------------------------------------------

# The functions a SYBD expression may call.  This is the same set the
#   script has always offered, kept whole so that no existing database
#   file loses vocabulary: the three that current files actually use
#   (cos, sin, tan) plus the inverse, root and reciprocal forms.
_SYBD_MATH_FUNCTIONS = {
    "cos": math.cos,
    "sin": math.sin,
    "tan": math.tan,
    "sqrt": math.sqrt,
    "acos": math.acos,
    "asin": math.asin,
    "atan": math.atan,
    "cot": lambda angle: 1.0 / math.tan(angle),
    "sec": lambda angle: 1.0 / math.cos(angle),
    "csc": lambda angle: 1.0 / math.sin(angle),
}

# The only bare names an expression may mention.  Every other name --
#   the lattice variables and the a/b/c magnitudes -- is substituted
#   textually with its number before evaluation ever begins, so by the
#   time an expression arrives here no other name should remain.
_SYBD_CONSTANTS = {"pi": math.pi}

# The arithmetic an expression may perform.
_SYBD_BINARY_OPERATORS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Div: operator.truediv,
    ast.Pow: operator.pow,
}
_SYBD_UNARY_OPERATORS = {
    ast.UAdd: operator.pos,
    ast.USub: operator.neg,
}

# Ceiling on an exponent's magnitude.  Real path equations never raise
#   anything beyond the square, so this is enormously generous; its job
#   is to stop a hostile file from writing 9**9**9, which is perfectly
#   valid arithmetic that would otherwise wedge the script computing an
#   integer with hundreds of millions of digits.
_SYBD_MAX_EXPONENT = 1000


def substitute_sybd_name(expression, name, value):
    """Replace whole-word uses of ``name`` in ``expression``.

    A SYBD expression names three kinds of quantity: the cell angles
    (``alpha``, ``beta``, ``gamma``), the lattice magnitudes (``a``,
    ``b``, ``c``), and any lattice variable defined earlier in the same
    file.  Each is replaced by its number before the expression is
    evaluated.

    The match is anchored on word boundaries, which is what makes the
    replacement safe for the single-letter magnitudes.  The letters a,
    b and c also occur inside the names of the functions an expression
    may call -- ``cos``, ``csc``, ``sec``, ``acos``, ``sqrt`` -- and
    inside longer variable names, so a plain substring replacement
    would corrupt them.  A word boundary requires a non-word character
    on each side, so ``a`` matches in ``(a ** 2`` and in ``2.0 * a``
    but not in ``alpha`` or ``acos``, and ``eta`` does not match inside
    ``zeta``.

    The value is parenthesised.  A variable that works out negative
    would otherwise change the meaning of the expression it is
    substituted into: ``mu ** 2`` becoming ``-0.1 ** 2`` is
    -(0.1**2) in Python, because exponentiation binds more tightly
    than a leading minus.  Wrapping gives ``(-0.1) ** 2``, which is
    what the algebra means.
    """

    return re.sub(rf"\b{re.escape(name)}\b", f"({value})", expression)


def evaluate_sybd_expression(expression, context):
    """Evaluate one arithmetic expression from a SYBD path file.

    Computes the value of ``expression`` -- a lattice-variable equation
    or a k-point coordinate field, with all variable names already
    substituted by their numbers -- using only the arithmetic and the
    math functions a SYBD file is permitted to use.

    The expression is parsed into a syntax tree and then walked node by
    node, computing the handful of node kinds a path expression can
    legitimately contain.  Nothing is executed: an expression that
    reaches for anything outside that set has no branch to take and is
    refused with a ValueError naming ``context``, a short phrase saying
    which file and which line the expression came from.

    Parameters
    ----------
    expression : str
        The arithmetic to evaluate, e.g. "(1.0 - 0.5 * cos(1.57)) / 2.0".
    context : str
        Where the expression came from, used in any error message.

    Returns
    -------
    float or int
        The value of the expression.
    """
    try:
        syntax_tree = ast.parse(expression, mode="eval")
    except SyntaxError as parse_error:
        raise ValueError(
            f"{context}: cannot read the expression {expression!r} -- "
            f"it is not valid arithmetic ({parse_error.msg}).") \
            from parse_error

    return _evaluate_sybd_node(syntax_tree.body, expression, context)


def _evaluate_sybd_node(node, expression, context):
    """Compute the value of one node of a SYBD expression tree.

    Recognizes numbers, the whitelisted constants, unary plus and minus,
    the five arithmetic operators, and calls to the whitelisted math
    functions.  Every other node kind falls through to the refusal at
    the end, which is what keeps the evaluator from being a general
    Python interpreter.
    """
    # A literal number.  Booleans are excluded deliberately: True is an
    #   int to Python, but it is not arithmetic anyone means to write.
    if isinstance(node, ast.Constant):
        if isinstance(node.value, bool) or \
                not isinstance(node.value, (int, float)):
            raise ValueError(
                f"{context}: the expression {expression!r} contains the "
                f"non-numeric value {node.value!r}.")
        return node.value

    # A bare name, which may only be one of the known constants.
    if isinstance(node, ast.Name):
        if node.id not in _SYBD_CONSTANTS:
            raise ValueError(
                f"{context}: the expression {expression!r} uses the "
                f"unknown name {node.id!r}.  Lattice variables must be "
                f"defined earlier in the file, and the only built-in "
                f"name is 'pi'.")
        return _SYBD_CONSTANTS[node.id]

    # Unary plus or minus, as in the leading sign of a coordinate.
    if isinstance(node, ast.UnaryOp):
        apply_unary = _SYBD_UNARY_OPERATORS.get(type(node.op))
        if apply_unary is None:
            raise ValueError(
                f"{context}: the expression {expression!r} uses an "
                f"unsupported unary operator.")
        return apply_unary(
            _evaluate_sybd_node(node.operand, expression, context))

    # Binary arithmetic.
    if isinstance(node, ast.BinOp):
        apply_binary = _SYBD_BINARY_OPERATORS.get(type(node.op))
        if apply_binary is None:
            raise ValueError(
                f"{context}: the expression {expression!r} uses an "
                f"unsupported operator.  Only + - * / and ** are "
                f"allowed.")
        left_value = _evaluate_sybd_node(node.left, expression, context)
        right_value = _evaluate_sybd_node(node.right, expression,
                                          context)

        # Guard the exponent so a hostile file cannot ask for a number
        #   with hundreds of millions of digits and hang the script.
        if isinstance(node.op, ast.Pow) and \
                abs(right_value) > _SYBD_MAX_EXPONENT:
            raise ValueError(
                f"{context}: the expression {expression!r} raises to "
                f"the power {right_value}, beyond the permitted "
                f"magnitude of {_SYBD_MAX_EXPONENT}.")

        try:
            return apply_binary(left_value, right_value)
        except ZeroDivisionError as division_error:
            raise ValueError(
                f"{context}: the expression {expression!r} divides by "
                f"zero.  Check the cell parameters this path was "
                f"chosen for.") from division_error

    # A call to one of the whitelisted math functions.  The function
    #   must be named directly: "cos(x)" is admissible, anything of the
    #   form "<something>.cos(x)" is not, because an attribute lookup is
    #   the usual first step out of a restricted evaluator.
    if isinstance(node, ast.Call):
        if not isinstance(node.func, ast.Name):
            raise ValueError(
                f"{context}: the expression {expression!r} calls "
                f"something other than a plain math function.")
        if node.func.id not in _SYBD_MATH_FUNCTIONS:
            permitted = ", ".join(sorted(_SYBD_MATH_FUNCTIONS))
            raise ValueError(
                f"{context}: the expression {expression!r} calls the "
                f"unknown function {node.func.id!r}.  Permitted "
                f"functions are: {permitted}.")
        if node.keywords:
            raise ValueError(
                f"{context}: the expression {expression!r} passes a "
                f"keyword argument to {node.func.id!r}; the math "
                f"functions take a single plain argument.")
        arguments = [_evaluate_sybd_node(argument, expression, context)
                     for argument in node.args]
        try:
            return _SYBD_MATH_FUNCTIONS[node.func.id](*arguments)
        except (TypeError, ValueError, ZeroDivisionError) as call_error:
            raise ValueError(
                f"{context}: the expression {expression!r} could not "
                f"be computed: {call_error}") from call_error

    # Anything else -- an attribute, a subscript, a comprehension, a
    #   lambda, a walrus -- is not arithmetic and is refused.
    raise ValueError(
        f"{context}: the expression {expression!r} contains a "
        f"construct that is not permitted in a path file.  Only "
        f"numbers, + - * / **, parentheses and the math functions may "
        f"appear.")


def _process_sybd_path(settings, sc, imago_fh):
    """Process the SYBD high-symmetry path file and write it to imago.dat.

    The SYBD (Symmetric Band Structure) path file lives in the sybd database
    and defines the high-symmetry k-point path through the Brillouin zone.
    The file uses symbolic variables (lattice constants a, b, c; angles
    alpha, beta, gamma; and derived quantities like eta, zeta) that must be
    substituted with numerical values for the specific crystal.

    Processing steps:

    1. Read the number of lattice-specific variables and their defining
       equations.
    2. Substitute angle names (alpha, beta, gamma) with their radian values.
    3. Substitute references to previously defined variables.
    4. Substitute lattice magnitudes (written as `` a ``, `` b ``, `` c ``
       with surrounding spaces to avoid collisions with substrings of
       function names like cos, csc, etc.).
    5. Evaluate each equation to get a numerical value.
    6. Read the path specification: number of paths, k-points per path,
       k-points per segment, and the high-symmetry k-point coordinates.
    7. For each high-symmetry k-point, substitute variables and evaluate
       the coordinate expressions.
    8. Write everything to imago.dat.
    9. If ``-printbz`` is active, also append to a BZ.1 file.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    imago_fh : file handle
        The open imago.dat file.
    """
    from structure_control import PI

    sybd_path = os.path.join(settings.sybd_db, settings.sybd_path)
    with open(sybd_path, "r") as sf:
        sybd_lines = sf.readlines()

    # Strip and split helper.
    def prep(line):
        return line.strip().split()

    line_idx = 0

    # Read the number of lattice-specific variables.
    vals = prep(sybd_lines[line_idx])
    num_latt_vars = int(vals[0])
    line_idx += 1

    # Angle names for substitution (1-indexed: alpha=1, beta=2, gamma=3).
    angle_name = ["", "alpha", "beta", "gamma"]

    variable_name = [None]  # 1-indexed
    variable_eqn = [None]   # 1-indexed (as strings initially, then floats)

    for var in range(1, num_latt_vars + 1):
        parts = sybd_lines[line_idx].strip().split(" = ", 1)
        variable_name.append(parts[0].strip())
        eqn = parts[1].strip() if len(parts) > 1 else parts[0].strip()
        line_idx += 1

        # Substitute angles (in radians).
        for angle in range(1, 4):
            eqn = substitute_sybd_name(eqn, angle_name[angle],
                                       sc.full_cell_angle[angle])

        # Substitute previously defined variables.
        for prev in range(1, var):
            eqn = substitute_sybd_name(eqn, variable_name[prev],
                                       variable_eqn[prev])

        # Substitute the lattice magnitudes a, b and c.  The match is
        # on whole words, so a magnitude is found wherever it stands --
        # at the start of an expression, or just inside a parenthesis --
        # and not inside a function name such as cos or acos.
        for axis in range(1, 4):
            eqn = substitute_sybd_name(eqn, chr(ord("a") + axis - 1),
                                       sc.full_cell_mag[axis])

        # Evaluate the equation to a number.  The expression is worked
        #   out by evaluate_sybd_expression, which computes arithmetic
        #   and the math functions but cannot execute anything else;
        #   see the block above _process_sybd_path for why that matters.
        variable_eqn.append(evaluate_sybd_expression(
            eqn, f"{sybd_path}, definition of "
                 f"'{variable_name[var]}'"))

    # Read the path specification line.
    vals = prep(sybd_lines[line_idx])
    line_idx += 1
    imago_fh.write(" ".join(vals) + "\n")
    num_paths = int(vals[0])
    num_path_kp = int(vals[1])

    # If printing BZ, open the file for appending.
    bz_fh = None
    if settings.print_bz > 0:
        bz_fh = open("BZ.1", "a")
        bz_fh.write(f"\nData.num_total_BZ_path_KP = {num_path_kp}\n")
        bz_fh.write(f"\nData.num_high_symmetry_BZ_paths = {num_paths}\n")
        bz_fh.write("\nData.num_high_symmetry_BZ_points_per_path = (")

    # Read the number of high-symmetry k-points per path.
    vals = prep(sybd_lines[line_idx])
    line_idx += 1
    imago_fh.write(" ".join(vals) + "\n")
    num_high_symm_kp = 0
    for i in range(num_paths):
        num_high_symm_kp += int(vals[i])
        if bz_fh is not None:
            if i < num_paths - 1:
                bz_fh.write(f"{vals[i]},")
            else:
                bz_fh.write(f"{vals[i]})\n")

    if bz_fh is not None:
        bz_fh.write("\nData.high_symmetry_BZ_kpoints = [\n")

    # Read and process each high-symmetry k-point.
    symm_kp_char = ""
    for kp in range(1, num_high_symm_kp + 1):
        vals = prep(sybd_lines[line_idx])
        line_idx += 1

        # Substitute variables into the first three coordinate fields.
        for axis in range(3):
            expr = vals[axis]
            for var in range(1, num_latt_vars + 1):
                expr = substitute_sybd_name(expr, variable_name[var],
                                            variable_eqn[var])
            # Remove double negatives.  Substituted values arrive
            #   parenthesised, so a negative one can no longer produce
            #   a "--" pair; this stays for any that a path file
            #   spells out by hand.
            expr = expr.replace("--", "+")
            # Work the coordinate out with the same restricted
            #   evaluator used for the variable definitions above, so
            #   that a coordinate field cannot execute code either.
            vals[axis] = str(evaluate_sybd_expression(
                expr, f"{sybd_path}, high-symmetry k-point {kp}, "
                      f"axis {axis + 1}"))

        # Write to imago.dat.
        imago_fh.write(f"{float(vals[0]):12.8f}{float(vals[1]):12.8f}"
                       f"{float(vals[2]):12.8f} {vals[3]} {vals[4]:<5s}\n")

        # Collect the first character of the label for the summary string.
        if len(vals) > 4:
            symm_kp_char += vals[4][0]

        # If printing BZ, add these k-points.
        if bz_fh is not None:
            if kp < num_high_symm_kp:
                bz_fh.write(f"[{float(vals[0]):12.8f} ,"
                            f" {float(vals[1]):12.8f} ,"
                            f" {float(vals[2]):12.8f}],\n")
            else:
                bz_fh.write(f"[{float(vals[0]):12.8f} ,"
                            f" {float(vals[1]):12.8f} ,"
                            f" {float(vals[2]):12.8f}]]\n")

    if bz_fh is not None:
        bz_fh.close()

    # Write the string of high-symmetry k-point label characters.
    imago_fh.write(f"{symm_kp_char}\n")


def _get_kp():
    """Copy k-point files from .inputTemp into the inputs directory."""
    for kp_file in [KP_SCF, KP_PSCF]:
        src = os.path.join(INPUT_TEMP, kp_file)
        dst = os.path.join(INPUTS_DIR, kp_file)
        if os.path.exists(src):
            shutil.copy2(src, dst)


def _make_imago_mi(settings, sc, sorted_elem_id, sorted_spec_id,
                   sorted_fract_abc, sorted_direct_xyz, output_file):
    """Write an imago.mi skeleton file with explicit species assignments.

    This function creates a new skeleton file (either fractional or Cartesian)
    where each atom's species assignment is explicitly recorded.  The file
    can be used to re-run makeinput with the same species assignments without
    relying on the grouping methods.

    Two versions are created:
    * ``imago.fract-mi`` — atomic positions in fractional coordinates
    * ``imago.cart-mi``  — atomic positions in Cartesian coordinates (Å)

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    sorted_elem_id, sorted_spec_id : lists (1-indexed)
    sorted_fract_abc, sorted_direct_xyz : lists of lists (1-indexed)
    output_file : str
        Either IMAGO_FMI or IMAGO_CMI.
    """
    from structure_control import BOHR_RAD, PI

    path = os.path.join(INPUTS_DIR, output_file)
    with open(path, "w") as f:
        f.write("title\n")
        f.write("Imago file created by makeinput\n")
        title_str = " ".join(sc.system_title[1:])
        f.write(f"{title_str}\n")
        f.write("end\n")
        f.write("cell\n")

        # Print cell parameters in a, b, c, alpha, beta, gamma format.
        # Convert magnitudes back to Angstroms (they were converted to Bohr
        # by _convert_a_to_au).
        f.write(f"{sc.mag[1] * BOHR_RAD:13.8f} "
                f"{sc.mag[2] * BOHR_RAD:13.8f} "
                f"{sc.mag[3] * BOHR_RAD:13.8f} "
                f"{sc.angle[1] * 180.0 / PI:13.8f} "
                f"{sc.angle[2] * 180.0 / PI:13.8f} "
                f"{sc.angle[3] * 180.0 / PI:13.8f}\n")

        # Atom positions header.
        if output_file == IMAGO_FMI:
            f.write(f"fract {settings.num_atoms} 1\n")
        else:
            f.write(f"cart {settings.num_atoms} 1\n")

        # Atom positions.
        for atom in range(1, settings.num_atoms + 1):
            elem = settings.element_list[sorted_elem_id[atom]]
            spec = sorted_spec_id[atom]
            if output_file == IMAGO_FMI:
                f.write(f"{elem:>2s}{spec:<4d} "
                        f"{sorted_fract_abc[atom][1]:12.6f} "
                        f"{sorted_fract_abc[atom][2]:12.6f} "
                        f"{sorted_fract_abc[atom][3]:12.6f}\n")
            else:
                f.write(f"{elem:>2s}{spec:<4d} "
                        f"{sorted_direct_xyz[atom][1] * BOHR_RAD:12.6f} "
                        f"{sorted_direct_xyz[atom][2] * BOHR_RAD:12.6f} "
                        f"{sorted_direct_xyz[atom][3] * BOHR_RAD:12.6f}\n")

        # Footer.
        f.write("space 1_a\n")
        f.write("supercell 1 1 1\n")
        f.write("full\n")


def _make_pdb(sc, file_set, current_name, sorted_elem_id, sorted_spec_id,
              sorted_fract_abc, sorted_direct_xyz):
    """Produce a PDB file for structure visualisation.

    This delegates to the StructureControl ``print_pdb`` method, using
    the sorted atom data for this file set.

    Parameters
    ----------
    sc : StructureControl
    file_set : int
    current_name : str
    sorted_elem_id, sorted_spec_id : lists (1-indexed)
    sorted_fract_abc, sorted_direct_xyz : lists of lists (1-indexed)
    """
    sc.print_pdb(filename=current_name + PDB_EXT)


def _make_cif(sc, settings, file_set, current_name, sorted_elem_id,
              sorted_spec_id, sorted_type_id, sorted_fract_abc):
    """Produce a CIF file for structure visualisation.

    Delegates to the StructureControl ``print_cif`` method.

    Parameters
    ----------
    sc : StructureControl
    settings : ScriptSettings
    file_set : int
    current_name : str
    sorted_elem_id, sorted_spec_id, sorted_type_id : lists (1-indexed)
    sorted_fract_abc : list of lists (1-indexed)
    """
    sc.print_cif(filename=current_name + CIF_EXT)


def _compute_and_print_mem(settings, sc, file_set,
                           num_total_core_states, num_total_vale_states,
                           total_num_types, num_atoms_of_type,
                           max_num_atom_alphas, pot_dim, nuc_charge):
    """Compute memory estimates for each Imago phase and write them.

    For each of the three basis set sizes (minimal, full, extended), the
    memory usage is estimated for every Imago program phase:

    * **setup**: The dominant allocation is in atomPotOverlap — matrices
      whose sizes depend on core/valence state counts and k-point counts.
      The reciprocal-space electrostatic contribution may dominate for large
      cells.
    * **main**: Peak is either during Hamiltonian evaluation (overlap and
      Hamiltonian matrices) or during SCF potential construction (potDim²).
    * **intg**: Fixed estimate based on the hard-coded dataChunkSize.
    * **band**: Overlap + Hamiltonian + orthogonalisation matrices.
    * **PDOS**: Wave-function matrices + output spectra storage.
    * **bond**: Wave-function + bond-order matrices.
    * **OPTC**: Transition pairs + momentum matrices + wave functions.

    The estimates count floating-point numbers, then convert to bytes
    (×IMAGO_DOUBLE) and express in megabytes or gigabytes depending on
    magnitude.

    Parameters
    ----------
    settings : ScriptSettings
    sc : StructureControl
    file_set : int
    num_total_core_states, num_total_vale_states : lists [0, MB, FB, EB]
    total_num_types : int
    num_atoms_of_type : list (1-indexed)
    max_num_atom_alphas : int
    pot_dim : int
    nuc_charge : float
    """
    from math import sqrt, ceil, log

    from structure_control import BOHR_RAD

    # Compute electrons and states (needed for memory estimates).
    num_electrons, num_states_used = _get_elec_and_states(
        settings, nuc_charge, num_total_core_states, num_total_vale_states)

    # Storage for memory estimates: [basis_type] for each phase.
    mem_setup = [0.0, 0.0, 0.0, 0.0]
    mem_main = [0.0, 0.0, 0.0, 0.0]
    mem_intg = [0.0, 0.0, 0.0, 0.0]
    mem_band = [0.0, 0.0, 0.0, 0.0]
    mem_pdos = [0.0, 0.0, 0.0, 0.0]
    mem_bond = [0.0, 0.0, 0.0, 0.0]
    mem_optc = [0.0, 0.0, 0.0, 0.0]

    for bt in range(1, 4):
        nc = num_total_core_states[bt]
        nv = num_total_vale_states[bt]
        kp1 = settings.kp_num[1]  # SCF kpoints
        kp2 = settings.kp_num[2]  # PSCF kpoints

        # ---- setup ----
        mem_s = 0.0
        # alphaPotDist
        mem_s += (settings.num_elements ** 3 *
                  max_num_atom_alphas ** 2 *
                  settings.max_num_pot_alphas)
        # coreValeOL + valeVale + coreCore
        mem_s += nc * nv * kp1
        mem_s += nv * nv * kp1
        mem_s += nc * nc * kp1
        # Compare coreVale*kp vs (valeCore + packed valeVale)
        alt = nc * nv * kp1
        other = nv * nc + nv * (nv + 1) / 2.0
        if alt < other:
            mem_s += nv * nc + nv * (nv + 1) / 2.0
        else:
            mem_s += nc * nv * kp1
        if settings.kp_note[1] == "(General)":
            mem_s *= 2.0

        # Reciprocal-space electrostatic contribution.
        # Convert reciprocal lattice to atomic units for the estimate.
        recip = [[None, 0.0, 0.0, 0.0] for _ in range(4)]
        recip[0] = None
        for i in range(1, 4):
            for j in range(1, 4):
                recip[j][i] = sc.recip_lattice[j][i] * BOHR_RAD

        neglig_limit = 4.0 * -log(10 ** (settings.es_cutoff * -1)) * settings.min_pot_alpha
        prim_reps = [0, 0, 0, 0]
        for i in range(1, 4):
            s = 0.0
            for j in range(1, 4):
                s += recip[j][i] ** 2
            s = sqrt(s)
            prim_reps[i] = 2 * int(ceil(sqrt(neglig_limit) / s)) + 1

        num_cells_recip = prim_reps[1] * prim_reps[2] * prim_reps[3] / 2.0
        mem_alt = num_cells_recip * (settings.max_num_pot_alphas + 4.0)
        if mem_alt > mem_s:
            mem_s = mem_alt
        mem_setup[bt] = mem_s

        # ---- main ----
        mem_m = 0.0
        mem_m += nv * kp1  # energy eigenvalues
        mem_m += nv * nv    # valeValeOL
        mem_m += nv * nv    # valeVale
        mem_m += nv * (nv + 1) / 2  # packedValeVale
        mem_m += nv * (nv + 1) / 2  # tempPackedValeVale
        if settings.kp_note[1] == "(General)":
            mem_m *= 2.0
        # SCF potential peak
        mem_m_alt = (4 * pot_dim * pot_dim +
                     pot_dim * 28 + (pot_dim + 4) * 4000)
        if mem_m_alt > mem_m:
            mem_m = mem_m_alt
        mem_main[bt] = mem_m

        # ---- intg ----
        mem_intg[bt] = 10000000 * 5

        # ---- band ----
        mem_b = (nv * nv * 2 + nc * nv * 2 + nc * nc)
        if settings.kp_note[2] == "(General)":
            mem_b *= 2.0
        mem_b += 10000000
        mem_band[bt] = mem_b

        # ---- PDOS ----
        mem_p = nv * nv + nv * num_states_used[bt]
        if settings.kp_note[2] == "(Gamma)":
            pass
        else:
            mem_p *= 3
        num_energy_pts = (settings.emax_dos - settings.emin_dos) / settings.e_delta_dos
        mem_p += num_energy_pts * (3 + total_num_types)
        mem_p += settings.max_num_vale_states * settings.num_atoms
        mem_pdos[bt] = mem_p

        # ---- bond ----
        mem_bo = nv * nv + nv * num_states_used[bt]
        if settings.kp_note[2] == "(Gamma)":
            pass
        else:
            mem_bo *= 3
        mem_bo += settings.num_atoms * settings.num_atoms * 2
        num_energy_pts_b = (settings.emax_dos - settings.emin_dos) / settings.e_delta_dos
        if file_set > 0:
            mem_bo += num_energy_pts_b * 31
        mem_bond[bt] = mem_bo

        # ---- OPTC ----
        if file_set > 0:
            est_pairs = 5 * 500
        else:
            est_pairs = 500 * 500
        mem_o = est_pairs * kp2 * 4
        mem_wf = nv * num_states_used[bt]
        if settings.kp_note[2] == "(Gamma)":
            mem_o += mem_wf * 2
        else:
            mem_o += mem_wf * 3
        mem_o += nv * nv * 3
        mem_o += nv * nv * 3 * 2
        mem_half = nv * num_states_used[bt] / 2.0
        if settings.kp_note[2] == "(Gamma)":
            mem_o += mem_half * 3
        else:
            mem_o += mem_half * 3 * 2
        mem_optc[bt] = mem_o

    # ---- Adjust to bytes and choose units ----
    all_phases = [mem_setup, mem_main, mem_intg, mem_band,
                  mem_pdos, mem_bond, mem_optc]

    # Add executable overhead.
    for phase in all_phases:
        for bt in range(1, 4):
            phase[bt] += 10000000

    # Find the maximum and choose units.
    max_est = 0.0
    for phase in all_phases:
        for bt in range(1, 4):
            if phase[bt] > max_est:
                max_est = phase[bt]

    max_est_bytes = max_est * IMAGO_DOUBLE
    if max_est_bytes < 100000000:
        memory_note = "Megabytes"
        memory_factor = 1000000
    else:
        memory_note = "Gigabytes"
        memory_factor = 1000000000

    # Convert to the chosen units.
    for phase in all_phases:
        for bt in range(1, 4):
            phase[bt] *= IMAGO_DOUBLE / memory_factor

    # Write the memory file.
    mem_path = os.path.join(INPUTS_DIR, MEMORY_FILE)
    with open(mem_path, "w") as f:
        f.write(f"Memory Estimates:  ({memory_note})\n")
        f.write("    SCF/PSCF KPoints:\n")
        f.write("     SETUP      MAIN      INTG      BAND"
                "      PDOS      BOND      OPTC\n")
        for bt in range(1, 4):
            f.write(f"   {mem_setup[bt]:7.3f}    {mem_main[bt]:7.3f}"
                    f"   {mem_intg[bt]:7.3f}   {mem_band[bt]:7.3f}"
                    f"   {mem_pdos[bt]:7.3f}   {mem_bond[bt]:7.3f}"
                    f"   {mem_optc[bt]:7.3f}\n")


# The alphabet a build-flavor name may be written in: letters,
#   digits, underscore and hyphen.  The name is copied into a shell
#   script, so anything outside this set is refused rather than
#   quoted (see active_flavor_name below).
FLAVOR_NAME_PATTERN = re.compile(r"[A-Za-z0-9_-]+")


def active_flavor_name(imago_dir, imago_bin):
    """Name the build flavor the current shell has activated.

    A *build flavor* is an alternative build of the Fortran engine
    kept under ``$IMAGO_DIR/envs/<name>/bin`` -- the MPI build, the
    serial fallback, an AddressSanitizer build, and so on.  The
    shell function ``imago_env <name>`` activates one by pointing
    ``IMAGO_BIN`` at that directory, and that is the one trace it
    leaves: comparing ``IMAGO_BIN`` with ``IMAGO_DIR`` tells us
    which build the user is working under.

    Why makeinput needs to know: a batch job starts in a fresh
    shell and begins by sourcing ``imagorc``, which points
    ``IMAGO_BIN`` back at the production directory.  Unless the
    submission file selects the flavor again, the job runs a
    different build from the one its inputs were prepared under
    (or none, when production holds only scripts).  The writer
    below uses this function to emit that selection.

    The comparison is textual.  Both variables are built from the
    same ``IMAGO_DIR`` text (by ``imagorc`` and ``imago_env``), so
    they agree as text whenever they agree at all; only doubled
    and trailing slashes are normalized away.

    The returned name is the text the pattern MATCHED, never the
    directory name as it arrived.  The name comes from an
    environment variable and is about to be written into a file
    that a shell will execute, so it is rebuilt from a closed
    alphabet here, where the reader of the emitting code can see
    that nothing else gets through.

    Parameters
    ----------
    imago_dir : str
        The install root, ``$IMAGO_DIR`` ("" when unset).
    imago_bin : str
        The active executable directory, ``$IMAGO_BIN`` ("" when
        unset).

    Returns
    -------
    tuple (str, bool)
        ``(flavor, unrecognized)``.  ``flavor`` is the flavor name,
        or "" when the production build is active.  ``unrecognized``
        is True when ``imago_bin`` is neither production nor a
        nameable flavor -- a hand-assembled overlay directory, say
        -- so the caller can warn that it cannot be carried into
        the job.
    """
    # With either variable missing there is nothing to compare; the
    #   job will run whatever imagorc selects, which is production.
    if imago_bin == "" or imago_dir == "":
        return "", False

    install_root = os.path.normpath(imago_dir)
    active_bin = os.path.normpath(imago_bin)

    # The production build: no selection is needed in the job.
    if active_bin == os.path.join(install_root, "bin"):
        return "", False

    # A flavor has the shape <root>/envs/<name>/bin.  Peel the path
    #   apart from the right and check each piece.
    flavor_dir, last_part = os.path.split(active_bin)
    envs_dir, flavor_text = os.path.split(flavor_dir)
    if last_part == "bin" \
            and envs_dir == os.path.join(install_root, "envs"):
        name_match = FLAVOR_NAME_PATTERN.fullmatch(flavor_text)
        if name_match:
            return name_match.group(0), False

    return "", True


def _make_sub_file(settings, h, current_name, sub_dir, proj_home,
                   num_core_xanes, xanes_control):
    """Write the job submission script (PBS, LSF, Slurm, or bash).

    The submission file is placed in ``sub_dir/`` (which is either ``.``
    for non-XANES or the per-target directory for XANES).  The file
    contains:
    * A system-specific header (scheduler directives or bash shebang).
    * Source of the imago environment.
    * Selection of the build flavor that is active in the shell
      running makeinput, when one is (see active_flavor_name).
    * The appropriate Imago commands for this file set.

    For XANES file sets (h > 0), the commands iterate over each excitable
    core orbital and run the PACS calculation with the appropriate edge
    label (1s, 2p, 3d, etc.).

    Parameters
    ----------
    settings : ScriptSettings
    h : int
        File set index (0 = base, >0 = XANES target).
    current_name : str
        Name of this file set / directory.
    sub_dir : str
        Directory where the submission file should be written.
    proj_home : str
        Basename of the project directory.
    num_core_xanes : int
    xanes_control : list (1-indexed)
    """
    imago_rc = os.getenv("IMAGO_RC", "")

    # Define the project name for the queue (truncated to 15 chars).
    if h == 0:
        proj_name = proj_home
    else:
        proj_name = f"{proj_home}-{current_name.lower()}"
    if len(proj_name) > 15:
        proj_name = proj_name[:15]

    proj_dir = os.getcwd()

    # Determine which submission file and header to use.
    if settings.queue_type == 1:
        sub_path = os.path.join(sub_dir, PBS_SUB)
        header = [
            f"#PBS -N {proj_name}\n",
            "#PBS -l cput=100:0:0,ncpus=1\n",
            "#\n",
        ]
    elif settings.queue_type == 2:
        sub_path = os.path.join(sub_dir, LSF_SUB)
        header = [
            f"#BSUB -J {proj_name}\n",
            f"#BSUB -oo {proj_name}.o%J\n",
            f"#BSUB -eo {proj_name}.e%J\n",
            "#BSUB -c 100:0\n",
            "#\n",
        ]
    elif settings.queue_type == 3:
        sub_path = os.path.join(sub_dir, SLURM_SUB)
        # Resolve the node count (DESIGN 14.4): derive it from the
        #   rank count and the site cores-per-node when the user left
        #   nodes at 0, and warn (not fail) on an over-subscription
        #   that the scheduler would reject or silently pack.
        cores_per_node = max(1, settings.cores_per_node)
        resolved_nodes = settings.nodes
        if resolved_nodes <= 0:
            resolved_nodes = math.ceil(settings.ranks / cores_per_node)
        elif settings.ranks > resolved_nodes * cores_per_node:
            sys.stderr.write(
                f"WARNING: ranks {settings.ranks} exceed nodes "
                f"{resolved_nodes} x cores_per_node {cores_per_node} "
                f"(= {resolved_nodes * cores_per_node}); the "
                f"scheduler will reject or pack them.\n")
        header = [
            "#!/bin/bash\n",
            f"#SBATCH -p {settings.partition}\n",
        ]
        if settings.account != "":
            header.append(f"#SBATCH -A {settings.account}\n")
        header.extend([
            f"#SBATCH -J {proj_name}\n",
            f"#SBATCH -o {proj_name}.o%J\n",
            f"#SBATCH -e {proj_name}.e%J\n",
            f"#SBATCH -N {resolved_nodes}\n",
            f"#SBATCH -n {settings.ranks}\n",
            "#SBATCH -c 1\n",
            f"#SBATCH -t {settings.time}\n",
            f"#SBATCH --mem={settings.memory}\n",
            "#\n",
        ])
    else:
        sub_path = os.path.join(sub_dir, BASH_SUB)
        bash_loc = shutil.which("bash") or "/bin/bash"
        header = [f"#!{bash_loc}\n"]

    # The run-time environment shared by every job body (DESIGN
    #   14.2): one thread per rank, and the MPI launcher through
    #   imago.py's IMAGO_EXE hook ONLY when more than one rank is
    #   requested.  A single-rank run leaves IMAGO_EXE unset and runs
    #   serially, exactly as before.  Under SLURM the launcher reads
    #   the rank count back from $SLURM_NTASKS (the -n above), so the
    #   number is stated once; a bash run names the count directly.
    thread_env = [
        "export OMP_NUM_THREADS=1\n",
        "export OPENBLAS_NUM_THREADS=1\n",
    ]
    if settings.ranks > 1:
        np_expr = "$SLURM_NTASKS" if settings.queue_type == 3 \
            else str(settings.ranks)
        thread_env.append(
            f'export IMAGO_EXE="mpirun -np {np_expr}"\n')

    # Carry the active build flavor into the job (DESIGN 14.6).
    #   Every body below sources imagorc and then writes this list,
    #   and imagorc points IMAGO_BIN back at the production build.
    #   So the flavor selection goes at the FRONT of the list: it
    #   lands directly after each `source` line, where the
    #   imago_env shell function (defined by imagorc) exists.  The
    #   `|| exit 1` stops the job if that flavor is not built on
    #   the machine the job lands on, instead of letting it run
    #   production under a launcher meant for another build.
    flavor, unrecognized_bin = active_flavor_name(
        os.environ.get("IMAGO_DIR", ""),
        os.environ.get("IMAGO_BIN", ""))
    if unrecognized_bin:
        sys.stderr.write(
            f"WARNING: IMAGO_BIN ({os.environ.get('IMAGO_BIN', '')}) "
            "is neither the production bin nor a build flavor under "
            "$IMAGO_DIR/envs; the submission file will run the "
            "production build.\n")
    if flavor != "":
        thread_env.insert(0, f"imago_env {flavor} || exit 1\n")

    with open(sub_path, "w") as f:
        f.writelines(header)

        if settings.xanes == 0:
            # Non-XANES: simple run commands.
            f.write("# shellcheck source=/dev/null\n")
            f.write(f"source {imago_rc}/imagorc\n")
            f.writelines(thread_env)
            f.write(f"cd {proj_dir} || exit\n")
            f.write("\"$IMAGO_BIN/imago.py\" -bond\n")
        elif h == 0:
            # XANES base: runs in the project subdirectory.
            f.write("# shellcheck source=/dev/null\n")
            f.write(f"source {imago_rc}/imagorc\n")
            basename = "/" + os.path.basename(proj_dir)
            f.writelines(thread_env)
            f.write(f"cd {proj_dir}{basename} || exit\n")
            f.write("\"$IMAGO_BIN/imago.py\" -dos\n")
            f.write("\"$IMAGO_BIN/imago.py\" -bond\n")
            f.write("\"$IMAGO_BIN/imago.py\" -sybd\n")
            f.write("\"$IMAGO_BIN/imago.py\" -optc\n")
        else:
            # XANES target: PACS commands for each excitable core orbital.
            f.write("# shellcheck source=/dev/null\n")
            f.write(f"source {imago_rc}/imagorc\n")
            f.writelines(thread_env)
            f.write("cd $SLURM_SUBMIT_DIR || exit\n")

            l_to_char = {0: "s", 1: "p", 2: "d", 3: "f"}
            for orbital in range(1, num_core_xanes + 1):
                vals = xanes_control[orbital].split()
                qn_n = vals[0]
                qn_l = int(vals[1])
                edge_char = l_to_char.get(qn_l, "?")
                f.write(f"\"$IMAGO_BIN/imago.py\" -pacs {qn_n}{edge_char}\n")

    # If bash was used, make the submission file executable.
    if settings.queue_type == 0:
        os.chmod(sub_path, os.stat(sub_path).st_mode | 0o755)


def print_summary(settings, sc):
    """Write a concise summary of the generated Imago input.

    The summary file provides a quick-reference snapshot of the key
    parameters and dimensions of the calculation that was just set up.
    It is intended to be human-readable so that a user (or student) can
    verify at a glance that the inputs are reasonable before submitting
    a job.

    Contents of the summary file:

    * **Lattice parameters** — a, b, c in Angstroms and alpha, beta, gamma
      in degrees, followed by the real-space lattice vectors in atomic units
      (Bohr).
    * **Matrix dimensions** — the number of valence states and core states
      for each basis set size (minimal, full, extended), plus the total
      number of potential Gaussian terms.  These determine the sizes of the
      matrices that Imago will allocate and thus the memory and CPU cost.
    * **System statistics** — number of atoms, electrons, and states to
      use for each basis.
    * **K-point information** — the number of SCF and post-SCF k-points,
      with the mesh dimensions and a note indicating whether a gamma-only
      or general k-point set is being used.
    * **Execution parameters** — convergence limit, thermal smearing, and
      broadening sigmas for DOS, OPTC, and SIGE.
    * **Type count** — the total number of distinct types for the base
      (non-XANES) file set.
    * **XANES details** (if applicable) — for each target atom, the
      potential dimension, type count, and the mapping between sorted
      (DAT) and original (skeleton) atom numbers.

    Parameters
    ----------
    settings : ScriptSettings
        Must have ``_summary_data`` and ``_proj_home`` attributes set by
        a prior call to ``print_imago``.
    sc : StructureControl
        The structure control instance (lattice data is read from here).
    """
    from structure_control import PI, BOHR_RAD

    # Retrieve the base file set data (h=0).
    sd0 = settings._summary_data[0]
    num_total_vale_states = sd0['num_total_vale_states']
    num_total_core_states = sd0['num_total_core_states']
    num_electrons = sd0['num_electrons']
    num_states_used = sd0['num_states_used']
    proj_home = settings._proj_home

    num_xanes_atoms = len(settings.xanes_atoms)

    # Determine the spacing for k-point mesh formatting.  The mesh
    # lists are 1-indexed, so iterate over axis slots 1..3.
    kp_index_space = 1
    for axis in range(1, 4):
        if settings.kp_mesh_scf[axis] >= 10:
            kp_index_space = 2
        if settings.kp_mesh_pscf[axis] >= 10:
            kp_index_space = 2

    with open(SUMMARY_FILE, "w") as f:
        # Lattice parameters in Angstroms and degrees.
        f.write(f"    a = {sc.mag[1] * BOHR_RAD:12.8f} A;"
                f"       b = {sc.mag[2] * BOHR_RAD:12.8f} A;"
                f"        c = {sc.mag[3] * BOHR_RAD:12.8f} A\n")
        f.write(f"alpha = {sc.angle[1] * 180.0 / PI:12.8f} Deg.;"
                f" beta = {sc.angle[2] * 180.0 / PI:12.8f} Deg.;"
                f" gamma = {sc.angle[3] * 180.0 / PI:12.8f} Deg.\n")

        # Lattice vectors in atomic units.
        f.write(f"{sc.real_lattice[1][1]:16.8f}"
                f"{sc.real_lattice[1][2]:16.8f}"
                f"{sc.real_lattice[1][3]:16.8f} ax ay az a.u.\n")
        f.write(f"{sc.real_lattice[2][1]:16.8f}"
                f"{sc.real_lattice[2][2]:16.8f}"
                f"{sc.real_lattice[2][3]:16.8f} bx by bz a.u.\n")
        f.write(f"{sc.real_lattice[3][1]:16.8f}"
                f"{sc.real_lattice[3][2]:16.8f}"
                f"{sc.real_lattice[3][3]:16.8f} cx cy cz a.u.\n")

        # Matrix dimensions.
        f.write(f"Dimensions: Vale        ="
                f" {num_total_vale_states[1]}"
                f" {num_total_vale_states[2]}"
                f" {num_total_vale_states[3]}\n")
        f.write(f"Dimensions: Core        ="
                f" {num_total_core_states[1]}"
                f" {num_total_core_states[2]}"
                f" {num_total_core_states[3]}\n")
        f.write(f"Dimension:  Pot         =  {sd0['pot_dim']}\n")

        # System statistics.
        f.write(f"Number of Atoms         =  {settings.num_atoms}\n")
        f.write(f"Number of Electrons     =  {int(num_electrons)}\n")
        f.write(f"Net Charge of the Cell  =  {int(settings.net_charge)}\n")
        f.write(f"Number of States        ="
                f" {num_states_used[1]}"
                f" {num_states_used[2]}"
                f" {num_states_used[3]}\n")

        # K-point information.  In both modes (mesh and
        # density), the IBZ-reduced k-point count is
        # computed by Imago at runtime and is not known
        # here.  We print the mesh specification instead.
        intg_names = {0: "Gaussian", 1: "LAT"}
        scf_intg = intg_names.get(
            settings.kp_intg_code[1],
            str(settings.kp_intg_code[1]))
        pscf_intg = intg_names.get(
            settings.kp_intg_code[2],
            str(settings.kp_intg_code[2]))
        if settings.use_kp_density:
            f.write(
                f"SCF KPoints            =  "
                f"density={settings.kp_density[1]}"
                f"  {settings.kp_note[1]}\n")
            f.write(
                f"PSCF KPoints           =  "
                f"density={settings.kp_density[2]}"
                f"  {settings.kp_note[2]}\n")
        else:
            w = kp_index_space
            # Mesh lists are 1-indexed; axis counts live in slots 1..3.
            f.write(
                f"SCF KPoint Mesh        =  "
                f"[{settings.kp_mesh_scf[1]:>{w}d}"
                f" {settings.kp_mesh_scf[2]:>{w}d}"
                f" {settings.kp_mesh_scf[3]:>{w}d}]"
                f"  {settings.kp_note[1]}\n")
            f.write(
                f"PSCF KPoint Mesh       =  "
                f"[{settings.kp_mesh_pscf[1]:>{w}d}"
                f" {settings.kp_mesh_pscf[2]:>{w}d}"
                f" {settings.kp_mesh_pscf[3]:>{w}d}]"
                f"  {settings.kp_note[2]}\n")
        f.write(
            f"SCF KP Integration     =  "
            f"{scf_intg}\n")
        f.write(
            f"PSCF KP Integration    =  "
            f"{pscf_intg}\n")

        # Execution parameters.
        f.write(f"Convergence Limit       =  {settings.converg_main}\n")
        f.write(
            f"Energy Change Limit     =  "
            f"{settings.converg_energy_main}\n")
        f.write(
            f"Density Change Limit    =  "
            f"{settings.converg_density_main}\n")
        f.write(
            f"Spin Change Limit       =  "
            f"{settings.converg_spin_main}\n")
        f.write(f"Thermal Sigma           =  {settings.therm_smear_main}\n")
        f.write(f"DOS  Sigma              =  {settings.sigma_dos}\n")
        f.write(f"OPTC Sigma              =  {settings.sigma_optc}\n")
        f.write(f"SIGE Sigma              =  {settings.sigma_sige}\n")

        # Type count for the base file set.
        f.write(f"Number of Types         =  {sd0['total_num_types']}"
                f"   (For the {proj_home} case)\n")

        # The source of the basis, stated only when it is a fitted basis
        # database so that the summary of a calculation whose basis was
        # made by the contract program reads as it always has.
        if settings.fitted_basis_db != "":
            f.write(f"Fitted Basis Database   =  "
                    f"{settings.fitted_basis_db}\n")

        # XANES details.
        if num_xanes_atoms > 0:
            # The self_min_dist is the minimum image distance for the
            # first XANES target atom.  This tells the user the distance
            # at which the atom "sees" its own periodic image, which is
            # relevant for choosing the XANES radius.
            xa1 = settings.xanes_atoms[0]
            if hasattr(sc, 'self_min_dist') and xa1 < len(sc.self_min_dist):
                f.write(f"All target atoms mirror at"
                        f" {sc.self_min_dist[xa1]} A\n")

        for file_set in range(1, num_xanes_atoms + 1):
            sd = settings._summary_data[file_set]
            xa = settings.xanes_atoms[file_set - 1]
            elem = settings.element_list[settings.atom_element_id[xa]]
            spec = settings.atom_species_id[xa]
            f.write("-------------------------------------------------------\n")
            f.write(f"Dimension:  Pot      = {sd['pot_dim']}\n")
            f.write(f"Number of types      = {sd['total_num_types']}"
                    f" (For the {elem}{spec} case)\n")
            f.write(f"DAT# {sd['sorted_xanes_atoms'][file_set]};"
                    f"  SKELETON# {xa}\n")
            f.write("-------------------------------------------------------\n")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def build_inputs(settings, sc):
    """Run the full makeinput workflow in the current working directory.

    This is the body of the historical ``main()``, factored out so the CLI
    wrapper and the callable ``build_run_dir`` share exactly one definition
    of the build sequence and cannot drift apart (DESIGN 6.3.4 / PSEUDOCODE
    14.2).  It expects the current directory to hold ``imago.skl`` and
    writes the staged Imago inputs (``inputs/``, ``imago.dat``,
    ``structure.dat``, the kp files, ...) into it.

    The progress prints are retained deliberately: they are useful in both
    modes -- on the terminal for a CLI user, and in the worker log for a
    kaleidoscope run.  ``settings`` is a reconciled ScriptSettings; ``sc``
    is a fresh StructureControl the workflow populates from the skeleton.
    """
    print("\n\nmakeinput.py script executing.\n")

    # Set up the execution environment.
    time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
    print(f"\nStarting environment setup at................{time_stamp}.")
    setup_environment(settings)

    # Read the skeleton, apply space group/supercell, init default species.
    time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
    print(f"\nStarting structure initialization at.........{time_stamp}.")
    initialize_cell(settings, sc)

    # Assign species.
    time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
    print(f"\nStarting to assign species at................{time_stamp}.")
    assign_group(settings, sc, "species")

    # Assign types.
    time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
    print(f"\nStarting to assign general types at..........{time_stamp}.")
    assign_group(settings, sc, "types")

    # XANES types (if requested).
    if settings.xanes == 1:
        time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
        print(f"\nStarting to assign XANES types at............{time_stamp}.")
        assign_xanes_types(settings, sc)

    # EMU configuration (if requested).
    if settings.emu == 1:
        time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
        print(f"\nStarting to print emu configuration at.......{time_stamp}.")
        initialize_emu(settings, sc)

    # Write all output files.
    time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
    print(f"\nStarting to print input files at.............{time_stamp}.")
    print_imago(settings, sc)

    # Summary.
    time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
    print(f"\nStarting to print summary at.................{time_stamp}.")
    print_summary(settings, sc)

    # Done.
    time_stamp = datetime.now().strftime("%b %d, %Y: %H:%M:%S")
    print(f"\nmakeinput.py script complete at...............{time_stamp}.\n")


def build_run_dir(structure, options, run_dir, settings=None):
    """Build the staged Imago inputs in ``run_dir`` from a structure plus
    makeinput options, then return ``run_dir`` (DESIGN 6.3.2, 6.3.4 /
    PSEUDOCODE 14.2).

    This is makeinput's callable entry point: the in-process counterpart of
    invoking the CLI on a directory.  ``imago.run_structure`` chains its
    result straight into ``imago.run_prepared`` (DESIGN 6.3.6), which is
    what lets a kaleidoscope flight hand a bare ``imago.skl`` plus options
    to the default runner and have the run directory both built and run in
    one worker call.

    Parameters
    ----------
    structure : str
        Path to an ``imago.skl`` skeleton.  (Whether this may also be an
        in-memory StructureControl is deferred to the ASE-free factory of
        D12/C64; this contract commits only to the skl-path form, matching
        DESIGN 6.1.3.)
    options : dict
        Makeinput options keyed by the argparse ``dest`` names; used only
        to build ``settings`` when ``settings`` is None.
    run_dir : str
        The directory to build into; created if absent.
    settings : ScriptSettings, optional
        A pre-reconciled settings object (the CLI passes its own); when
        None it is built from ``options`` via ``from_options``.

    Raises
    ------
    MakeinputError
        On a contract fault: the environment is unconfigured (surfaced by
        ScriptSettings construction), the structure file is missing, or the
        run directory cannot be created.
    """
    if settings is None:
        settings = ScriptSettings.from_options(options)

    if not os.path.exists(structure):
        raise MakeinputError(
            f"structure file not found: {structure}")

    run_dir = os.path.abspath(run_dir)
    try:
        os.makedirs(run_dir, exist_ok=True)
    except OSError as err:
        raise MakeinputError(
            f"could not create run directory {run_dir}: {err}")

    # Stage the skeleton as <run_dir>/imago.skl, because makeinput reads
    #   the relative name "imago.skl" from the cwd (initialize_cell).  This
    #   is a no-op when the source already IS that staged file.
    staged_skl = os.path.join(run_dir, IMAGO_SKL)
    if os.path.abspath(structure) != staged_skl:
        shutil.copyfile(structure, staged_skl)

    # cwd discipline (DESIGN 6.3.4): the build operates on cwd-relative
    #   paths, so acquire the cwd for the duration and restore it on EVERY
    #   exit, including failure.  Without the restore, one failed build
    #   would strand a long-lived kaleidoscope worker in run_dir and
    #   corrupt every subsequent build's relative-path resolution.
    from structure_control import StructureControl
    original_cwd = os.getcwd()
    sc = StructureControl()
    try:
        os.chdir(run_dir)
        build_inputs(settings, sc)
    finally:
        os.chdir(original_cwd)
    return run_dir


def main(argv=None):
    """Thin CLI wrapper over the callable build API (DESIGN 6.3.2).

    This is the only layer that touches ``sys.argv`` or exits the process.
    It parses argv into settings, records the invocation to the ``command``
    file (a CLI-only side effect, 6.3.5), and builds the current working
    directory -- which holds ``imago.skl`` -- as the run directory, which
    is makeinput's only historical behavior.  A ``MakeinputError`` is
    translated into a non-zero exit code with its message, preserving
    today's diagnostics.  Returns the process exit status.
    """
    try:
        settings = ScriptSettings.from_command_line(argv)
        settings.record_clp(argv)
        build_run_dir(IMAGO_SKL, {}, os.getcwd(), settings=settings)
    except MakeinputError as err:
        print(f"makeinput error: {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
