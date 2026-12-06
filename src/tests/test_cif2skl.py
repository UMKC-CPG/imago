## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for cif2skl.py -- the space-group-preserving CIF to imago.skl
converter (ARCHITECTURE 9.5).

These exercise the real conversion path: ASE parses a committed CIF
fixture, cif2skl resolves the spaceDB setting by running the structure
through ``apply_space_group`` (the applySpaceGroup binary) and matching
ASE's symmetry expansion, and writes the asymmetric-unit skeleton.  They
therefore need ASE (skipped if absent) and the same IMAGO_DATA /
applySpaceGroup binary the StructureControl symmetry tests already
require.

The two silicon fixtures are the same phase (diamond-cubic, Fd-3m) in
the two different origin settings COD publishes -- origin 1 and origin 2.
They are the discrimination test: a correct converter must resolve them
to *different* spaceDB tokens, because only the matching origin's
operations regenerate each one's coordinates.
"""

import os

import pytest

pytest.importorskip("ase")

import cif2skl
from cif2skl import convert, cif_to_skeleton, CifConversionError

CIF_DIR = os.path.join(os.path.dirname(__file__), "fixtures", "cif")


def _cif(name):
    return os.path.join(CIF_DIR, name)


def _count_asymmetric_atoms(skl_path):
    """Return the atom count declared on the skeleton's ``fract`` line --
    the size of the stored asymmetric unit."""

    with open(skl_path) as handle:
        for line in handle:
            tokens = line.split()
            if tokens and tokens[0] == "fract":
                return int(tokens[1])
    raise AssertionError(f"no 'fract' line in {skl_path}")


class TestSpaceGroupPreserved:
    """A converted crystal keeps its space group: the skeleton stores the
    asymmetric unit plus a space-group token, not a flattened P1 cell."""

    def test_au_fcc_asymmetric_unit_expands(self, tmp_path,
                                            _sc_import):
        out = str(tmp_path / "au.skl")
        token = convert(_cif("au_fcc_225.cif"), out)
        # Fm-3m: a single authored atom is stored ...
        assert _count_asymmetric_atoms(out) == 1
        assert token.startswith("225")
        # ... and Imago regenerates the four-atom fcc cell on read.
        structure = _sc_import()
        structure.read_input_file(out)
        assert structure.num_atoms == 4

    def test_asymmetric_unit_smaller_than_full_cell(self, tmp_path,
                                                    _sc_import):
        # The silicon diamond cell holds more atoms than its asymmetric
        # unit, proving the converter did not flatten to P1.
        out = str(tmp_path / "si.skl")
        convert(_cif("si_fd3m_origin1.cif"), out)
        stored = _count_asymmetric_atoms(out)
        structure = _sc_import()
        structure.read_input_file(out)
        assert stored < structure.num_atoms


class TestOriginDiscrimination:
    """The two origin settings of one phase must resolve to different
    spaceDB tokens -- the verification picks the origin whose operations
    reproduce the CIF, not a fixed default."""

    def test_two_origins_resolve_differently(self, tmp_path):
        _, token1 = cif_to_skeleton(_cif("si_fd3m_origin1.cif"))
        _, token2 = cif_to_skeleton(_cif("si_fd3m_origin2.cif"))
        assert token1.startswith("227")
        assert token2.startswith("227")
        assert token1 != token2

    def test_both_origins_verify_round_trip(self, tmp_path, _sc_import):
        # Each origin's skeleton, read back and expanded, reproduces the
        # same number of atoms (the verification that gated the write).
        counts = []
        for name in ("si_fd3m_origin1.cif", "si_fd3m_origin2.cif"):
            out = str(tmp_path / (name + ".skl"))
            convert(_cif(name), out)
            structure = _sc_import()
            structure.read_input_file(out)
            counts.append(structure.num_atoms)
        assert counts[0] == counts[1]      # same phase, same atom count


def _quartz_cif(tmp_path, silicon_z, oxygen_line=None):
    """Write alpha-quartz (P3_1 21, number 152) with the silicon
    atom's z coordinate printed as ``silicon_z``, and return the
    path.  Silicon sits on a special position at z = 1/3 exactly,
    which is the coordinate a CIF cannot print exactly."""

    cif = tmp_path / "quartz.cif"
    cif.write_text(
        "data_quartz\n"
        "_cell_length_a 4.9158\n_cell_length_b 4.9158\n"
        "_cell_length_c 5.4091\n"
        "_cell_angle_alpha 90\n_cell_angle_beta 90\n"
        "_cell_angle_gamma 120\n"
        "_space_group_IT_number 152\n"
        "_symmetry_space_group_name_H-M 'P 31 2 1'\n"
        "loop_\n"
        "_atom_site_label\n_atom_site_fract_x\n"
        "_atom_site_fract_y\n_atom_site_fract_z\n"
        f"Si 0.53030 0.00000 {silicon_z}\n"
        + (oxygen_line or "O 0.14620 0.41420 -0.11900\n"))
    return str(cif)


class TestExactSpecialPositions:
    """A third printed approximately is set to the exact fraction when
    the space group cannot otherwise be applied (PSEUDOCODE 11.9)."""

    @pytest.mark.parametrize("printed, exact", [
        (0.3333, 1.0 / 3.0), (0.33333, 1.0 / 3.0),
        (0.333, 1.0 / 3.0), (0.6667, 2.0 / 3.0),
        (0.1667, 1.0 / 6.0), (0.8333, 5.0 / 6.0)])
    def test_near_sixths_are_made_exact(self, printed, exact):
        assert cif2skl._snapped(printed) == pytest.approx(
            exact, abs=1.0e-15)

    @pytest.mark.parametrize("value", [
        0.33, 0.25, 0.4697, 0.0, 0.125, -0.119])
    def test_other_values_are_left_alone(self, value):
        assert cif2skl._snapped(value) == value

    @pytest.mark.parametrize("silicon_z", ["0.3333", "0.33333"])
    def test_quartz_with_an_approximate_third_converts(
            self, tmp_path, capsys, _sc_import, silicon_z):
        out = str(tmp_path / "quartz.skl")
        token = convert(_quartz_cif(tmp_path, silicon_z), out)
        assert token.startswith("152")
        # The exact fraction is what was written ...
        silicon_line = [line for line in open(out)
                        if line.startswith("Si ")][0]
        assert silicon_line.split()[3] == "0.3333333333"
        # ... the oxygen, on no special position, is as authored ...
        oxygen_line = [line for line in open(out)
                       if line.startswith("O ")][0]
        assert oxygen_line.split()[1:] == [
            "0.1462000000", "0.4142000000", "-0.1190000000"]
        # ... the change is said aloud, on standard error ...
        message = capsys.readouterr().err
        assert "1 coordinates within 0.0005 of a multiple of 1/6" \
            in message
        # ... and the cell holds three SiO2: nine atoms.
        structure = _sc_import()
        structure.read_imago_skl(out)
        assert structure.num_atoms == 9

    def test_an_exact_enough_third_is_not_touched(
            self, tmp_path, capsys, _sc_import):
        out = str(tmp_path / "quartz.skl")
        convert(_quartz_cif(tmp_path, "0.33333333"), out)
        silicon_line = [line for line in open(out)
                        if line.startswith("Si ")][0]
        # As authored: the first attempt succeeded, nothing was said.
        assert silicon_line.split()[3] == "0.3333333300"
        assert "cif2skl" not in capsys.readouterr().err

    def test_refusal_says_exact_fractions_were_tried(
            self, tmp_path, _sc_import):
        # The wrong space group forced on a file with a near-third:
        #   both attempts fail, and the message says both were made.
        with pytest.raises(CifConversionError,
                           match="also tried"):
            cif_to_skeleton(_quartz_cif(tmp_path, "0.3333"),
                            space_override="1_a")


class TestRefusalsAndOverride:
    """Unsupported inputs fail loudly; a forced setting is still
    verified."""

    def test_partial_occupancy_refused(self, tmp_path):
        cif = tmp_path / "disordered.cif"
        cif.write_text(
            "data_test\n"
            "_cell_length_a 5.0\n_cell_length_b 5.0\n"
            "_cell_length_c 5.0\n"
            "_cell_angle_alpha 90\n_cell_angle_beta 90\n"
            "_cell_angle_gamma 90\n"
            "_space_group_IT_number 1\n"
            "loop_\n"
            "_atom_site_label\n_atom_site_fract_x\n"
            "_atom_site_fract_y\n_atom_site_fract_z\n"
            "_atom_site_occupancy\n"
            "Si1 0.0 0.0 0.0 0.5\n")
        with pytest.raises(CifConversionError, match="occupancy"):
            cif_to_skeleton(str(cif))

    def test_near_full_occupancy_accepted(self, tmp_path):
        # A refinement rounding like 0.9999 is a physically full site
        #   (e.g. BC8 silicon, COD 4350826); it must convert, not be
        #   refused as partial occupancy.
        cif = tmp_path / "near_full.cif"
        cif.write_text(
            "data_test\n"
            "_cell_length_a 5.0\n_cell_length_b 5.0\n"
            "_cell_length_c 5.0\n"
            "_cell_angle_alpha 90\n_cell_angle_beta 90\n"
            "_cell_angle_gamma 90\n"
            "_space_group_IT_number 1\n"
            "loop_\n"
            "_atom_site_label\n_atom_site_fract_x\n"
            "_atom_site_fract_y\n_atom_site_fract_z\n"
            "_atom_site_occupancy\n"
            "Si1 0.0 0.0 0.0 0.9999\n")
        lines, token = cif_to_skeleton(str(cif))
        assert lines   # converted, not refused on occupancy

    def test_wrong_forced_setting_errors(self, tmp_path):
        # Forcing P1 on a structure that needs Fm-3m cannot reproduce the
        # four-atom expansion, so the verified override fails loudly.
        with pytest.raises(CifConversionError, match="reproduce"):
            cif_to_skeleton(_cif("au_fcc_225.cif"), space_override="1_a")

    def test_forced_setting_accepts_correct_token(self, tmp_path):
        # Forcing the token auto-resolution would have chosen succeeds
        # (and still verifies) -- without hard-coding which letter it is.
        _, auto = cif_to_skeleton(_cif("si_fd3m_origin1.cif"))
        _, forced = cif_to_skeleton(
            _cif("si_fd3m_origin1.cif"), space_override=auto)
        assert forced == auto


class TestCellMode:
    """The ``full`` / ``prim`` token the converted skeleton carries
    (DESIGN 5.7).  ``prim`` asks ``structure_control`` to reduce the
    space group's conventional cell to its primitive one."""

    def _cell_token(self, skl_path):
        """The skeleton's full/prim token -- the lone line reading
        exactly ``full`` or ``prim``."""

        with open(skl_path) as handle:
            for line in handle:
                if line.strip() in ("full", "prim"):
                    return line.strip()
        raise AssertionError(f"no full/prim token in {skl_path}")

    def test_the_default_is_the_conventional_cell(self, tmp_path):
        out = str(tmp_path / "au.skl")
        convert(_cif("au_fcc_225.cif"), out)
        assert self._cell_token(out) == "full"

    def test_prim_writes_the_prim_token(self, tmp_path):
        out = str(tmp_path / "au.skl")
        convert(_cif("au_fcc_225.cif"), out, cell_mode="prim")
        assert self._cell_token(out) == "prim"

    def test_prim_reduces_an_f_centred_cell_fourfold(
            self, tmp_path, _sc_import):
        # The reduction itself, end to end: fcc gold expands to four
        #   atoms in the conventional cell and one in the primitive,
        #   the n = 4 of an F-centred lattice.  The asymmetric unit
        #   stored on disk is identical either way -- only the token
        #   differs -- so this exercises structure_control's
        #   reduction, not the converter's arithmetic.
        conventional = str(tmp_path / "au-full.skl")
        primitive = str(tmp_path / "au-prim.skl")
        convert(_cif("au_fcc_225.cif"), conventional)
        convert(_cif("au_fcc_225.cif"), primitive, cell_mode="prim")
        assert (_count_asymmetric_atoms(conventional)
                == _count_asymmetric_atoms(primitive))

        full_cell = _sc_import()
        full_cell.read_input_file(conventional)
        reduced = _sc_import()
        reduced.read_input_file(primitive)
        assert full_cell.num_atoms == 4
        assert reduced.num_atoms == 1

    def test_prim_reduces_diamond_silicon(self, tmp_path, _sc_import):
        # The same for the diamond structure the seed manifest is
        #   built from: eight atoms conventional, two primitive.
        primitive = str(tmp_path / "si-prim.skl")
        convert(_cif("si_fd3m_origin1.cif"), primitive,
                cell_mode="prim")
        reduced = _sc_import()
        reduced.read_input_file(primitive)
        assert reduced.num_atoms == 2

    def test_verification_still_runs_on_the_conventional_cell(
            self, tmp_path):
        # The space-group check compares the expansion against the
        #   CIF's own atom list, which is a CONVENTIONAL list, so the
        #   candidate loop must build as `full` whatever cell the
        #   caller asked for.  Were the token applied before
        #   verification, every candidate would miss and this would
        #   raise CifConversionError instead of resolving.
        _, token = cif_to_skeleton(_cif("si_fd3m_origin1.cif"),
                                   cell_mode="prim")
        assert token.startswith("227")
