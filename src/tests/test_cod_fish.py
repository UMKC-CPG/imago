## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for cod_fish.py -- the COD acquisition front-end (ARCHITECTURE
9.5).

These cover the offline logic: CSV parsing, advisory ranking, the
index/id resolution that lets a student pin a row by its small table
number, and the strict revision check (with the HTTP layer stubbed so no
test hits the network).
"""

import tomllib
import types

import pytest

import cod_fish
from cod_fish import CodFishError
from curation_manifest import load_manifest_v2, default_run_settings


# A trimmed COD result.php CSV -- a leading comment line (skipped) then a
# header and two single-element silicon rows: a named, ambient, common
# spacegroup phase, and an unnamed high-pressure one in a different group.
_CSV = (
    "# Search results from the Crystallography Open Database\n"
    "file,a,b,c,alpha,beta,gamma,vol,celltemp,diffrtemp,"
    "cellpressure,diffrpressure,sg,sgNumber,commonname,chemname,"
    "mineral,formula,calcformula\n"
    "2104737,5.43,5.43,5.43,90,90,90,160.1,,,,,F d -3 m,227,,,"
    "Silicon,- Si -,Si\n"
    "9000001,6.62,6.62,6.62,90,90,90,290.3,,,11000000,,I a -3,206,"
    ",,,- Si -,Si\n")


class TestParseCsv:
    def test_extracts_rows_and_fields(self):
        rows = cod_fish._parse_cod_csv(_CSV)
        assert [r["id"] for r in rows] == ["2104737", "9000001"]
        assert rows[0]["sgnum"] == "227"
        assert rows[0]["name"] == "Silicon"     # mineral column
        assert rows[0]["formula"] == "- Si -"

    def test_skips_comment_lines(self):
        # The leading '#' line must not become a spurious row.
        assert len(cod_fish._parse_cod_csv(_CSV)) == 2


class TestRank:
    def test_named_ambient_consensus_outranks_oddball(self):
        rows = cod_fish._parse_cod_csv(_CSV)
        ordered = cod_fish.rank(rows)
        best, best_reasons = ordered[0]
        assert best["id"] == "2104737"          # named + ambient
        assert "ambient" in best_reasons
        assert any("named" in r for r in best_reasons)
        # The high-pressure entry is flagged non-ambient.
        worst, worst_reasons = ordered[-1]
        assert worst["id"] == "9000001"
        assert "non-ambient" in worst_reasons

    def test_ambient_when_conditions_blank(self):
        # COD leaves T/P blank for room-condition measurements.
        assert cod_fish._is_ambient(
            {"celltemp": "", "diffrtemp": "", "cellpressure": "",
             "diffrpressure": ""})

    def test_high_temperature_marks_non_ambient(self):
        assert not cod_fish._is_ambient(
            {"celltemp": "900", "diffrtemp": "", "cellpressure": "",
             "diffrpressure": ""})


class TestIndexResolution:
    def _session(self):
        return [{"id": "1111111"}, {"id": "2222222"},
                {"id": "3333333"}]

    def test_indices_map_to_ids(self):
        assert cod_fish.resolve_ids(["1", "3"], self._session()) == [
            "1111111", "3333333"]

    def test_ranges_expand(self):
        assert cod_fish.resolve_ids(["1-3"], self._session()) == [
            "1111111", "2222222", "3333333"]

    def test_large_number_is_raw_cod_id(self):
        # A seven-digit value above the row count is a raw id, not an
        # index, so raw ids still work with a session present.
        assert cod_fish.resolve_ids(["9008463"], self._session()) == [
            "9008463"]

    def test_raw_ids_without_session(self):
        assert cod_fish.resolve_ids(["9008463"], None) == ["9008463"]

    def test_non_numeric_token_errors(self):
        with pytest.raises(CodFishError, match="row index or COD id"):
            cod_fish.resolve_ids(["wat"], self._session())


class TestRevisionGuard:
    def _stub(self, monkeypatch, body):
        monkeypatch.setattr(
            cod_fish, "_http_get", lambda url, timeout=60: body)

    def test_cif_revision_parsed(self):
        assert cod_fish.cif_revision(
            b"#$Revision: 291735 $\ndata_x\n") == "291735"

    def test_fetch_verifies_matching_revision(self, monkeypatch):
        self._stub(monkeypatch, b"#$Revision: 42 $\ndata_x\n")
        # Matching revision returns the bytes without error.
        assert cod_fish.fetch_cif("123", revision="42").startswith(
            b"#$Revision")

    def test_fetch_refuses_mismatched_revision(self, monkeypatch):
        self._stub(monkeypatch, b"#$Revision: 42 $\ndata_x\n")
        with pytest.raises(CodFishError, match="does not match"):
            cod_fish.fetch_cif("123", revision="99")

    def test_fetch_without_revision_skips_check(self, monkeypatch):
        self._stub(monkeypatch, b"#$Revision: 42 $\ndata_x\n")
        assert cod_fish.fetch_cif("123") == b"#$Revision: 42 $\ndata_x\n"


class TestServerChoice:
    """Which server a request goes to (PSEUDOCODE 11.8): a name from
    a closed table, given by the caller, by the environment variable
    or by default -- never an address."""

    MAIN = "https://www.crystallography.net/cod"
    MIRROR = "https://qiserver.ugr.es/cod"

    def _record_addresses(self, monkeypatch, body):
        """Replace the HTTP call with one that records each address
        asked and returns ``body``."""

        asked = []

        def fake_get(url, timeout=60):
            asked.append(url)
            return body

        monkeypatch.setattr(cod_fish, "_http_get", fake_get)
        return asked

    def test_default_is_the_main_server(self, monkeypatch):
        monkeypatch.delenv("IMAGO_COD_SERVER", raising=False)
        assert cod_fish.cod_base() == self.MAIN

    def test_a_named_server_is_used(self, monkeypatch):
        monkeypatch.delenv("IMAGO_COD_SERVER", raising=False)
        assert cod_fish.cod_base("ugr") == self.MIRROR
        assert cod_fish.cod_base("main") == self.MAIN

    def test_the_variable_names_a_server(self, monkeypatch):
        monkeypatch.setenv("IMAGO_COD_SERVER", "ugr")
        assert cod_fish.cod_base() == self.MIRROR
        # A name given by the caller wins over the variable.
        assert cod_fish.cod_base("main") == self.MAIN

    def test_an_empty_variable_means_the_default(self, monkeypatch):
        monkeypatch.setenv("IMAGO_COD_SERVER", "")
        assert cod_fish.cod_base() == self.MAIN

    @pytest.mark.parametrize("source", ["argument", "variable"])
    def test_an_unknown_server_is_refused(self, monkeypatch, source):
        # In particular an ADDRESS is refused: only names are taken.
        bad_name = "https://example.com/cod"
        monkeypatch.delenv("IMAGO_COD_SERVER", raising=False)
        with pytest.raises(CodFishError) as refusal:
            if source == "argument":
                cod_fish.cod_base(bad_name)
            else:
                monkeypatch.setenv("IMAGO_COD_SERVER", bad_name)
                cod_fish.cod_base()
        assert "unknown COD server" in str(refusal.value)
        assert "'main', 'ugr'" in str(refusal.value)

    def test_fetch_asks_the_chosen_server(self, monkeypatch):
        monkeypatch.delenv("IMAGO_COD_SERVER", raising=False)
        asked = self._record_addresses(
            monkeypatch, b"#$Revision: 42 $\ndata_x\n")
        cod_fish.fetch_cif("123")
        cod_fish.fetch_cif("123", revision="42", server="ugr")
        monkeypatch.setenv("IMAGO_COD_SERVER", "ugr")
        cod_fish.fetch_cif("123")
        assert asked == [
            self.MAIN + "/123.cif", self.MIRROR + "/123.cif",
            self.MIRROR + "/123.cif"]

    def test_a_mirror_does_not_weaken_the_revision_check(
            self, monkeypatch):
        self._record_addresses(
            monkeypatch, b"#$Revision: 42 $\ndata_x\n")
        with pytest.raises(CodFishError, match="does not match"):
            cod_fish.fetch_cif("123", revision="99", server="ugr")

    def test_search_asks_the_chosen_server(self, monkeypatch):
        monkeypatch.delenv("IMAGO_COD_SERVER", raising=False)
        asked = self._record_addresses(monkeypatch, b"")
        cod_fish.search(["Si"])
        cod_fish.search(["Si"], server="ugr")
        assert asked[0].startswith(self.MAIN + "/result.php?")
        assert asked[1].startswith(self.MIRROR + "/result.php?")

    def test_the_option_reaches_get_and_search(
            self, monkeypatch, tmp_path, capsys):
        monkeypatch.delenv("IMAGO_COD_SERVER", raising=False)
        monkeypatch.chdir(tmp_path)
        asked = self._record_addresses(
            monkeypatch, b"#$Revision: 42 $\ndata_x\n")
        assert cod_fish.main(["get", "123", "--server", "ugr"]) == 0
        assert cod_fish.main(
            ["search", "-e", "Si", "--server", "ugr"]) == 0
        assert asked[0] == self.MIRROR + "/123.cif"
        assert asked[1].startswith(self.MIRROR + "/result.php?")
        capsys.readouterr()

    def test_the_option_takes_only_listed_names(self, capsys):
        with pytest.raises(SystemExit):
            cod_fish.main(["get", "123", "--server", "elsewhere"])
        assert "invalid choice" in capsys.readouterr().err


class TestAutoReferenceId:
    """reference_id derived from CIF metadata: formula + H-M symbol +
    IT number + publication year (DESIGN 5.7)."""

    _DIAMOND = (b"#$Revision: 100 $\n"
                b"_chemical_formula_sum 'Si'\n"
                b"_symmetry_space_group_name_H-M 'F d -3 m :1'\n"
                b"_space_group_IT_number 227\n"
                b"_journal_year 2010\n")

    def test_builds_formula_symbol_number_year(self):
        assert cod_fish._auto_reference_id(self._DIAMOND) == \
            "si_fd-3m_227_2010"

    def test_drops_setting_and_slash_from_symbol(self):
        cif = (b"_chemical_formula_sum 'Si'\n"
               b"_symmetry_space_group_name_H-M 'P 63/m m c'\n"
               b"_space_group_IT_number 194\n_journal_year 1984\n")
        assert cod_fish._auto_reference_id(cif) == "si_p63mmc_194_1984"

    def test_reduces_formula_unit(self):
        cif = (b"_chemical_formula_sum 'Fe4 O6'\n"
               b"_symmetry_space_group_name_H-M 'R -3 c'\n"
               b"_space_group_IT_number 167\n_journal_year 1990\n")
        assert cod_fish._auto_reference_id(cif) == "fe2o3_r-3c_167_1990"

    def test_omits_year_when_absent(self):
        cif = (b"_chemical_formula_sum 'Si'\n"
               b"_symmetry_space_group_name_H-M 'I m m a'\n"
               b"_space_group_IT_number 74\n")
        assert cod_fish._auto_reference_id(cif) == "si_imma_74"

    def test_none_when_space_group_missing(self):
        cif = b"_chemical_formula_sum 'Si'\n_journal_year 2010\n"
        assert cod_fish._auto_reference_id(cif) is None


class TestCompositionAndDescription:
    """The discovery hints cod_fish writes into a sketch: the
    composition and a human description from the CIF metadata."""

    _DIAMOND = (b"_chemical_formula_sum 'Si'\n"
                b"_chemical_name_common 'Silicon'\n"
                b"_symmetry_space_group_name_H-M 'F d -3 m :1'\n"
                b"_space_group_IT_number 227\n_journal_year 2010\n")

    def test_composition_lists_elements_sorted(self):
        assert cod_fish._composition(self._DIAMOND) == ["Si"]
        assert cod_fish._composition(
            b"_chemical_formula_sum 'Fe2 O3'\n") == ["Fe", "O"]

    def test_description_uses_name_spacegroup_year(self):
        # The setting suffix (":1") is dropped from the H-M symbol.
        assert cod_fish._source_description(self._DIAMOND) == \
            "Silicon, F d -3 m (227), 2010"

    def test_description_falls_back_to_formula(self):
        cif = (b"_chemical_formula_sum 'Si'\n"
               b"_symmetry_space_group_name_H-M 'I m m a'\n"
               b"_space_group_IT_number 74\n_journal_year 1993\n")
        assert cod_fish._source_description(cif) == \
            "Si, I m m a (74), 1993"


class TestManifestFragment:
    def test_fragment_carries_id_and_revision(self):
        fragment = cod_fish._manifest_fragment(
            [{"id": "9008463", "revision": "291735"}])
        assert "cod_id = 9008463" in fragment
        assert 'cod_revision = "291735"' in fragment
        assert "reference_id" in fragment

    def test_emits_schema_version_header(self):
        # A pin's output is a complete, ready-to-read sketch.
        fragment = cod_fish._manifest_fragment(
            [{"id": "1", "revision": "1",
              "reference_id": "si_imma_74_1993"}])
        assert fragment.startswith("schema_version = 3")
        assert 'reference_id = "si_imma_74_1993"' in fragment

    def test_uses_auto_reference_id_when_present(self):
        fragment = cod_fish._manifest_fragment(
            [{"id": "2104737", "revision": "201401",
              "reference_id": "si_fd-3m_227_2010"}])
        assert 'reference_id = "si_fd-3m_227_2010"' in fragment
        assert "cod_2104737" not in fragment

    def test_disambiguates_colliding_reference_ids(self):
        # Two stubs reducing to the same name: the second gets a
        #   trailing counter so reference_id stays unique (rule 5).
        fragment = cod_fish._manifest_fragment([
            {"id": "1", "revision": "1",
             "reference_id": "si_p63mmc_194"},
            {"id": "2", "revision": "2",
             "reference_id": "si_p63mmc_194"}])
        assert 'reference_id = "si_p63mmc_194"' in fragment
        assert 'reference_id = "si_p63mmc_194_2"' in fragment

    def test_falls_back_to_cod_id_without_reference_id(self):
        fragment = cod_fish._manifest_fragment(
            [{"id": "9008463", "revision": "1"}])
        assert 'reference_id = "cod_9008463"' in fragment

    def test_emits_elements_and_description_hints(self):
        fragment = cod_fish._manifest_fragment([{
            "id": "9011656", "revision": "291877",
            "reference_id": "si_imma_74_1993",
            "elements": ["Si"],
            "description": "Silicon, I m m a (74), 1993"}])
        assert 'elements = ["Si"]' in fragment
        assert ('source_description = '
                '"Silicon, I m m a (74), 1993"') in fragment


class TestCompleteManifest:
    """The default ``pin`` output: a complete, runnable manifest built
    from the shared library and rendered through its writer."""

    _PINNED = [{
        "id": "9008463", "revision": "291735",
        "reference_id": "si_fd-3m_227_2010",
        "elements": ["Si"],
        "description": "Silicon, F d -3 m (227), 2010"}]

    def test_round_trips_through_the_reader(self, tmp_path):
        # The strongest check: what pin writes, the producer's reader
        #   accepts and parses back into the same structure.
        path = tmp_path / "manifest.toml"
        path.write_text(cod_fish._complete_manifest(self._PINNED))
        manifest = load_manifest_v2(str(path))
        assert len(manifest.reference_solids) == 1
        solid = manifest.reference_solids[0]
        assert solid.reference_id == "si_fd-3m_227_2010"
        assert solid.cod_id == 9008463
        assert solid.cod_revision == "291735"
        assert solid.system_type == "crystalline"

    def test_carries_shared_defaults_and_recipe(self, tmp_path):
        # The [defaults] block and [characterization] recipe come from
        #   the shared library, so they match what the reader resolves.
        text = cod_fish._complete_manifest(self._PINNED)
        raw = tomllib.loads(text)
        assert raw["defaults"] == default_run_settings()
        methods = {fingerprint["method"]
                   for fingerprint in raw["characterization"]["fingerprint"]}
        assert methods == {"reduce", "bispectrum"}

    def test_omits_sketch_only_cruft(self, tmp_path):
        # The complete manifest carries no discovery hints and no
        #   "# fill in" reminder -- those belong to the sketch.
        text = cod_fish._complete_manifest(self._PINNED)
        assert "# fill in" not in text
        assert "elements = " not in text

    def test_cod_id_is_an_integer(self):
        # pin() may carry the id as text; the schema wants an int, so
        #   the writer must emit it unquoted.
        text = cod_fish._complete_manifest(self._PINNED)
        assert "cod_id = 9008463" in text
        assert 'cod_id = "9008463"' not in text

    def test_source_description_rides_along(self, tmp_path):
        path = tmp_path / "manifest.toml"
        path.write_text(cod_fish._complete_manifest(self._PINNED))
        solid = load_manifest_v2(str(path)).reference_solids[0]
        assert solid.source_description == \
            "Silicon, F d -3 m (227), 2010"

    def test_writes_no_entries(self, tmp_path):
        # The harvest auto-discovers environments, so a fresh manifest
        #   carries no [[reference_solid.entry]] customizations.
        path = tmp_path / "manifest.toml"
        path.write_text(cod_fish._complete_manifest(self._PINNED))
        solid = load_manifest_v2(str(path)).reference_solids[0]
        assert solid.entries == []

    def test_disambiguates_colliding_reference_ids(self, tmp_path):
        # reference_id uniqueness (rule 5) is shared with the sketch
        #   via _named_pins, so it holds in the complete manifest too.
        pinned = [
            {"id": "1", "revision": "1",
             "reference_id": "si_p63mmc_194"},
            {"id": "2", "revision": "2",
             "reference_id": "si_p63mmc_194"}]
        path = tmp_path / "manifest.toml"
        path.write_text(cod_fish._complete_manifest(pinned))
        names = [solid.reference_id
                 for solid in load_manifest_v2(str(path)).reference_solids]
        assert names == ["si_p63mmc_194", "si_p63mmc_194_2"]


class TestPinDispatch:
    """The ``pin`` verb prints the complete manifest by default and the
    sketch under --sketch-only."""

    _PINNED = [{"id": "9008463", "revision": "291735",
                "reference_id": "si_fd-3m_227_2010"}]

    def _run(self, monkeypatch, capsys, sketch_only, save_cif=None):
        # Stub pin() so no network is hit; run _run_pin with a minimal
        #   args stand-in carrying just the four fields it reads.
        monkeypatch.setattr(
            cod_fish, "pin",
            lambda targets, session_rows=None, server=None:
            self._PINNED)
        monkeypatch.setattr(cod_fish, "load_session", lambda: [])
        args = types.SimpleNamespace(targets=["1"],
                                     sketch_only=sketch_only,
                                     save_cif=save_cif, server=None)
        assert cod_fish._run_pin(args) == 0
        return capsys.readouterr().out

    def test_default_prints_complete_manifest(self, monkeypatch,
                                              capsys):
        out = self._run(monkeypatch, capsys, sketch_only=False)
        assert "[defaults]" in out
        assert "[characterization]" in out
        assert "# fill in" not in out

    def test_sketch_only_prints_sketch(self, monkeypatch, capsys):
        out = self._run(monkeypatch, capsys, sketch_only=True)
        assert "# fill in" in out
        assert "[defaults]" not in out


class TestSaveCif:
    """``pin --save-cif`` writes out the CIFs the pin already fetched,
    named by the reference_id each structure's manifest block carries
    (PSEUDOCODE 11.7)."""

    # Two structures that reduce to the SAME base reference_id.  This
    #   is the case the pseudocode says decides where the write has to
    #   happen: the second one's manifest name gains a counter, and a
    #   file named during the fetch loop would not know that yet.
    _COLLIDING = [
        {"id": "9008463", "revision": "291735",
         "reference_id": "si_fd-3m_227_2010", "cif": b"FIRST STRUCTURE"},
        {"id": "1010064", "revision": "247114",
         "reference_id": "si_fd-3m_227_2010", "cif": b"SECOND STRUCT"}]

    def test_names_match_the_manifest_and_do_not_collide(self, tmp_path):
        target = tmp_path / "cifs"          # deliberately absent
        written = cod_fish.save_pinned_cifs(self._COLLIDING, str(target))
        assert target.is_dir()              # created on demand
        assert len(set(written)) == 2       # neither overwrote the other

        # Each file must hold the structure its own manifest block
        #   names -- not whichever happened to be pinned last.
        manifest = cod_fish._complete_manifest(self._COLLIDING)
        named = list(cod_fish._named_pins(self._COLLIDING))
        for (name, entry), path in zip(named, written):
            assert path.endswith(f"{name}.cif")
            assert open(path, "rb").read() == entry["cif"]
            assert f'reference_id = "{name}"' in manifest

    def test_repin_overwrites_rather_than_failing(self, tmp_path):
        first = cod_fish.save_pinned_cifs(self._COLLIDING, str(tmp_path))
        again = cod_fish.save_pinned_cifs(self._COLLIDING, str(tmp_path))
        assert first == again

    def test_report_stays_off_standard_output(self, monkeypatch, capsys,
                                              tmp_path):
        # `pin > manifest.toml` is the whole authoring step, so a report
        #   on standard output would be redirected into the manifest.
        monkeypatch.setattr(cod_fish, "pin",
                            lambda targets, session_rows=None,
                            server=None: self._COLLIDING)
        monkeypatch.setattr(cod_fish, "load_session", lambda: [])
        args = types.SimpleNamespace(targets=["1"], sketch_only=False,
                                     save_cif=str(tmp_path),
                                     server=None)
        assert cod_fish._run_pin(args) == 0
        captured = capsys.readouterr()
        assert "Wrote " not in captured.out
        assert captured.out.lstrip().startswith("schema_version")
        assert captured.err.count("Wrote ") == 2


class TestStoichiometry:
    """Element specs carry optional counts (2Fe / Fe2); by default a
    count selects the exact reduced formula unit, while --fuzzy hands
    the count to COD's own broader match."""

    # file 2 (Fe4 O6, Z=2) reduces to Fe2O3; file 4 (Fe25 O32) and
    # file 5 (non-stoichiometric) do not -- the exact filter keeps 1,2.
    _CSV = ("# header comment\n"
            "file,formula,sgNumber\n"
            "1,- Fe2 O3 -,167\n"
            "2,- Fe4 O6 -,167\n"
            "3,- Fe3 O4 -,227\n"
            "4,- Fe25 O32 -,1\n"
            "5,- Fe0.911 O -,225\n")

    def _stub(self, monkeypatch):
        monkeypatch.setattr(
            cod_fish, "_http_get",
            lambda url, timeout=120: self._CSV.encode())

    def test_spec_count_either_side(self):
        assert cod_fish._parse_element_spec("2Fe") == (2, "Fe")
        assert cod_fish._parse_element_spec("Fe2") == (2, "Fe")
        assert cod_fish._parse_element_spec("Fe") == (None, "Fe")
        assert cod_fish._parse_element_spec("o") == (None, "O")

    def test_spec_rejects_double_count(self):
        with pytest.raises(CodFishError):
            cod_fish._parse_element_spec("2Fe2")

    def test_spec_rejects_garbage(self):
        with pytest.raises(CodFishError):
            cod_fish._parse_element_spec("42")

    def test_count_box_leading_space_for_one_letter(self):
        assert cod_fish._cod_count_box("Fe", 2) == "Fe 2"
        assert cod_fish._cod_count_box("O", 3) == " O 3"

    def test_reduced_formula_gcd_and_nonstoich(self):
        assert cod_fish._reduced_formula(
            {"Fe": 4.0, "O": 6.0}) == {"Fe": 2, "O": 3}
        assert cod_fish._reduced_formula(
            {"Fe": 0.911, "O": 1.0}) is None

    def test_default_keeps_exact_formula_unit(self, monkeypatch):
        self._stub(monkeypatch)
        ids = [r["id"] for r in cod_fish.search(["2Fe", "3O"])]
        assert ids == ["1", "2"]      # Fe2O3 and Fe4O6 (->Fe2O3)

    def test_fuzzy_skips_client_filter(self, monkeypatch):
        self._stub(monkeypatch)
        ids = [r["id"] for r in cod_fish.search(["2Fe", "3O"],
                                                fuzzy=True)]
        assert ids == ["1", "2", "3", "4", "5"]
