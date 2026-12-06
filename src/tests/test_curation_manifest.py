## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the curation-manifest schema library's writer.

These exercise :func:`curation_manifest.format_manifest` and its
file-producing counterpart :func:`write_manifest`, with the central
guarantee being a round-trip: a manifest written by the emitter reads
back through :func:`load_manifest_v2` to the same manifest -- the
database-wide ``[characterization]`` recipe and the reference solids
both survive unchanged.  The readers themselves are covered alongside
the producer in test_build_initial_potentials.py.
"""

import dataclasses

import pytest

from curation_manifest import (
    BasisDevelopment,
    CurationManifest,
    ReferenceSolid,
    ReferenceEntry,
    ManifestFingerprint,
    format_manifest,
    write_manifest,
    load_manifest_v2,
    load_structure_sources,
    default_run_settings,
    default_characterization,
    resolve_settings,
    DEFAULT_KPOINT_CONVERGENCE_THRESHOLD,
    KPOINT_CLIMB_KEYS,
)
import mesh_climb

pytestmark = pytest.mark.unit


def _characterization() -> list[ManifestFingerprint]:
    """The database-wide preferred recipe: one reduce and one
    bispectrum declaration, each the family's single preferred
    record (DESIGN 5.7).  The reader stamps ``preferred=True`` on
    every ``[characterization]`` record, so that is the shape a
    round-trip recovers."""

    return [
        ManifestFingerprint(
            method="reduce",
            sub_spec={"level": 2, "thick": 0.5,
                      "cutoff": 5.0, "tolerance": 0.05},
            preferred=True),
        ManifestFingerprint(
            method="bispectrum",
            sub_spec={"twoj1": 8, "twoj2": 8, "cutoff": 9.0},
            preferred=True)]


def _si_solid(**overrides) -> ReferenceSolid:
    """A valid single-element Si reference solid (cod-sourced) with
    one default customization.  The customization carries a single
    NON-preferred per-entry fingerprint override (a coarser
    bispectrum), exercising the per-entry path; the preferred recipe
    lives in the manifest's [characterization] block, not here."""

    base = dict(
        reference_id="si_diamond",
        system_type="crystalline",
        basis="fb",
        functional="wigner",
        kpoint_integration="gaussian",
        kpoint_spec={"shift": [0.0, 0.0, 0.0]},
        scf_threshold=1.0e-6,
        cod_id=2104737,
        cod_revision="201401",
        structure_path=None,
        entries=[ReferenceEntry(
            element="Si", atom_site=1, default=True,
            description="Si diamond, site 1", label=None,
            fingerprints=[
                ManifestFingerprint(
                    method="bispectrum",
                    sub_spec={"twoj1": 6, "twoj2": 4},
                    preferred=False)])])
    base.update(overrides)
    return ReferenceSolid(**base)


def _manifest(*solids, characterization=None,
              defaults=None, harvest=None) -> CurationManifest:
    """Wrap reference solids in a manifest, defaulting to the
    standard preferred recipe so every round-trip exercises the
    [characterization] block unless a test overrides it.
    ``defaults`` populates the optional [defaults] run settings and
    ``harvest`` the optional [harvest] harvest settings."""

    return CurationManifest(
        schema_version=2, manifest_path="(in memory)",
        characterization=(characterization
                          if characterization is not None
                          else _characterization()),
        defaults=defaults if defaults is not None else {},
        harvest=harvest if harvest is not None else {},
        reference_solids=list(solids))


def _write_and_load(manifest, tmp_path):
    """Write a manifest to a temp file and read it back."""
    path = tmp_path / "manifest.toml"
    write_manifest(manifest, str(path))
    return load_manifest_v2(str(path))


# ==============================================================
#  Round-trip: written manifest reads back to the same manifest
# ==============================================================

def test_cod_solid_round_trips(tmp_path):
    """A cod-sourced solid with a customization and a per-entry
    fingerprint override survives a format -> write ->
    load_manifest_v2 round-trip, and the database-wide preferred
    recipe round-trips alongside it."""
    original = _si_solid()
    loaded = _write_and_load(_manifest(original), tmp_path)
    assert loaded.schema_version == 2
    assert loaded.characterization == _characterization()
    assert loaded.reference_solids == [original]


def test_structure_path_solid_round_trips(tmp_path):
    """A structure_path solid round-trips too.  The path must
    resolve to an existing file (rule 4), so the skeleton is
    created beside the manifest before loading."""
    (tmp_path / "a_si.skl").write_text("# placeholder skeleton\n")
    original = _si_solid(
        reference_id="a_si", system_type="amorphous",
        cod_id=None, cod_revision=None,
        structure_path="a_si.skl")
    loaded = _write_and_load(_manifest(original), tmp_path)
    assert loaded.reference_solids == [original]


def test_multiple_solids_round_trip(tmp_path):
    """Two reference solids in one manifest both survive.  Only the
    first carries the element's single default customization (rule
    7); the second contributes a non-default, non-fingerprinted Si
    site."""
    first = _si_solid()
    second = _si_solid(
        reference_id="si_bc8", cod_id=4350826,
        cod_revision="297572",
        entries=[ReferenceEntry(
            element="Si", atom_site=1, default=False,
            description="Si BC8, site 1", label=None,
            fingerprints=[])])
    loaded = _write_and_load(_manifest(first, second), tmp_path)
    assert loaded.reference_solids == [first, second]


def test_source_description_round_trips(tmp_path):
    """A per-solid source_description is emitted when present and
    reads back verbatim; an absent one stays None and is omitted."""
    with_hint = _si_solid(
        source_description="Si in the diamond structure (Fd-3m).")
    text = format_manifest(_manifest(with_hint))
    assert ('source_description = "Si in the diamond '
            'structure (Fd-3m)."') in text
    loaded = _write_and_load(_manifest(with_hint), tmp_path)
    assert loaded.reference_solids[0].source_description == \
        "Si in the diamond structure (Fd-3m)."

    without = format_manifest(_manifest(_si_solid()))
    assert "source_description =" not in without


# ==============================================================
#  Layout choices the emitter makes
# ==============================================================

def test_floats_use_readable_repr_not_padded_scientific():
    """Manifest floats read naturally -- shortest round-trippable
    repr, not the database writer's 17-digit padded form."""
    text = format_manifest(_manifest(_si_solid()))
    assert "scf_threshold = 1e-06" in text
    assert "thick = 0.5" in text
    assert "tolerance = 0.05" in text
    # The padded binary64 form must NOT appear.
    assert "e-06" not in text.replace("1e-06", "")


def test_inline_table_keeps_authored_key_order():
    """A sub_spec keeps the order it was authored in, rather than
    being alphabetised, so it reads in its natural sequence.  The
    preferred reduce recipe lives in the [characterization] block."""
    text = format_manifest(_manifest(_si_solid()))
    assert ("sub_spec = { level = 2, thick = 0.5, "
            "cutoff = 5.0, tolerance = 0.05 }") in text


def test_characterization_block_emitted_without_preferred_key(
        tmp_path):
    """The preferred recipe is emitted as a [characterization]
    block, one [[characterization.fingerprint]] per method.  The
    preferred flag is structural, so it is NEVER serialized -- not
    on the characterization records and not on per-entry overrides
    -- yet the reader recovers it from the block each record lands
    in."""
    text = format_manifest(_manifest(_si_solid()))
    assert "[characterization]" in text
    assert text.count("[[characterization.fingerprint]]") == 2
    assert "preferred" not in text

    loaded = _write_and_load(_manifest(_si_solid()), tmp_path)
    # Characterization records read back preferred; the per-entry
    #   override reads back non-preferred -- both derived from the
    #   block, not from any written flag.
    assert all(fp.preferred for fp in loaded.characterization)
    entry = loaded.reference_solids[0].entries[0]
    assert all(not fp.preferred for fp in entry.fingerprints)


def test_no_characterization_block_when_recipe_empty():
    """A manifest with no preferred recipe emits no
    [characterization] block, and the reader tolerates its
    absence (an empty recipe)."""
    text = format_manifest(
        _manifest(_si_solid(), characterization=[]))
    assert "[characterization]" not in text


# ==============================================================
#  Optional customization fields: emitted only when set
# ==============================================================

def test_label_omitted_when_absent_emitted_when_present(tmp_path):
    """An absent label is left out (derived at harvest); an explicit
    label is emitted and round-trips."""
    without = format_manifest(_manifest(_si_solid()))
    assert "label =" not in without

    entry = ReferenceEntry(
        element="Si", atom_site=1, default=True,
        description="Si diamond", label="si_diamond-Si1",
        fingerprints=[])
    labelled = _si_solid(entries=[entry])
    text = format_manifest(_manifest(labelled))
    assert 'label = "si_diamond-Si1"' in text
    loaded = _write_and_load(_manifest(labelled), tmp_path)
    assert loaded.reference_solids[0].entries[0].label == \
        "si_diamond-Si1"


def test_optional_customization_fields_omitted_when_absent(
        tmp_path):
    """Every customization field is optional (DESIGN 5.2.2).  An
    entry that sets none emits a bare [[reference_solid.entry]]
    header with no field lines, and reads back all-None / False."""
    bare = _si_solid(entries=[ReferenceEntry()])
    text = format_manifest(_manifest(bare))
    assert "[[reference_solid.entry]]" in text
    assert "element =" not in text
    assert "atom_site =" not in text
    assert "description =" not in text
    # default=False is the absent reading, so no default line.
    assert "default =" not in text

    loaded = _write_and_load(_manifest(bare), tmp_path)
    entry = loaded.reference_solids[0].entries[0]
    assert entry.element is None
    assert entry.atom_site is None
    assert entry.default is False
    assert entry.description is None
    assert entry.label is None


def test_default_emitted_only_when_true(tmp_path):
    """A default = true customization emits its flag and round-trips;
    a default = false one omits it (the absent flag reads as
    false)."""
    text = format_manifest(_manifest(_si_solid()))
    assert "default = true" in text
    assert "default = false" not in text


def test_empty_kpoint_spec_renders_braces(tmp_path):
    """An empty kpoint_spec renders as {} and round-trips (the
    density is then left to predict-then-verify)."""
    solid = _si_solid(kpoint_spec={})
    text = format_manifest(_manifest(solid))
    assert "kpoint_spec = {}" in text
    loaded = _write_and_load(_manifest(solid), tmp_path)
    assert loaded.reference_solids[0].kpoint_spec == {}


def test_description_with_special_characters_round_trips(tmp_path):
    """A description carrying quotes and a tab is escaped and reads
    back byte-for-byte."""
    entry = ReferenceEntry(
        element="Si", atom_site=1, default=True,
        description='Si "diamond"\tphase', label=None,
        fingerprints=[])
    solid = _si_solid(entries=[entry])
    loaded = _write_and_load(_manifest(solid), tmp_path)
    assert loaded.reference_solids[0].entries[0].description == \
        'Si "diamond"\tphase'


# ==============================================================
#  [defaults] block + run-setting resolution (DESIGN 5.7)
# ==============================================================

_DEFAULTS = {
    "basis": "fb", "functional": "wigner",
    "kpoint_integration": "gaussian",
    "kpoint_spec": {"shift": [0.0, 0.0, 0.0]},
    "scf_threshold": 1.0e-6}


def _sparse_si(**overrides) -> ReferenceSolid:
    """A Si solid that inherits every run setting (all None),
    unless an override pins one."""
    sparse = dict(basis=None, functional=None,
                  kpoint_integration=None, kpoint_spec=None,
                  scf_threshold=None)
    sparse.update(overrides)
    return _si_solid(**sparse)


def test_defaults_block_round_trips(tmp_path):
    # A [defaults] block plus a solid that inherits every run
    #   setting round-trips: the loaded solid stays sparse (None
    #   where inherited) and the [defaults] survive.
    original = _sparse_si()
    loaded = _write_and_load(
        _manifest(original, defaults=dict(_DEFAULTS)), tmp_path)
    assert loaded.defaults == _DEFAULTS
    assert loaded.reference_solids == [original]
    assert loaded.reference_solids[0].basis is None


def test_writer_omits_inherited_settings():
    # The emitted TOML carries a [defaults] table and the solid
    #   names none of the inherited run settings.
    text = format_manifest(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS)))
    assert "[defaults]" in text
    solid_block = text.split("[[reference_solid]]", 1)[1]
    for key in ("basis", "functional", "kpoint_integration",
                "kpoint_spec", "scf_threshold"):
        assert key not in solid_block


def test_harvest_block_round_trips(tmp_path):
    # An authored [harvest] block survives a write -> read cycle.
    #   Without this the writer silently drops a curator's
    #   tightened tolerance and the next load falls back to the
    #   built-in default -- a change of the convergence criterion
    #   nobody asked for (DESIGN 5.7; PSEUDOCODE 11.6).
    harvest = {"kpoint_convergence_threshold": 2.5e-4}
    loaded = _write_and_load(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS),
                  harvest=dict(harvest)), tmp_path)
    assert loaded.harvest == harvest


def test_harvest_block_omitted_when_unset():
    # A manifest that leans on the built-in default names no
    #   [harvest] block, so the writer emits none -- silent when
    #   unset, faithful when written down.
    text = format_manifest(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS)))
    assert "[harvest]" not in text


def test_kpoint_climb_subtable_round_trips(tmp_path):
    # A full [harvest.kpoint_climb] tuning sub-table survives a
    #   write -> read cycle knob for knob (DESIGN 5.7 / 3.12.6).
    #   Includes max_stride (the bracket cap) and the string-valued
    #   climb_shape, so the emitter's string quoting round-trips too.
    climb = {"max_count": 24, "confidence_high": 0.8,
             "grid_width": 2, "start_offset_moderate": 1,
             "start_offset_cold": 3, "flat_needed_confident": 1,
             "flat_needed_cold": 2, "max_stride": 16,
             "climb_shape": "unit_step",
             "stride_flatness_multiple": 3.0,
             "metal_gap_threshold": 0.05,
             "crystalline_floor_axis_count": 4}
    loaded = _write_and_load(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS),
                  harvest={"kpoint_climb": climb}), tmp_path)
    assert loaded.harvest["kpoint_climb"] == climb


def test_kpoint_climb_partial_subtable_round_trips(tmp_path):
    # Only the knobs a curator wrote are emitted and read back; the
    #   rest fall to their built-in defaults at resolve time, not
    #   here, so the manifest stays sparse.
    climb = {"max_count": 30}
    text = format_manifest(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS),
                  harvest={"kpoint_climb": climb}))
    assert "[harvest.kpoint_climb]" in text
    assert "max_count" in text
    assert "confidence_high" not in text
    loaded = _write_and_load(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS),
                  harvest={"kpoint_climb": climb}), tmp_path)
    assert loaded.harvest["kpoint_climb"] == {"max_count": 30}


def test_unknown_kpoint_climb_knob_rejected(tmp_path):
    # A mistyped climb knob fails loudly at load rather than
    #   silently taking a default (DESIGN 3.12.6).  Written by hand
    #   because the emitter only emits known knobs.
    text = format_manifest(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS)))
    text += "\n[harvest.kpoint_climb]\nconfidence_hi = 0.8\n"
    path = tmp_path / "manifest.toml"
    path.write_text(text)
    with pytest.raises(ValueError, match="unknown.*knob"):
        load_manifest_v2(str(path))


def test_kpoint_climb_keys_match_mesh_climb():
    # KPOINT_CLIMB_KEYS stays in step with mesh_climb's policy
    #   fields plus the ceiling, so the manifest schema and the
    #   resolver cannot drift (DESIGN 5.7 / 3.12.6).
    assert set(KPOINT_CLIMB_KEYS) == (
        set(mesh_climb.PolicyThresholds._fields) | {"max_count"})


def test_authored_harvest_threshold_reaches_the_solid(tmp_path):
    # The end the curator actually cares about: a tolerance
    #   written once in [harvest] resolves onto every solid that
    #   does not override it, ACROSS a write -> read cycle.
    loaded = _write_and_load(
        _manifest(_sparse_si(), defaults=dict(_DEFAULTS),
                  harvest={"kpoint_convergence_threshold": 2.5e-4}),
        tmp_path)
    solid = resolve_settings(loaded.reference_solids[0],
                             loaded.defaults, loaded.harvest)
    assert solid.kpoint_convergence_threshold == 2.5e-4


def test_per_solid_override_is_emitted(tmp_path):
    # A solid that overrides one setting keeps just that one; the
    #   rest still inherit (stay None).
    loaded = _write_and_load(
        _manifest(_sparse_si(basis="eb"),
                  defaults=dict(_DEFAULTS)), tmp_path)
    solid = loaded.reference_solids[0]
    assert solid.basis == "eb"
    assert solid.functional is None


def test_resolve_settings_fills_from_defaults():
    # An inherited run setting resolves from [defaults]; an override
    #   survives; the harvest threshold falls back to the built-in
    #   when neither the solid nor [harvest] names it.
    resolved = resolve_settings(_sparse_si(basis="eb"), _DEFAULTS, {})
    assert resolved.basis == "eb"
    assert resolved.functional == "wigner"
    assert resolved.kpoint_spec == {"shift": [0.0, 0.0, 0.0]}
    assert resolved.scf_threshold == 1.0e-6
    assert resolved.kpoint_convergence_threshold == \
        DEFAULT_KPOINT_CONVERGENCE_THRESHOLD


def test_resolve_settings_harvest_threshold_precedence():
    # The harvest threshold resolves solid's own -> [harvest] block
    #   -> built-in default, in that order.
    own = _sparse_si(kpoint_convergence_threshold=1.0e-3)
    assert resolve_settings(own, _DEFAULTS, {}) \
        .kpoint_convergence_threshold == 1.0e-3
    inherited = resolve_settings(
        _sparse_si(), _DEFAULTS,
        {"kpoint_convergence_threshold": 2.0e-3})
    assert inherited.kpoint_convergence_threshold == 2.0e-3
    built_in = resolve_settings(_sparse_si(), _DEFAULTS, {})
    assert built_in.kpoint_convergence_threshold == \
        DEFAULT_KPOINT_CONVERGENCE_THRESHOLD


def test_unresolvable_setting_raises(tmp_path):
    # A solid that omits a setting with no [defaults] for it is a
    #   hard error (rule 2): the value is not resolvable.
    partial = dict(_DEFAULTS)
    del partial["scf_threshold"]
    with pytest.raises(ValueError, match="not resolvable"):
        _write_and_load(
            _manifest(_sparse_si(), defaults=partial), tmp_path)


def test_default_helpers_match_authoring_values():
    # The shared defaults the authoring tools emit (DESIGN 5.7).
    settings = default_run_settings()
    assert settings["basis"] == "fb"
    assert settings["functional"] == "wigner"
    # Tetrahedral, not Gaussian: the producer must choose before it
    #   knows whether the solid is a metal (PSEUDOCODE 11.6).
    assert settings["kpoint_integration"] == "linear-tetrahedral"
    assert settings["kpoint_spec"] == {}
    assert settings["scf_threshold"] == 1.0e-6
    recipe = default_characterization()
    assert [fp.method for fp in recipe] == ["reduce", "bispectrum"]
    assert all(fp.preferred for fp in recipe)


# ==============================================================
#  Schema version 3 and the basis_development tags (DESIGN 5.7
#  rules 1 and 12; PSEUDOCODE 48.2)
# ==============================================================

def _tags(**overrides) -> BasisDevelopment:
    """A valid set of basis-development tags for the Si solid."""

    base = dict(role="calibration", cost_tier=1,
                tests_basis_of=["Si"],
                chemical_setting=["elemental"])
    base.update(overrides)
    return BasisDevelopment(**base)


def _manifest_v3(*solids) -> CurationManifest:
    """The standard test manifest at schema version 3."""

    return dataclasses.replace(_manifest(*solids), schema_version=3)


def _tagged_text(table_lines: str, version: int = 3,
                 system_type: str = "crystalline") -> str:
    """A complete one-solid manifest as TOML text, with the given
    lines as the body of its basis_development table.  Written as
    text, not through the writer, so that a table the writer would
    never produce can be put in front of the reader."""

    return (
        f"schema_version = {version}\n\n"
        "[characterization]\n"
        "[[characterization.fingerprint]]\n"
        'method = "reduce"\n'
        "sub_spec = { level = 2, thick = 0.5, cutoff = 5.0, "
        "tolerance = 0.05 }\n\n"
        "[defaults]\n"
        'basis = "fb"\nfunctional = "wigner"\n'
        'kpoint_integration = "gaussian"\n'
        "kpoint_spec = { density = 60.0 }\n"
        "scf_threshold = 1e-06\n\n"
        "[[reference_solid]]\n"
        'reference_id = "si_diamond"\n'
        f'system_type = "{system_type}"\n'
        "cod_id = 2104737\n"
        'cod_revision = "201401"\n\n'
        "[reference_solid.basis_development]\n"
        + table_lines)


_GOOD_TABLE = ('role = "calibration"\ncost_tier = 1\n'
               'tests_basis_of = ["Si"]\n'
               'chemical_setting = ["elemental"]\n')


def _load_text(text: str, tmp_path):
    """Write manifest text to a temp file and read it strictly."""

    path = tmp_path / "manifest.toml"
    path.write_text(text)
    return load_manifest_v2(str(path))


def test_version_3_tags_load(tmp_path):
    loaded = _load_text(_tagged_text(_GOOD_TABLE), tmp_path)
    assert loaded.schema_version == 3
    tags = loaded.reference_solids[0].basis_development
    assert tags == _tags()


def test_version_2_without_tags_loads_as_before(tmp_path):
    # An existing manifest needs no edit: version 2 is still read,
    #   and its solids simply carry no tags.
    loaded = _write_and_load(_manifest(_si_solid()), tmp_path)
    assert loaded.schema_version == 2
    assert loaded.reference_solids[0].basis_development is None


def test_version_3_without_tags_loads(tmp_path):
    loaded = _write_and_load(_manifest_v3(_si_solid()), tmp_path)
    assert loaded.schema_version == 3
    assert loaded.reference_solids[0].basis_development is None


@pytest.mark.parametrize("version", [1, 4])
def test_unknown_versions_refused(tmp_path, version):
    text = _tagged_text(_GOOD_TABLE, version=version)
    with pytest.raises(ValueError, match="manifest rule 1"):
        _load_text(text, tmp_path)


def test_tags_refused_at_version_2(tmp_path):
    text = _tagged_text(_GOOD_TABLE, version=2)
    with pytest.raises(ValueError, match="rule 12.*schema_version"):
        _load_text(text, tmp_path)


## Each case is one faulty table body and a word its refusal must
##   contain.  Every refusal must also name rule 12.
_BAD_TABLES = [
    # a key is missing
    ('role = "calibration"\ncost_tier = 1\n'
     'tests_basis_of = ["Si"]\n', "missing"),
    # a key that is not one of the four (here, an earlier name)
    (_GOOD_TABLE + 'bonding = ["oxide"]\n', "not allowed"),
    # a role that does not exist
    (_GOOD_TABLE.replace('"calibration"', '"training"'), "role"),
    # a cost tier that does not exist, and one of the wrong type
    (_GOOD_TABLE.replace("tier = 1", "tier = 4"), "cost_tier"),
    (_GOOD_TABLE.replace("tier = 1", "tier = true"), "cost_tier"),
    (_GOOD_TABLE.replace("tier = 1", 'tier = "1"'), "cost_tier"),
    # a role and a cost tier that do not go together
    (_GOOD_TABLE.replace("tier = 1", "tier = 3"), "cost_tier"),
    (_GOOD_TABLE.replace('"calibration"', '"validation"'),
     "cost_tier"),
    # tests_basis_of: empty, repeated, not a list, not an element
    (_GOOD_TABLE.replace('["Si"]', "[]"), "tests_basis_of"),
    (_GOOD_TABLE.replace('["Si"]', '["Si", "Si"]'),
     "tests_basis_of"),
    (_GOOD_TABLE.replace('["Si"]', '"Si"'), "tests_basis_of"),
    (_GOOD_TABLE.replace('["Si"]', '["Xx"]'), "element symbol"),
    # chemical_setting: empty, repeated, a word not in the list
    (_GOOD_TABLE.replace('["elemental"]', "[]"),
     "chemical_setting"),
    (_GOOD_TABLE.replace('["elemental"]', '["oxide", "oxide"]'),
     "chemical_setting"),
    (_GOOD_TABLE.replace('["elemental"]', '["oxides"]'),
     "chemical_setting"),
]


@pytest.mark.parametrize("table_lines, word", _BAD_TABLES)
def test_faulty_tags_refused(tmp_path, table_lines, word):
    with pytest.raises(ValueError) as refusal:
        _load_text(_tagged_text(table_lines), tmp_path)
    message = str(refusal.value)
    assert "manifest rule 12" in message
    assert word in message


def test_validation_role_takes_cost_tier_3(tmp_path):
    table = (_GOOD_TABLE.replace('"calibration"', '"validation"')
             .replace("tier = 1", "tier = 3"))
    loaded = _load_text(_tagged_text(table), tmp_path)
    tags = loaded.reference_solids[0].basis_development
    assert (tags.role, tags.cost_tier) == ("validation", 3)


def test_molecule_setting_needs_molecular_system_type(tmp_path):
    # `chemical_setting` may not contradict `system_type`.
    table = _GOOD_TABLE.replace('["elemental"]', '["molecule"]')
    with pytest.raises(ValueError, match="rule 12.*system_type"):
        _load_text(_tagged_text(table), tmp_path)
    loaded = _load_text(
        _tagged_text(table, system_type="molecular"), tmp_path)
    tags = loaded.reference_solids[0].basis_development
    assert tags.chemical_setting == ["molecule"]


def test_relaxed_reader_returns_the_same_tags(tmp_path):
    # expand_manifest completes a sketch from the relaxed view, so
    #   that view must carry the tags too.
    path = tmp_path / "manifest.toml"
    path.write_text(_tagged_text(_GOOD_TABLE))
    sources = load_structure_sources(str(path))
    assert sources[0].basis_development == _tags()


def test_relaxed_reader_refuses_faulty_tags(tmp_path):
    path = tmp_path / "manifest.toml"
    path.write_text(_tagged_text(
        _GOOD_TABLE.replace('["elemental"]', '["oxides"]')))
    with pytest.raises(ValueError, match="manifest rule 12"):
        load_structure_sources(str(path))


def test_tags_round_trip_through_the_writer(tmp_path):
    tags = _tags(tests_basis_of=["Si", "O"],
                 chemical_setting=["oxide", "layer"])
    solid = _si_solid(basis_development=tags)
    loaded = _write_and_load(_manifest_v3(solid), tmp_path)
    assert loaded.reference_solids[0].basis_development == tags
    # The customization that follows the table is still read: the
    #   sub-table must not swallow the entry behind it.
    assert len(loaded.reference_solids[0].entries) == 1


def test_writer_emits_one_named_subtable():
    text = format_manifest(_manifest_v3(
        _si_solid(basis_development=_tags())))
    assert text.count("[reference_solid.basis_development]") == 1
    assert 'role = "calibration"' in text
    assert 'tests_basis_of = ["Si"]' in text


def test_writer_refuses_tags_at_version_2():
    # The version is never raised quietly on the curator's behalf.
    manifest = _manifest(_si_solid(basis_development=_tags()))
    with pytest.raises(ValueError, match="schema_version 3"):
        format_manifest(manifest)
