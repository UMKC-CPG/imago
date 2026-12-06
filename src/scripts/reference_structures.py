## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""reference_structures.py -- turn a declared reference system into
a structure file on disk (DESIGN 5.7; PSEUDOCODE 11.4 and 48.3).

Why this module exists
----------------------
A curation manifest declares each reference system either by its
number in the Crystallography Open Database (COD) or by the path of a
structure file (``curation_manifest.ReferenceSolid``).  Before any
calculation can be run on it, that declaration has to become a local
``imago.skl`` skeleton.  Doing so is called *materializing* the
structure.

More than one program needs this step.  The producer of the
initial-potential database (``build_initial_potentials.py``) was the
first, and the functions here were written inside it.  The basis test
runner (``basis_gen.py``) runs candidate basis sets over the same
declared systems and needs exactly the same step.  ARCHITECTURE 9.7
states the rule that applies: what two clients share moves into a
library when the second one needs it, and no client imports another.
This is that library.  It imports neither client.

A note on trust
---------------
:func:`materialize_structure` is the one function on these paths that
reaches the network (it fetches a CIF from COD).  Its callers hand it
a ``ReferenceSolid`` that came from one of the two manifest readers of
``curation_manifest``, which have already checked the COD number, the
revision and the reference id (ARCHITECTURE 13).
"""

import os

from curation_manifest import ReferenceSolid


def _cod_extension(ref: ReferenceSolid) -> str:
    """The on-disk extension for a fetched COD structure.  COD
    serves CIF, so v1 always writes ``.cif``; kept as a hook so a
    future format negotiation has a single place to change."""

    return ".cif"


def _fetch_cod_structure(cod_id: int, cod_revision: str,
                         dest: str) -> None:
    """Fetch one pinned COD revision to ``dest`` (DESIGN 5.7,
    Option A).  Delegates to ``cod_fish.fetch_cif``, the canonical
    strict COD fetch (ARCHITECTURE 9.5), so every client and the
    standalone ``cod_fish`` tool share one implementation.  The
    pinned revision is verified against the served CIF: a mismatch,
    a network outage, or a COD outage raises -- the fetch NEVER
    falls back to a different revision, because a silent fallback
    would desync the reproducible build from the pinned manifest.

    NOTE (C74 end-to-end): the live COD fetch needs network access
    and the COD per-revision API; it is exercised only on the
    cluster.  A ``structure_path`` manifest avoids it entirely for
    offline / unit-test runs."""

    import cod_fish

    try:
        payload = cod_fish.fetch_cif(cod_id, revision=cod_revision)
    except cod_fish.CodFishError as exc:
        raise RuntimeError(
            f"COD fetch failed for cod_id={cod_id} (pinned "
            f"revision {cod_revision!r}): {exc}.  The build pins "
            f"this revision and refuses to fall back.") from exc
    with open(dest, "wb") as handle:
        handle.write(payload)


def structure_cache_dir(pdb_root: str) -> str:
    """The directory the producer caches fetched and converted
    reference structures in -- ``<data_root>/curation/structures``,
    keyed by ``reference_id`` (ARCHITECTURE 8.1).

    It sits in the ``curation`` tree beside the flight workspace
    (``curation_workspace_root`` of the producer) and the run log
    rather than under a database, because everything the producer
    writes there is reconstructible: a deleted structure is
    re-fetched and re-converted by the next run, whereas a harvested
    potential entry cost cluster time and cannot be. Keeping the two
    apart lets the whole campaign footprint be cleared in one gesture.

    A full producer run and a ``--materialize-only`` pre-flight share
    it by default, so a pre-flight's converted skeletons are reused by
    the real run with no second fetch.  A pre-flight may redirect to
    its own location (a cache mirror) with ``--materialize-dir``.

    The basis runner (``basis_gen.py``) keeps its fetched structures
    in this same directory, so that a structure either program has
    fetched serves the other.  It names the directory from
    ``$IMAGO_DATA`` itself and passes it as ``cache_dir`` to
    :func:`materialize_structure`, having no potential database
    root to give this function."""

    data_root = os.path.dirname(pdb_root.rstrip("/"))
    return os.path.join(data_root, "curation", "structures")


def materialize_structure(ref: ReferenceSolid, manifest_dir: str,
                          pdb_root: str,
                          cache_dir: str | None = None) -> str:
    """Guarantee the reference solid's structure exists as a local
    file and return its path (Option A; DESIGN 5.7 / PSEUDOCODE
    11.4).  This is a client's ONLY network access and is
    deliberately decoupled from any run cache: it carries no SCF
    state and makes no hit/miss decision.  Recompute avoidance
    belongs to kaleidoscope's run-reuse cache (DESIGN 6.2.5), which
    keys on this file's bytes.

    A ``structure_path`` ref is a plain disk read, resolved under
    the manifest directory (rule 4 already validated it exists); it
    is expected to be an ``imago.skl``.  A ``cod_id`` ref is fetched
    once as a CIF and converted to an ``imago.skl`` with its space
    group preserved (``cif2skl``), because the run consumes a
    skeleton and a crystal's Brillouin-zone integration samples the
    irreducible wedge using that space group (ARCHITECTURE 9.5).
    Both the fetched CIF and the converted skeleton are cached in
    ``cache_dir`` (the shared ``structure_cache_dir`` in the
    ``curation`` tree when not given); the skeleton is the returned
    artifact.
    A CIF whose space group ``cif2skl`` cannot resolve is a hard
    error -- the curator then converts it by hand (with ``cif2skl``'s
    ``--space`` override) and supplies the result as a
    ``structure_path`` instead."""

    if ref.structure_path is not None:
        return os.path.join(manifest_dir, ref.structure_path)

    import cif2skl

    if cache_dir is None:
        cache_dir = structure_cache_dir(pdb_root)
    cif_path = os.path.join(
        cache_dir, ref.reference_id + _cod_extension(ref))
    # The cached SKELETON's name carries every manifest setting that
    #   changes what the conversion writes -- today just `cell`
    #   (DESIGN 5.7).  Without the qualifier a later run under a
    #   different cell is handed the earlier run's file: no error, a
    #   well-formed skeleton, and the wrong answer reported as a
    #   success.  The CIF needs no qualifier, since cod_id and
    #   cod_revision already pin its bytes.
    # Both manifest readers guarantee a resolved cell, so an unset
    #   one means a caller bypassed them.  Refuse rather than write
    #   a "<id>-None.skl" that would look like a real cached file.
    if ref.cell is None:
        raise ValueError(
            f"{ref.reference_id}: cell is unresolved; a reference "
            f"solid must come from load_manifest_v2 or "
            f"load_structure_sources, which both resolve it")
    skl_path = os.path.join(
        cache_dir, f"{ref.reference_id}-{ref.cell}.skl")
    if not os.path.exists(skl_path):
        os.makedirs(cache_dir, exist_ok=True)
        if not os.path.exists(cif_path):
            _fetch_cod_structure(ref.cod_id, ref.cod_revision, cif_path)
        try:
            cif2skl.convert(cif_path, skl_path,
                            title=ref.reference_id,
                            cell_mode=ref.cell)
        except cif2skl.CifConversionError as exc:
            raise RuntimeError(
                f"COD structure for {ref.reference_id!r} "
                f"(cod_id={ref.cod_id}) could not be converted to a "
                f"skeleton with its space group preserved: {exc}.  "
                f"Resolve it by hand with cif2skl (its --space "
                f"override) and supply the result as a structure_path "
                f"entry instead.") from exc
    return skl_path
