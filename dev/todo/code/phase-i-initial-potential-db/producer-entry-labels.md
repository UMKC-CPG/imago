#### Producer-derived entry labels (DESIGN 5.2.1)

- [x] C87 (DONE 2026-06-13). Assemble the augmented-database entry
  `label` at harvest instead of authoring it in the manifest, per
  the DESIGN 5.2.1 scheme
  `<reference_id>-<element><species>-t<type>-a<site>`.  The
  `type` (and `species`) numbers are not known until the
  grouping pass runs, so the label cannot be a manifest
  field; the harvest stage mints it after all executions
  finish.  Three coordinated changes:
  (a) co-opt the existing `datSkl.map` output of makeinput
      (`print_imago` / its sorting helper, makeinput.py:4627)
      rather than adding a new file.  It currently writes two
      columns (DAT# = sorted imago.dat atom number, SKELETON#
      = original imago.skl atom number); add three columns for
      each site's element, `atom_species_id`, and
      `atom_type_id`.  The sorting helper already returns
      `sorted_elem_id` / `sorted_spec_id` / `sorted_type_id`
      at the write point (line 4634), so the data is in hand;
      this just records the verdict so the harvester need not
      re-parse the run's input.  Update the `datSkl.map`
      docstring (makeinput.py:3373) and any reader of the
      file's column layout.
  (b) `build_initial_potentials.py` harvest path
      (`extract_potential` / its caller near line 1158) reads
      `datSkl.map`, finds the SKELETON# row equal to the
      harvested `atom_site`, takes that row's
      `(species, type)`, and builds the label as
      `f"{reference_id}-{element}{species}-t{type}-a{site}"`,
      lowercased, then stores the entry under it (the
      replace-by-label upsert keys on this assembled label).
  (c) `load_manifest_v2` relaxes manifest rule 3 so the entry
      `label` field is OPTIONAL -- when present it overrides
      the derived default (curator escape hatch); when absent
      the producer derives it per (b).  Add a label-safe
      charset check on `reference_id` (rule 5): lowercase
      letters, digits, `-`, `_`; no spaces, since the whole
      assembled label is typed into `-pot`.
  Update the manifest schema docs and the producer tests
  (datSkl.map round-trip + derived-label assembly + optional-
  override path).
  IMPLEMENTED: (a) makeinput `_sort_atoms` writes the five-column
  `datSkl.map` (DAT# SKELETON# ELEMENT SPECIES TYPE); imago.py
  `project_home_outputs` registers it as `outputs["datSkl_map"]`
  (FileNames.dat_skl_map token).  (b) producer
  `read_site_identity_map` + `assemble_entry_label`; the harvest
  loop derives the label when the entry pins none (new injectable
  `identity_fn`).  (c) `load_manifest_v2`: rule 3 no longer
  requires `label`; rule 5 adds the label-safe `reference_id`
  charset check; rule 6 guards derived-label collisions on
  `(reference_id, element, atom_site)`.  Docs: DESIGN 5.7 rules
  3/5/6 + per-entry field list; structure_control reader docstring.
  Tests: 637 pass.  The C74 smoke-test manifest still carries the
  explicit `si_diamond-si1-t1-a1`; it can now be dropped to exercise
  the derive path (label is optional).

