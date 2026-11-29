## 4d. Wiring the Mesh Map Through the makeinput ->
        kp-file -> imago Chain (DESIGN 3.2, 3.4, 3.9)

Section 4c gives the mesh map as algorithms; this section
places them across the three stages that produce a k-point
mesh, and specifies that the shift is no longer chosen by
crystal-system name.  The controlling fact: the shift depends
on the parity of the resolved counts (4c.3), and in density
mode the counts are resolved inside imago (4c.2).  So the
automatic shift is resolved in imago, after the counts;
makeinput records only the request.

### 4d.1 makeinput: record the shift request, select nothing

makeinput writes the shift REQUEST into the kp file and does
not choose a shift.  An unset shift is the AUTO sentinel
`-1 -1 -1`; an explicit `-kpshift` is passed through verbatim.
No code in makeinput maps a crystal system to a shift.

```
function shift_request_for_kpfile(settings):
    # DESIGN 3.2 / 3.9.  The shift written to the kp file is the
    # request, not a resolved value.  A whole-Gamma group is
    # handled separately (3.6): its canonical 1x1x1 / "0 0 0"
    # form is written by the Gamma path, never the sentinel.
    return settings.kp_shift        # AUTO sentinel or explicit
```

The AUTO sentinel is distinguishable from any real shift,
which lies in [0, 1); `-1 -1 -1` never denotes an offset.

### 4d.2 imago readKPoints: parse the request, flag AUTO

```
function readKPointShift(file):
    read 'KP_SHIFT_A_B_C'
    read kPointShift(1..3)                    # three floats
    # The sentinel is a request to select later (4c.3), not a
    # usable offset.  Flag it; resolve it in initializeKPoints
    # once the counts are known.
    isAutoShift = all(kPointShift(i) == -1 for i in 1..3)
```

### 4d.3 imago initializeKPoints: counts, then shift, then mesh

This realizes the driver of 4c.6 in imago's module-state
style, wired to the two mesh style codes.  The essential
change from the earlier flow is order: the reciprocal
operations are formed FIRST, because the axis classes and the
shift selection both need them, and the count selection needs
the classes.

```
# Style code 2 (density mode).  DESIGN 3.2 step 3.
elif kPointStyleCode == 2:
    computeRealPointOps()
    computeRecipPointOps()
    classes = computeAxisClasses(abcRecipPointOps,          # 4c.1
                                 numPointOps)
    numAxialKPoints = selectAxialCounts(                   # 4c.2
        minKPointDensity, recipMag, recipCellVolume, classes)
    resolveShift(classes)
    initializeKPointMesh(applySymmetry)     # 4c.4 + 4c.5

# Style code 1 (explicit mesh).  numAxialKPoints came from the
# file; the shift may still be an AUTO request.
elif kPointStyleCode == 1:
    computeRealPointOps()
    computeRecipPointOps()
    classes = computeAxisClasses(abcRecipPointOps, numPointOps)
    resolveShift(classes)
    initializeKPointMesh(applySymmetry)


function resolveShift(classes):
    # DESIGN 3.9 / 4c.3.  Resolve an AUTO request from the
    # counts; else honor the explicit shift, zeroing any single-
    # point axis (3.6) and warning if it is not invariant -- an
    # override is the user's prerogative, but a non-invariant
    # shift reduces poorly.
    if isAutoShift:
        kPointShift = selectShift(abcRecipPointOps,
                                  numPointOps, numAxialKPoints)
    else:
        for i in 1..3:
            if numAxialKPoints(i) == 1:
                kPointShift(i) = 0
        if not isShiftInvariant(kPointShift,
                diag(numAxialKPoints), diag(1 / numAxialKPoints),
                abcRecipPointOps, numPointOps):
            warn("explicit k-point shift is not invariant under"
                 + " the cell's point group; symmetry reduction"
                 + " may be incomplete (DESIGN 3.9)")
```

`initializeKPointMesh` is the 4c.4 + 4c.5 routine: it builds
the full Monkhorst-Pack mesh, then folds it to the IBZ with
the reciprocal-lattice-periodic match when `applySymmetry`
is 1.  The full mesh is retained (`numFullMeshKP`,
`fullKPToIBZKPMap`) so tetrahedron integration (LAT) tiles the
whole mesh even when the eigenvalue problem uses the IBZ --
this is how one built mesh serves both the reduced and the
full (LAT) consumers.

### 4d.4 Parallel consumer: the makeKPoints executable

The standalone `makeKPoints` program (`makekpoints.F90`, its
own `foldMesh`) pre-generates explicit k-point lists on the
non-density path, and folds with the same raw comparison that
4c.5 replaces.  It is a second consumer of the reduction and
needs the same reciprocal-lattice-periodic match, so it does
not under-reduce non-orthogonal cells while imago's own path
does.  Its fold adopts `isPeriodicMatch` (4c.5) identically;
the count and shift selection (4c.1-4c.3) do not apply there,
since that path receives explicit counts and shift.

### 4d.5 Emit the resolved mesh to the run output

Once `initializeKPoints` has resolved the mesh --
`numAxialKPoints` set, and `numKPoints` after the fold --
imago writes two labeled records to the main run output (the
settled SCF output on Fortran unit 20, `gs_scf-fb.out`), so
imago.py can recover the mesh without re-deriving it
(DESIGN 6.1.2; the parse is 12.5).  The resolved mesh is a
per-run fact, constant across SCF cycles, so it does NOT
belong in the per-cycle iteration file where the energy and
gap live; a labeled record in the settled output is the robust
home (DESIGN 6.1.6 prefers settled files to stdout scraping).

Each record follows imago's own label/value convention: the
all-caps tag on its own line, the value on the next line (as
`KPOINT_STYLE_CODE` and the other kp tags are written and
echoed).

```
# In initializeKPoints.  builtAxialMesh is a local logical,
# false on entry, set true ONLY inside the style-code 1 and 2
# branches, which are the branches that build a uniform mesh
# AND compute the axis classes.  The file's style code alone
# is not the test: the SYBD and MTOP branches take precedence
# over it and build their own k-point sets without touching
# axisClass, so a record keyed on the style code would report
# a class vector nobody computed.
if builtAxialMesh:
    write unit 20: "RESOLVED_KP_MESH"
    write unit 20: numAxialKPoints(1), numAxialKPoints(2),
                   numAxialKPoints(3)
    write unit 20: "RESOLVED_KP_COUNT"
    write unit 20: numKPoints
    # Validation hook for the producer's axis-class port (4c.7):
    #   emit the resolved axis-class label of each reciprocal
    #   axis, so a producer self-test can assert its own
    #   axisClassesForCell reproduces what imago resolved.
    write unit 20: "RESOLVED_KP_CLASSES"
    write unit 20: axisClass(1), axisClass(2), axisClass(3)
```

`RESOLVED_KP_MESH` is the full uniform mesh's axial counts;
`RESOLVED_KP_COUNT` is the number of k-points actually
computed -- the IBZ size when symmetry was applied, the full-
mesh size otherwise.  `RESOLVED_KP_CLASSES` is the axis-class
label vector (`axisClass`, filled by `computeAxisClasses`,
4c.1) -- three integers whose equality pattern says which axes
the point group couples; it exists to validate the producer's
4c.7 mirror, not for the run itself.  Only the mesh style-code
branches (1 and 2) emit these.  An explicit-list run (style 0)
builds no axial mesh and emits none; a band-structure (SYBD)
or polarization (MTOP) run replaces the loaded set with its
own path or full string mesh (DESIGN 2.6) and emits none
either.  In every such case imago.py records them as absent
(6.1.2).

---

