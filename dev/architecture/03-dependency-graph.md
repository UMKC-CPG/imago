## 3. Dependency Graph

```
makeinput.py (top-level orchestrator)
  +-- symmetry.py (read_conv_abc_point_ops: the single
  |     spaceDB operation reader; kp writer uses the
  |     fractional translations for buildAtomPerm)
  +-- (mesh mode: -kp)
  |     writes kp-scf.dat / kp-pscf.dat (style 1)
  +-- (density mode: -kpd)
  |     writes kp-scf.dat / kp-pscf.dat (style 2)
  +-- makeKPoints (legacy, no longer called by makeinput)

build_initial_potentials.py (initial-potential producer)
  +-- symmetry.py (same read_conv_abc_point_ops; the mesh
  |     climb uses the rotations for axis classes, DESIGN 3.12)
  +-- kaleidoscope (dispatch), guidance_db (dataspace)

imago.F90 (top-level dispatcher)
  +-- O_KPoints (kpoints.f90)
  |     +-- O_Lattice (recipCellVolume, invRealVectors)
  |     +-- O_AtomicSites (atom positions for buildAtomPerm)
  +-- O_DOS (dos.F90)
  |     +-- O_KPoints (eigenvalues, tetrahedra, weights)
  |     +-- O_PSCFIntg / O_SCFIntg (eigenvectors via HDF5)
  +-- populate.F90 (O_Populate)
  |     +-- O_KPoints (kPointWeight, tetrahedra,
  |     |     eigenvalues, fullKPToIBZKPMap for LAT)
  +-- bond.F90
  |     +-- O_Populate (electronPopulation or
  |     |     electronPopulation_LAT)
  |     +-- O_KPoints (fullKPToIBZKPMap,
  |     |     fullKPToIBZOpMap, numFullMeshKP:
  |     |     which star each IBZ point owns)
  |     +-- O_AtomicSites (atomPerm, invAtomPerm:
  |     |     where each atom lands under an operation)
  |     +-- O_PSCFIntg (eigenvectors via HDF5)
  +-- O_Optc (optc.F90)
  |     +-- O_KPoints (fullKPToIBZKPMap,
  |     |     fullKPToIBZOpMap, numFullMeshKP,
  |     |     kPointWeight, kPointIntgCode)
  |     +-- O_AtomicSites (atomPerm; also valeDim and
  |     |     atomSites for the decomposition index)
  |     +-- O_AtomicTypes (radial function counts per
  |     |     type, for the QN_nl resolved partials)
  |     +-- O_SecularEquation (eigenvectors, momentum
  |     |     matrix elements, eigenvalues)
  |     +-- O_OptcSpectra (optcSpectra.F90: broadening and
  |           spectrum output, total and per partial
  |           pair; carries both accumulation pathways)
  |           +-- O_KPoints (tetrahedra, tetraVol,
  |           |     numFullMeshKP, fullKPToIBZKPMap,
  |           |     fullKPToIBZOpMap: the LAT
  |           |     accumulation walks tetrahedra over
  |           |     the full mesh)
  |           +-- O_MathSubs (bloechlCornerDOSWt, fed
  |                 the corner values of the band
  |                 energy DIFFERENCE: LAT only)
  +-- O_PotentialUpdate (potentialUpdate.F90: makeSCFPot)
        +-- O_XCFunctionals (src/xcFunctionals.f90:
              wigner, ceperleyAlder, hedinLundqvist,
              vonBarthHedin, for codes 100, 101, 102,
              150, 151 and 300, 301, 302, 350, 351;
              section 18; reached through
              O_SCFExchCorrPot, section 19)

xcFunctionalTest (src/imago/auxiliary; test program)
  +-- O_XCFunctionals (and nothing of the engine)

atomRSCF (src/atomicBasis)
  +-- O_AtomXC (atomXC.f90: chooses the functional)
        +-- O_XCFunctionals (ceperleyAlder, wigner,
              hedinLundqvist, exchangeUnpol,
              exchangeRelCorrection)
```

---

