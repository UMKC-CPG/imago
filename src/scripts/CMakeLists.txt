## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# CMake file for Imago set of scripts.

# Document the current location
message("At the set of scripts.")

# The toolchain switcher envs.sh is deliberately NOT in this list.
# It is a shell file you *source* (never run), so it lives tracked in
# .imago/ from the clone -- exactly like the sourced imagorc file --
# rather than being installed into bin/ as a program.

# Four files in this directory are deliberately NOT installed, because
#   none of them can run as it stands: ab2pf.py and nanoTube.py are
#   Python 2 and fail to parse under Python 3; collectSYBD.py is an
#   unfinished stub with empty "if" and "for" bodies; lmp2skl.py has no
#   entry point and hard-codes a private path.  They stay in src/scripts
#   for future repair.  Add one back here when it works again.
set (SCRIPTS
   angle_utils.py
   basis_gen.py basisQuality.py bond_analysis.py
   build_initial_potentials.py
   cif2skl.py cluster_probe.py cod_fish.py
   condense.py curation_manifest.py
   deadmd.py deadmd_validity.py dump2skl.py
   element_data.py element_pct.py expand_manifest.py
   graspElems.py
   guidance_db.py guidance_harvest.py guidance_promote.py
   hdf5Comp.py
   imago.py initial_potential_db.py insert3cbo.py interFit.py
   make_veusz_graph.py makeBDB.py makeBOND.py makeFittedRhoV.py
   makegroups.py makePDOS.py makePotDB.py make_reactions.py makeSGDB.py
   makeSYBD.py makeinput.py matchers.py mesh_climb.py mod_struct.py
   org_radwavefn.py osrecurintg.py osrecurintgana.py osrecurintgnum.py
   osrecurintglib.py osrecurintg_makenum.py
   pdb2skl.py pdf_neutron.py plot_deadmd.py plotgraph.py porosity.py pot2plot.py
   processPOPTC.py
   reference_runs.py reference_structures.py runIsoAtoms.py
   skl2isaacs.py skl2pdb.py skl2vasp.py struct2skl.py structure_control.py
   symmetry.py
   tidy_scratch.py
   unpackImagoDB.py
   vasp2skl.py viewCell.py
   xyz2skl.py)

set (RC_FILES
   basisQualityrc.py
   bond_analysisrc.py
   clusterrc.py
   condenserc.py
   dump2sklrc.py
   esviewrc.py
   hdf5Comprc.py
   graspElemsrc.py
   imagorc.py
   insert3cborc.py interFitrc.py
   makeBDBrc.py makeBONDrc.py makeFittedRhoVrc.py
   makeinputrc.py makePDOSrc.py makePotDBrc.py make_reactionsrc.py
   makeSYBDrc.py mod_structrc.py
   osrecurintg_makenumrc.py osrecurintgrc.py
   pdb2sklrc.py plotgraphrc.py porosityrc.py pot2plotrc.py processPOPTCrc.py
   runIsoAtomsrc.py
   skl2isaacsrc.py skl2pdbrc.py skl2vasprc.py struct2sklrc.py
   vasp2sklrc.py viewCellrc.py
   xyz2sklrc.py)

# The three script-related installs below are tagged with CMake
# install COMPONENTs (scripts / kaleidoscope / rc).  This lets the
# toolchain be refreshed into bin/ (and .imago/) WITHOUT recompiling
# the Fortran engine: the imago_scripts helper in .imago/envs.sh runs
# "cmake --install --component ..." for just these components, and
# that install step never builds a target.  A plain "make install"
# still installs every component, so the full production install is
# unchanged -- the tags are purely additive.
install (PROGRAMS ${SCRIPTS} DESTINATION bin COMPONENT scripts)

# Install the kaleidoscope flight-runner package (DESIGN 6.2)
# as a directory under bin/.  Unlike the flat scripts above it is
# a Python *package*, so the whole directory is copied; it becomes
# importable as `kaleidoscope` by any script run out of bin/
# (bin/ is the script's sys.path[0]) and by a Parsl worker whose
# PYTHONPATH includes bin/.  Only the .py sources are installed:
# FILES_MATCHING keeps just the *.py files, and the __pycache__
# directories are pruned with an explicit EXCLUDE so the install
# carries no compiled bytecode and no empty cache directories.
install (DIRECTORY kaleidoscope
         DESTINATION bin
         COMPONENT kaleidoscope
         FILES_MATCHING
         PATTERN "__pycache__" EXCLUDE
         PATTERN "*.py")

# SPECIAL PROCESS FOR RC FILES: #################################
# Install RC files only if they do not already exist, so that user
# edits made after the initial install are preserved across future
# "make install" runs.  To force an overwrite (e.g. when upstream
# defaults change), reconfigure with:
#   cmake -DIMAGO_FORCE_RC_INSTALL=ON ...
# and re-run "make install".
option(IMAGO_FORCE_RC_INSTALL
    "Overwrite existing RC files on install even if they already exist"
    OFF)

foreach(RC_FILE ${RC_FILES})
    if(IMAGO_FORCE_RC_INSTALL)
        install(PROGRAMS ${RC_FILE} DESTINATION ".imago" COMPONENT rc)
    else()
        install(CODE "
            set(_src \"${CMAKE_CURRENT_SOURCE_DIR}/${RC_FILE}\")
            set(_dest
                \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/.imago\")
            set(_dst \"\${_dest}/${RC_FILE}\")
            if(NOT EXISTS \"\${_dst}\")
                file(INSTALL DESTINATION \"\${_dest}\"
                    TYPE PROGRAM
                    FILES \"\${_src}\")
            else()
                message(STATUS
                    \"Skipping existing RC file: \${_dst}\")
            endif()
        " COMPONENT rc)
    endif()
endforeach()
