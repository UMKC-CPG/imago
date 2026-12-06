## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

# CMake file for Imago databases.

# Document the current location
message("At the set of databases.")

# Note: angles.dat was retired in TODO C41 (DESIGN 4.8.8 items 1
# and 6).  Angle types are now discovered at run time by
# geometry-derived clustering in condense.py (PSEUDOCODE 10c/10e),
# so the database file is no longer installed.  The file may
# remain in the repository for historical reference but is not
# read by any active code path.
set (DATABASES
atomicBDB.tgz atomicPDB.tgz
bond_parameters.dat
elements.dat
isotopes.dat
banner.txt
curve_colors.dat curve_marks.dat curve_styles.dat precursorDB.tgz
spaceDB.tgz sybdDB.tgz
xc_code.dat)

# The install is tagged with the CMake install COMPONENT "data", in the
# same way that src/scripts/CMakeLists.txt tags the scripts.  The
# imago_scripts helper in .imago/envs.sh installs this component along
# with the script components, so a change to one of these files reaches
# share/ without recompiling the Fortran engine.  That matters because
# the scripts and these files change together: makeinput.py, for
# example, shows xc_code.dat to the user, and a refreshed script beside
# a stale table would show the wrong thing.  A plain "make install"
# still installs every component, so the full install is unchanged.
# The packed databases (*.tgz) are copied as they are; unpacking them
# is a separate step, here exactly as after a full install.
install (PROGRAMS ${DATABASES} DESTINATION share COMPONENT data)

# The reference systems of basis development (ARCHITECTURE 16.7): the
# manifest that declares them, and the structure files that were
# written by hand (molecules, layers, slabs, tubes).  These are source
# -- no program can make them again -- so they are tracked here and
# copied whole into share/curation/, beside the pool of fetched
# structures (share/curation/structures/) that the scripts fill on
# demand.  Nothing else under share/curation/ is touched.
install (DIRECTORY curation DESTINATION share COMPONENT data)
