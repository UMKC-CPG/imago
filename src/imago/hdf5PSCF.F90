!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_PSCFHDF5

   ! Use the HDF5 module for HDF5 defined types (e.g. size_t and hid_t).
   use HDF5

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Declare the file ID.
   integer(hid_t) :: pscf_fid

   ! Declare the property list for the pscf file and its associated parameters.
   integer(hid_t)  :: pscf_plid
   integer         :: mdc_nelmts  ! Meta-data cache num elements.
   integer(size_t) :: rdcc_nelmts ! Raw-data chunk cache num elements.
   integer(size_t) :: rdcc_nbytes ! Raw-data chunk cache size in bytes.
   real            :: rdcc_w0     ! Raw-data chunk cache weighting parameter.

   ! Declare the kPoint group ID.
   integer(hid_t) :: kPoint_gid

   ! Declare shared variables that are used for creating attributes that will
   !   track the completion of all datasets.
   integer(hid_t) :: attribInt_dsid ! Attribute dataspace.
   integer(hsize_t), dimension (1) :: attribIntDims ! Dataspace dimensionality

   ! Everything above belongs to the post-SCF file of the state that this
   !   call of the program is computing. The two IDs below are a SECOND
   !   file and its k-point group, used by one job only: the near-edge
   !   (PACS) spectrum, whose initial states come from the ground state
   !   and whose final states come from the core-hole state (DESIGN 49).
   !   The call that forms the transitions computes the core-hole state,
   !   so the ground state's post-SCF file, made by an earlier call in the
   !   same directory, is opened here read only. An ordinary ground-state
   !   run never opens it. Both files are opened and closed in this module
   !   and nowhere else.
   integer(hid_t) :: groundPACS_fid
   integer(hid_t) :: groundPACSKPoint_gid

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains

subroutine initHDF5_PSCF (numStates)

   ! Use necessary modules.
   use O_TimeStamps

   ! Use the HDF5 module.
   use HDF5

   ! Use the subsection object modules for pscf.
   use O_PSCFIntegralsHDF5
   use O_PSCFEigValHDF5
   use O_PSCFEigVecHDF5
   use O_PSCFFieldHDF5
   use O_CommandLine, only: excitedQN_n, excitedQN_l, &
         & doSYBD_PSCF, doMTOP_PSCF
   use O_KPoints, only: kPointGroupName

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent(in) :: numStates

   ! Declare local variables.
   integer :: hdferr
   logical :: fileExists
   logical :: groupExists
   character*15 :: fileName
   character*17 :: kPointName

   ! Log the time we start to setup the PSCF HDF5 files.
   call timeStampStart(31)

   ! Initialize the Fortran 90 HDF5 interface.
   call h5open_f(hdferr)
   if (hdferr < 0) stop 'Failed to open HDF library'

   ! Identify the file name of the hdf5 file we need to create/open. It is
   !   the file of the state this call computes: the core-hole state named
   !   on the command line, or the ground state when no core hole is asked
   !   for (both quantum numbers zero).
   call pscfFileName (excitedQN_n, excitedQN_l, fileName)

   ! Create the property list for the pscf hdf5 file and turn off
   !   chunk caching.
   call h5pcreate_f (H5P_FILE_ACCESS_F,pscf_plid,hdferr)
   if (hdferr /= 0) stop 'Failed to create pscf plid.'
   call h5pget_cache_f (pscf_plid,mdc_nelmts,rdcc_nelmts,rdcc_nbytes,rdcc_w0,&
         & hdferr)
   if (hdferr /= 0) stop 'Failed to get pscf plid cache settings.'
   call h5pset_cache_f (pscf_plid,mdc_nelmts,0_size_t,0_size_t,rdcc_w0,hdferr)
   if (hdferr /= 0) stop 'Failed to set pscf plid cache settings.'

   ! Create the name for the kPoint dependent data group.  The name
   !   records which k-point set (mesh, MTOP mesh, or band-structure
   !   path) produced the data; the one builder in O_KPoints serves
   !   this file and the SCF file so the two forms cannot drift.
   call kPointGroupName (doSYBD_PSCF, doMTOP_PSCF, kPointName)

   ! Determine if an HDF5 file already exists for this calculation.
   inquire (file=fileName, exist=fileExists)

   ! If it does, then access the existing file. If not, then create one.
   if (fileExists .eqv. .true.) then
      ! We are continuing a previous calculation, but we might not be
      !   continuing with the same set of kPoints.

      ! Open the HDF5 file for reading / writing.
      call h5fopen_f (fileName,H5F_ACC_RDWR_F,pscf_fid,hdferr,pscf_plid)
      if (hdferr /= 0) stop 'Failed to open pscf hdf5 file.'

      ! Check if a top-level group for the current kPoint set exists. If so,
      !   then we are continuing that kPoint set. Otherwise, we are starting
      !   a new kPoint set and will need to initialize it.
      call h5lexists_f(pscf_fid,kPointName,groupExists,hdferr)

      ! If the group exists, then access the kPoint dependent data.
      if (groupExists .eqv. .true.) then

         ! Open the group.
         call h5gopen_f(pscf_fid,kPointName,kPoint_gid,hdferr)

         ! Access the groups of the HDF5 file.
         call accessPSCFIntegralHDF5 (kPoint_gid)
         call accessPSCFEigVecHDF5 (kPoint_gid,numStates)
         call accessPSCFEigValHDF5 (kPoint_gid,numStates)
      else

         ! All datasets will have an attached attribute logging that the
         !   calculation has successfully completed. (Checkpointing.) Thus,
         !   we need to create the shared attribute dataspace.
         attribIntDims(1) = 1
         call h5screate_simple_f (1,attribIntDims(1),attribInt_dsid,hdferr)
         if (hdferr /= 0) stop 'Failed to create the attribInt_dsid PSCF'

         ! Create the kPoint group that will hold all kPoint dependent results.
         call h5gcreate_f(pscf_fid,kPointName,kPoint_gid,hdferr)

         ! Create the subgroups of the pscf hdf5 file. This must be done in this
         !   order due to dependencies on potPot_dsid and others.
         call initPSCFIntegralHDF5 (kPoint_gid,attribInt_dsid,attribIntDims)
         call initPSCFEigVecHDF5 (kPoint_gid,attribInt_dsid,attribIntDims,&
               & numStates)
         call initPSCFEigValHDF5 (kPoint_gid,numStates)
      endif

      ! Access the kPoint independent data
      call accessPSCFFieldHDF5 (pscf_fid)

   else
      ! We are starting a new calculation.

      ! Create the HDF5 file that will hold all the computed results. This
      !   uses the default file creation and file access properties.
      call h5fcreate_f (fileName,H5F_ACC_EXCL_F,pscf_fid,hdferr,&
            & H5P_DEFAULT_F,pscf_plid)
      if (hdferr /= 0) stop 'Failed to create pscf hdf5 file.'

      ! All datasets will have an attached attribute logging that the
      !   calculation has successfully completed. (Checkpointing.) Thus,
      !   we need to create the shared attribute dataspace.
      attribIntDims(1) = 1
      call h5screate_simple_f (1,attribIntDims(1),attribInt_dsid,hdferr)
      if (hdferr /= 0) stop 'Failed to create the attribInt_dsid PSCF'

      ! Create the kPoint group that will hold all kPoint dependent results.
      call h5gcreate_f(pscf_fid,kPointName,kPoint_gid,hdferr)

      ! Create the subgroups of the pscf hdf5 file. This must be done in this
      !   order due to dependencies on potPot_dsid and others.
      call initPSCFIntegralHDF5 (kPoint_gid,attribInt_dsid,attribIntDims)
      call initPSCFEigVecHDF5 (kPoint_gid,attribInt_dsid,attribIntDims,&
            & numStates)
      call initPSCFEigValHDF5 (kPoint_gid,numStates)
      call initPSCFFieldHDF5 (pscf_fid)
   endif


   ! Log the time we finish setting up the PSCF HDF5 files.
   call timeStampEnd(31)

end subroutine initHDF5_PSCF


subroutine closeHDF5_PSCF

   ! Use the HDF5 module.
   use HDF5

   ! Use the subsection object modules for pscf.
   use O_PSCFIntegralsHDF5, only: closePSCFIntegralHDF5
   use O_PSCFEigVecHDF5,  only: closePSCFEigVecHDF5
   use O_PSCFEigValHDF5,  only: closePSCFEigValHDF5
   use O_PSCFFieldHDF5, only: closePSCFFieldHDF5

   ! Make sure that no funny variables are defined.
   implicit none

   ! Declare local variables.
   integer :: hdferr

   ! Close access to all the subgroups and their parts.
   call closePSCFIntegralHDF5
   call closePSCFEigVecHDF5
   call closePSCFEigValHDF5
   call closePSCFFieldHDF5

   ! Close the property list.
   call h5pclose_f (pscf_plid,hdferr)
   if (hdferr /= 0) stop 'Failed to close pscf_plid.'

   ! Close the file.
   call h5fclose_f (pscf_fid,hdferr)
   if (hdferr /= 0) stop 'Failed to close pscf_fid.'

   ! Close access to the HDF5 interface.
   call h5close_f (hdferr)
   if (hdferr /= 0) stop 'Failed to close the HDF5 interface PSCF.'

end subroutine closeHDF5_PSCF


! Build the name of the post-SCF HDF5 file of one state in the post-SCF
!   basis of this run: "<edge>_pscf-<basis>.hdf5". The edge is "gs" for the
!   ground state (both quantum numbers zero) and otherwise the principal
!   quantum number followed by the letter of the angular momentum of the
!   core orbital that holds the hole ("1s", "2p", ...). The basis is "mb",
!   "fb" or "eb" for the minimal, full and extended basis.
!
! This is the one routine that knows the name. initHDF5_PSCF asks it for the
!   file of the state this call computes, and openGroundPACSHDF5_PSCF asks
!   it for the ground state's file, so the two cannot come to disagree.
subroutine pscfFileName (edgeQN_n, edgeQN_l, fileName)

   ! Import necessary object modules.
   use O_CommandLine, only: basisCode_PSCF

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent(in) :: edgeQN_n ! Principal QN of the hole; 0 = no hole.
   integer, intent(in) :: edgeQN_l ! Angular momentum QN of the hole.
   character*15, intent(out) :: fileName

   ! Declare local variables.
   character*2 :: edge

   if (edgeQN_n == 0) then
      write(edge,fmt="(a)") "gs"
   else
      if (edgeQN_l == 0) then
         write(edge,fmt="(i1,a1)") edgeQN_n, "s"
      elseif (edgeQN_l == 1) then
         write(edge,fmt="(i1,a1)") edgeQN_n, "p"
      elseif (edgeQN_l == 2) then
         write(edge,fmt="(i1,a1)") edgeQN_n, "d"
      elseif (edgeQN_l == 3) then
         write(edge,fmt="(i1,a1)") edgeQN_n, "f"
      elseif (edgeQN_l == 4) then
         write(edge,fmt="(i1,a1)") edgeQN_n, "g"
      endif
   endif
   if (basisCode_PSCF == 1) then
      write(fileName,fmt="(a2,a13)") edge,"_pscf-mb.hdf5"
   elseif (basisCode_PSCF == 2) then
      write(fileName,fmt="(a2,a13)") edge,"_pscf-fb.hdf5"
   elseif (basisCode_PSCF == 3) then
      write(fileName,fmt="(a2,a13)") edge,"_pscf-eb.hdf5"
   endif

end subroutine pscfFileName


! Open the ground state's post-SCF file, read only, for a near-edge (PACS)
!   calculation, and check that it can supply the initial states of this run
!   (DESIGN 49.5).
!
! The physics. A near-edge spectrum is made of transitions from a core
!   orbital that is occupied in the ground state to empty states of the
!   crystal with a hole in that orbital. The call that reaches this routine
!   has computed the second of these, the core-hole state, and its own
!   post-SCF file holds those wave functions. The wave functions of the
!   ground state were stored by an earlier call in the same directory, in the
!   same basis and at the same k-points, in the file opened here.
!
! The checks, each of which stops the run with a message that says what is
!   wrong. There is no fall-back to the core-hole state's own core orbital: it
!   would give a plausible spectrum by a different method.
!!   1. the file exists in the directory the program runs in;
!!   2. it holds a group for a k-point mesh of the same three counts;
!!   3. that group holds an eigenvector and an eigenvalue dataset for every
!!      k-point and spin of this run (in the two access routines);
!!   4. every k-point is marked finished, and the matrices have the number
!!      of basis functions and of states of this run (accessGroundPACS-
!!      EigVecHDF5).
!   The name of the group records the three counts of the mesh and nothing
!   else, so a mesh of the same counts with a different shift is not told
!   apart here.
!
! Must be called after initHDF5_PSCF, which opens the HDF5 library and makes
!   the file-access property list used here, and before closeHDF5_PSCF.
subroutine openGroundPACSHDF5_PSCF (numStates)

   ! Use the HDF5 module.
   use HDF5

   ! Use the subsection object modules for pscf.
   use O_PSCFEigValHDF5, only: accessGroundPACSEigValHDF5
   use O_PSCFEigVecHDF5, only: accessGroundPACSEigVecHDF5
   use O_CommandLine, only: doSYBD_PSCF, doMTOP_PSCF
   use O_KPoints, only: kPointGroupName

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define passed dummy variables.
   integer, intent(in) :: numStates

   ! Declare local variables.
   integer :: hdferr
   logical :: fileExists
   logical :: groupExists
   character*15 :: fileName
   character*17 :: kPointName

   ! The ground state is the state with no core hole: quantum numbers 0, 0.
   call pscfFileName (0, 0, fileName)

   ! The file must be there.
   inquire (file=fileName, exist=fileExists)
   if (.not. fileExists) then
      write (20,*) "The ground state's post-SCF file ",fileName
      write (20,*) 'is not in the scratch directory of this run. It is made'
      write (20,*) 'by running imago.py -pacs <edge> in this directory.'
      call flush (20)
      stop 'openGroundPACSHDF5_PSCF: ground state post-SCF file not found'
   endif

   ! Open it for reading only: nothing of the ground state is changed here.
   call h5fopen_f (fileName,H5F_ACC_RDONLY_F,groundPACS_fid,hdferr,pscf_plid)
   if (hdferr /= 0) stop 'Failed to open ground state pscf hdf5 file.'

   ! The file must hold the group of the k-point set of this run. The name is
   !   built by the same routine that named the group when it was written.
   call kPointGroupName (doSYBD_PSCF, doMTOP_PSCF, kPointName)
   call h5lexists_f (groundPACS_fid,kPointName,groupExists,hdferr)
   if ((hdferr /= 0) .or. (.not. groupExists)) then
      write (20,*) fileName,' holds no wave functions for the'
      write (20,*) 'post-SCF k-points of this run.'
      call flush (20)
      stop 'openGroundPACSHDF5_PSCF: ground state k-points not found'
   endif
   call h5gopen_f (groundPACS_fid,kPointName,groundPACSKPoint_gid,hdferr)
   if (hdferr /= 0) stop 'Failed to open ground state k-point group.'

   ! Open the wave functions and the energies, with their checks.
   call accessGroundPACSEigVecHDF5 (groundPACSKPoint_gid,numStates,fileName)
   call accessGroundPACSEigValHDF5 (groundPACSKPoint_gid,fileName)

end subroutine openGroundPACSHDF5_PSCF


! Close everything that openGroundPACSHDF5_PSCF opened. Must be called before
!   closeHDF5_PSCF, which closes the HDF5 library itself.
subroutine closeGroundPACSHDF5_PSCF

   ! Use the HDF5 module.
   use HDF5

   ! Use the subsection object modules for pscf.
   use O_PSCFEigValHDF5, only: closeGroundPACSEigValHDF5
   use O_PSCFEigVecHDF5, only: closeGroundPACSEigVecHDF5

   ! Make sure that no funny variables are defined.
   implicit none

   ! Declare local variables.
   integer :: hdferr

   ! Close the datasets and the two subgroups. Each section module closes
   !   what it opened.
   call closeGroundPACSEigVecHDF5
   call closeGroundPACSEigValHDF5

   ! Close the k-point group and then the file.
   call h5gclose_f (groundPACSKPoint_gid,hdferr)
   if (hdferr /= 0) stop 'Failed to close ground state k-point group.'
   call h5fclose_f (groundPACS_fid,hdferr)
   if (hdferr /= 0) stop 'Failed to close ground state pscf hdf5 file.'

end subroutine closeGroundPACSHDF5_PSCF


end module O_PSCFHDF5
