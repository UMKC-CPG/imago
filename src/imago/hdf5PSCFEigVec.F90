!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_PSCFEigVecHDF5

   ! Use the HDF5 module (for hsize_t and hid_t).
   use HDF5

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Declare array that holds the dimensions of the eigenvector dataset.
   integer(hsize_t), dimension (2) :: valeStatesPSCF

   ! Declare array that holds the dimensions of the chunk.
   integer(hsize_t), dimension (2) :: valeStatesPSCFChunk

   ! Declare the eigenvector subgroup of the pscf_fid.
   integer(hid_t) :: eigenVectorsPSCF_gid

   ! Declare the eigenvector dataspace.
   integer(hid_t) :: valeStatesPSCF_dsid

   ! Declare the property list for the eigenvector data space.
   integer(hid_t) :: valeStatesPSCF_plid

   ! Declare the eigenvector dataset array.  The number of datasets will depend
   !   on the number of kpoints and so it will vary.  Those datasets will be
   !   given ID numbers dynamically.  (Index1=real,imag; Index2=1..kpoints;
   !   Index3=1..spin)
   integer(hid_t), allocatable, dimension (:,:,:) :: eigenVectorsPSCF_did

   ! Declare the attribute IDs that will be used to track completion of the
   !   eigenvector calculations. We need one for each kpoint and spin (because
   !   the real and imaginary will always be completed at the same time).
   integer(hid_t), allocatable, dimension (:,:) :: eigenVectorsPSCF_aid

   ! Everything above belongs to the post-SCF file of the state that this
   !   call of the program is computing: the ground state in an ordinary
   !   run, the core-hole state in a run with a core hole. The two handles
   !   below are a SECOND set, used by one job only. A near-edge (PACS)
   !   spectrum takes its initial states from the ground state and its
   !   final states from the core-hole state (DESIGN 49). The call that
   !   forms the transitions computes the core-hole state, so its own file
   !   is reached through the first set, and the ground state's post-SCF
   !   file, made by an earlier call, is opened read only through these.
   !   An ordinary ground-state run (a density of states, a bond order)
   !   never opens them: it reaches its own file through the first set.
   !   The name says both things, the state and the job, for that reason.
   integer(hid_t) :: groundPACSEigVecPSCF_gid
   integer(hid_t), allocatable, dimension (:,:,:) :: groundPACSEigVecPSCF_did

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains

subroutine initPSCFEigVecHDF5 (pscf_fid,attribIntPSCF_dsid,&
      & attribIntDimsPSCF,numStates)

   ! Import any necessary definition modules.
   use HDF5
   use O_Kinds

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_AtomicSites, only: valeDim
   use O_Potential, only: spin

   ! Make sure that no variables are implicitly declared.
   implicit none

   ! Define the passed parameters.
   integer(hid_t) :: pscf_fid
   integer(hid_t) :: attribIntPSCF_dsid
   integer(hsize_t), dimension (1) :: attribIntDimsPSCF
   integer, intent(in) :: numStates

   ! Define local variables.
   integer :: i,j
   integer :: hdferr
   character*30 :: currentName

   ! Initialize data structure dimensions.
   valeStatesPSCF(1)    = valeDim
   valeStatesPSCF(2)    = numStates

   ! Check that the chunk size is not too large (the assumption here is that
   !   the number being stored are 8 byte reals and that we should not go over
   !   2 billion bytes. Note that if x*y = >250M and we want a*b = 250M then
   !   the additional requirement x/y = a/b leads to b = sqrt(250M/>250M)*y.
   !   Thus a = 250M/b.
   if (valeStatesPSCF(1) * valeStatesPSCF(2) > 250000000) then
      valeStatesPSCFChunk(2) = int(sqrt(real(250000000,double) / &
            & real(valeStatesPSCF(1) * valeStatesPSCF(2),double)) * &
            & valeStatesPSCF(2))
      valeStatesPSCFChunk(1) = int(250000000 / valeStatesPSCFChunk(2))
   else
      valeStatesPSCFChunk(1) = valeStatesPSCF(1)
      valeStatesPSCFChunk(2) = valeStatesPSCF(2)
   endif

   ! Create the eigenVectors group in the pscf_fid.
   call h5gcreate_f (pscf_fid,"eigenVectors",eigenVectorsPSCF_gid,hdferr)
   if (hdferr /= 0) stop 'Failed to create eigenvectorsPSCF group SCF'

   ! Create the dataspace that will be used for the energy eigen vectors.
   call h5screate_simple_f(2,valeStatesPSCF,valeStatesPSCF_dsid,hdferr)
   if (hdferr /= 0) stop 'Failed to create valeStatesPSCF dataspace SCF'

   ! Create the property list first.  Then set the properties one at a time.
   call h5pcreate_f(H5P_DATASET_CREATE_F,valeStatesPSCF_plid,hdferr)
   if (hdferr /= 0) stop 'Failed to create valeStatesPSCF plid SCF'
   call h5pset_layout_f(valeStatesPSCF_plid,H5D_CHUNKED_F,hdferr)
   if (hdferr /= 0) stop 'Failed to set valeStatesPSCF plid layout as chunked SCF'
   call h5pset_chunk_f(valeStatesPSCF_plid,2,valeStatesPSCFChunk,hdferr)
   if (hdferr /= 0) stop 'Failed to set valeStatesPSCF plid chunk size SCF'
!   call h5pset_shuffle_f(valeStatesPSCF_plid,hdferr)
   call h5pset_deflate_f   (valeStatesPSCF_plid,1,hdferr)
   if (hdferr /= 0) stop 'Failed to set valeStatesPSCF for deflation SCF'

   ! Allocate space to hold IDs for the datasets in the eigenvectors group.
#ifndef GAMMA 
   allocate (eigenVectorsPSCF_did(2,numKPoints,spin)) ! Complex
#else
   allocate (eigenVectorsPSCF_did(1,numKPoints,spin)) ! Real
#endif

   ! Create the datasets for the eigenvectors.
   do i = 1, spin
      do j = 1, numKPoints
#ifndef GAMMA
         write (currentName,fmt="(a4,i7.7,i7.7)") "real",j,i
         currentName = trim (currentName)
         call h5dcreate_f(eigenVectorsPSCF_gid,currentName,H5T_NATIVE_DOUBLE,&
               & valeStatesPSCF_dsid,eigenVectorsPSCF_did(1,j,i),hdferr,&
               & valeStatesPSCF_plid)
         if (hdferr /= 0) stop 'Failed to create eigenVectors real did PSCF SCF'
         write (currentName,fmt="(a4,i7.7,i7.7)") "imag",j,i
         currentName = trim (currentName)
         call h5dcreate_f(eigenVectorsPSCF_gid,currentName,H5T_NATIVE_DOUBLE,&
               & valeStatesPSCF_dsid,eigenVectorsPSCF_did(2,j,i),hdferr,&
               & valeStatesPSCF_plid)
         if (hdferr /= 0) stop 'Failed to create eigenVectors imag did PSCF SCF'
#else
         write (currentName,fmt="(i7.7,i7.7)") j,i
         currentName = trim (currentName)
         call h5dcreate_f(eigenVectorsPSCF_gid,currentName,H5T_NATIVE_DOUBLE,&
               & valeStatesPSCF_dsid,eigenVectorsPSCF_did(1,j,i),hdferr,&
               & valeStatesPSCF_plid)
         if (hdferr /= 0) stop 'Failed to create eigenVectors real did PSCF SCF'
#endif
      enddo
   enddo

   ! Allocate space to hold the attributes for tracking completion.
   allocate (eigenVectorsPSCF_aid(numKPoints,spin))

   ! Create the eigenvector tracking attributes.
   do i = 1, spin
      do j = 1, numKPoints
         call h5acreate_f (eigenVectorsPSCF_did(1,j,i),"status",&
               & H5T_NATIVE_INTEGER,attribIntPSCF_dsid,&
               & eigenVectorsPSCF_aid(j,i),hdferr)
         if (hdferr /= 0) stop 'Failed to create eigenVectorsPSCF_aid. SCF'
      enddo
   enddo

   ! Init eigenvector tracking attributes to uncomputed (status=0) state.
   do i = 1, spin
      do j = 1, numKPoints
         call h5awrite_f (eigenVectorsPSCF_aid(j,i),H5T_NATIVE_INTEGER,0,&
               & attribIntDimsPSCF,hdferr)
         if (hdferr /= 0) stop 'Failed to init eigenVectorsPSCF_aid. SCF'
      enddo
   enddo

end subroutine initPSCFEigVecHDF5 


! Unlike initPSCFEigVecHDF5 above, accessing an existing file only
!   opens datasets and attributes that were already created, so this
!   routine has no need for the integer attribute dataspace handles
!   that the init routine uses to create them.
subroutine accessPSCFEigVecHDF5 (pscf_fid,numStates)

   ! Import any necessary definition modules.
   use HDF5
   use O_Kinds

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_AtomicSites, only: valeDim
   use O_Potential, only: spin

   ! Make sure that no variables are implicitly declared.
   implicit none

   ! Define the passed parameters.
   integer(hid_t) :: pscf_fid
   integer, intent(in) :: numStates

   ! Define local variables.
   integer :: i,j
   integer :: hdferr
   logical :: allOpened ! True when the group and every dataset were opened.

   ! Initialize data structure dimensions.
   valeStatesPSCF(1)    = valeDim
   valeStatesPSCF(2)    = numStates

   ! Check that the chunk size is not too large (the assumption here is that
   !   the number being stored are 8 byte reals and that we should not go over
   !   2 billion bytes. Note that if x*y = >250M and we want a*b = 250M then
   !   the additional requirement x/y = a/b leads to b = sqrt(250M/>250M)*y.
   !   Thus a = 250M/b.
   if (valeStatesPSCF(1) * valeStatesPSCF(2) > 250000000) then
      valeStatesPSCFChunk(2) = int(sqrt(real(250000000,double) / &
            & real(valeStatesPSCF(1) * valeStatesPSCF(2),double)) * &
            & valeStatesPSCF(2))
      valeStatesPSCFChunk(1) = int(250000000 / valeStatesPSCFChunk(2))
   else
      valeStatesPSCFChunk(1) = valeStatesPSCF(1)
      valeStatesPSCFChunk(2) = valeStatesPSCF(2)
   endif

   ! Open the eigenVectors group in the pscf_fid, allocate space to hold the
   !   IDs of its datasets, and open every one of them. The routine that does
   !   so is shared with the second set of handles (see the module data) so
   !   that the names of the group and of the datasets are spelled once.
   call openEigVecDatasets (pscf_fid,eigenVectorsPSCF_gid,&
         & eigenVectorsPSCF_did,allOpened)
   if (.not. allOpened) stop 'Failed to open eigenVectorsPSCF datasets PSCF'

   ! Obtain the property list for the energy eigen vectors.
   call h5dget_create_plist_f(eigenVectorsPSCF_did(1,1,1),valeStatesPSCF_plid,&
         & hdferr)
   if (hdferr /= 0) stop 'Failed to obtain valeStatesPSCF property list PSCF'

   ! Obtain the dataspace for the energy eigen vectors.
   call h5dget_space_f(eigenVectorsPSCF_did(1,1,1),valeStatesPSCF_dsid,hdferr)
   if (hdferr /= 0) stop 'Failed to obtain valeStatesPSCF dataspace PSCF'

   ! Allocate space to hold the attributes for tracking completion.
   allocate (eigenVectorsPSCF_aid(numKPoints,spin))

   ! Open the eigenvector tracking attributes.
   do i = 1, spin
      do j = 1, numKPoints
         call h5aopen_f (eigenVectorsPSCF_did(1,j,i),"status",&
               & eigenVectorsPSCF_aid(j,i),hdferr)
         if (hdferr /= 0) stop 'Failed to open eigenVectorsPSCF_aid PSCF'
      enddo
   enddo

end subroutine accessPSCFEigVecHDF5


subroutine closePSCFEigVecHDF5

   ! Import any necessary definition modules.
   use HDF5

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_Potential, only: spin

   ! Make sure that no variables are implicitly declared.
   implicit none

   ! Declare local loop variables and error control.
   integer :: i,j
   integer :: hdferr

   ! Close the eigenvector dataspace.
   call h5sclose_f (valeStatesPSCF_dsid,hdferr)
   if (hdferr /= 0) stop 'Failed to close valeStatesPSCF_dsid PSCF'

   ! Close the eigenvector datasets next.
   do i = 1, spin
      do j = 1, numKPoints
#ifndef GAMMA
         call h5dclose_f (eigenVectorsPSCF_did(1,j,i),hdferr)
         if (hdferr /= 0) stop 'Failed to close eigenVectorsPSCF_did real PSCF'
         call h5dclose_f (eigenVectorsPSCF_did(2,j,i),hdferr)
         if (hdferr /= 0) stop &
               & 'Failed to close eigenVectorsPSCF_did imaginary PSCF'
#else
         call h5dclose_f (eigenVectorsPSCF_did(1,j,i),hdferr)
         if (hdferr /= 0) stop 'Failed to close eigenVectorsPSCF_did real PSCF'
#endif
      enddo
   enddo

   ! Attributes are closed when the data is written.

   ! Close the eigenvector property list.
   call h5pclose_f (valeStatesPSCF_plid,hdferr)
   if (hdferr /= 0) stop 'Failed to close valeStatesPSCF_plid PSCF'

   ! Close the eigenvector group.
   call h5gclose_f (eigenVectorsPSCF_gid,hdferr)

   ! Deallocate unnecessary array.
   deallocate (eigenVectorsPSCF_did)

end subroutine closePSCFEigVecHDF5


! Open the group "eigenVectors" under the given k-point group of a post-SCF
!   file, and open every eigenvector dataset in it: one for each k-point and
!   spin, in two parts (real and imaginary) for the general engine and in one
!   part for the Gamma engine.
!
! This is the one routine that spells the name of the group and the names of
!   the datasets for a file that already exists. It serves both sets of
!   handles of this module: the set of the file that this call of the program
!   computes (accessPSCFEigVecHDF5), and the set of the ground state's file
!   that a near-edge calculation reads its initial states from
!   (accessGroundPACSEigVecHDF5). The caller passes the variables of the set
!   it wants filled.
!
! The routine does not stop when something is missing. It asks the file
!   whether each object exists before opening it and reports the outcome in
!   allOpened, because the two callers have different things to say: for the
!   program's own file a missing dataset is an internal fault, and for the
!   ground state's file it means that the file was made with other k-points,
!   which the user can correct.
subroutine openEigVecDatasets (parent_gid,eigVec_gid,eigVec_did,allOpened)

   ! Import any necessary definition modules.
   use HDF5

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_Potential, only: spin

   ! Make sure that no variables are implicitly declared.
   implicit none

   ! Define the passed parameters.
   integer(hid_t), intent(in) :: parent_gid ! The k-point group of the file.
   integer(hid_t), intent(out) :: eigVec_gid ! The "eigenVectors" group.
   integer(hid_t), allocatable, dimension (:,:,:), intent(out) :: eigVec_did
         ! Dataset IDs. (Index1=real,imag; Index2=1..kpoints; Index3=1..spin)
   logical, intent(out) :: allOpened ! False if any object was not found.

   ! Define local variables.
   integer :: i,j
   integer :: partIndex ! 1 = real part, 2 = imaginary part.
   integer :: numParts  ! 2 for the general engine, 1 for the Gamma engine.
   integer :: hdferr
   logical :: objectExists
   character*30 :: currentName
   character*4, dimension (2) :: partName

   ! Assume failure until every object has been opened.
   allOpened = .false.

   ! The general engine stores complex wave functions as two real datasets.
#ifndef GAMMA
   numParts = 2
#else
   numParts = 1
#endif
   partName(1) = "real"
   partName(2) = "imag"

   ! Open the eigenVectors group.
   call h5lexists_f (parent_gid,"eigenVectors",objectExists,hdferr)
   if ((hdferr /= 0) .or. (.not. objectExists)) return
   call h5gopen_f (parent_gid,"eigenVectors",eigVec_gid,hdferr)
   if (hdferr /= 0) return

   ! Allocate space to hold IDs for the datasets in the eigenvectors group.
   allocate (eigVec_did(numParts,numKPoints,spin))

   ! Open the datasets for the eigenvectors. The name is the k-point number
   !   and then the spin, each as seven digits. The general engine puts the
   !   name of the part in front; the Gamma engine has one part and no prefix.
   do i = 1, spin
      do j = 1, numKPoints
         do partIndex = 1, numParts
#ifndef GAMMA
            write (currentName,fmt="(a4,i7.7,i7.7)") partName(partIndex),j,i
#else
            write (currentName,fmt="(i7.7,i7.7)") j,i
#endif
            currentName = trim (currentName)
            call h5lexists_f (eigVec_gid,currentName,objectExists,hdferr)
            if ((hdferr /= 0) .or. (.not. objectExists)) return
            call h5dopen_f (eigVec_gid,currentName,eigVec_did(partIndex,j,i),&
                  & hdferr)
            if (hdferr /= 0) return
         enddo
      enddo
   enddo

   ! Everything was found and opened.
   allOpened = .true.

end subroutine openEigVecDatasets


! Open the eigenvector datasets of the ground state's post-SCF file for a
!   near-edge (PACS) calculation, through the second set of handles of this
!   module, and check that they can stand in for the initial states of this
!   run (DESIGN 49.5). Three things are checked, and each failure stops the
!   run with a message that says what is wrong:
!!   1. a dataset exists for every k-point and spin of this run;
!!   2. every one of them is marked finished (attribute "status" is 1);
!!   3. the datasets have the dimensions (valeDim, numStates) of this run.
!   The third check is what allows the read routine to use the dimensions
!   stored for the first set (valeStatesPSCF) on this file too.
!
! Nothing is created and nothing is written: the file was opened read only.
subroutine accessGroundPACSEigVecHDF5 (parent_gid,numStates,fileName)

   ! Import any necessary definition modules.
   use HDF5

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_AtomicSites, only: valeDim
   use O_Potential, only: spin

   ! Make sure that no variables are implicitly declared.
   implicit none

   ! Define the passed parameters.
   integer(hid_t), intent(in) :: parent_gid ! K-point group, ground file.
   integer, intent(in) :: numStates
   character(len=*), intent(in) :: fileName ! For the messages only.

   ! Define local variables.
   integer :: i,j
   integer :: hdferr
   integer :: finishedStatus ! Value of the "status" attribute: 1 = finished.
   integer(hid_t) :: status_aid ! The "status" attribute of one dataset.
   integer(hid_t) :: extent_dsid ! The dataspace of the first dataset.
   integer(hsize_t), dimension (1) :: statusDims
   integer(hsize_t), dimension (2) :: groundDims, groundMaxDims
   logical :: allOpened

   ! Open the group and every dataset.
   call openEigVecDatasets (parent_gid,groundPACSEigVecPSCF_gid,&
         & groundPACSEigVecPSCF_did,allOpened)
   if (.not. allOpened) then
      write (20,*) trim(fileName),' holds no wave functions for the'
      write (20,*) 'post-SCF k-points of this run.'
      call flush (20)
      stop 'accessGroundPACSEigVecHDF5: ground state k-points not found'
   endif

   ! Every k-point must be finished. The attribute sits on the real part.
   statusDims(1) = 1
   do i = 1, spin
      do j = 1, numKPoints
         finishedStatus = 0
         call h5aopen_f (groundPACSEigVecPSCF_did(1,j,i),"status",&
               & status_aid,hdferr)
         if (hdferr /= 0) stop 'Failed to open ground PACS status attribute'
         call h5aread_f (status_aid,H5T_NATIVE_INTEGER,finishedStatus,&
               & statusDims,hdferr)
         if (hdferr /= 0) stop 'Failed to read ground PACS status attribute'
         call h5aclose_f (status_aid,hdferr)
         if (hdferr /= 0) stop 'Failed to close ground PACS status attribute'
         if (finishedStatus /= 1) then
            write (20,*) trim(fileName),': the wave functions of k-point ',&
                  & j,', spin ',i,' are not finished.'
            call flush (20)
            stop 'accessGroundPACSEigVecHDF5: ground state not finished'
         endif
      enddo
   enddo

   ! The matrices must have the dimensions of this run. The HDF5 routine
   !   returns the rank in hdferr on success and a negative number on failure.
   call h5dget_space_f (groundPACSEigVecPSCF_did(1,1,1),extent_dsid,hdferr)
   if (hdferr /= 0) stop 'Failed to obtain ground PACS eigenvector dataspace'
   call h5sget_simple_extent_dims_f (extent_dsid,groundDims,groundMaxDims,&
         & hdferr)
   if (hdferr < 0) stop 'Failed to obtain ground PACS eigenvector dimensions'
   call h5sclose_f (extent_dsid,hdferr)
   if (hdferr /= 0) stop 'Failed to close ground PACS eigenvector dataspace'
   if ((groundDims(1) /= valeDim) .or. (groundDims(2) /= numStates)) then
      write (20,*) trim(fileName),' was made with a different basis or'
      write (20,*) 'number of states: ',groundDims(1),groundDims(2),&
            & ' against ',valeDim,numStates
      call flush (20)
      stop 'accessGroundPACSEigVecHDF5: ground state dimensions differ'
   endif

end subroutine accessGroundPACSEigVecHDF5


! Close the eigenvector datasets and the group of the ground state's post-SCF
!   file that accessGroundPACSEigVecHDF5 opened.
subroutine closeGroundPACSEigVecHDF5

   ! Import any necessary definition modules.
   use HDF5

   ! Make sure that no variables are implicitly declared.
   implicit none

   ! Declare local loop variables and error control.
   integer :: i,j,partIndex
   integer :: hdferr

   ! Close every dataset, whatever the number of parts, k-points and spins.
   do i = 1, size(groundPACSEigVecPSCF_did,3)
      do j = 1, size(groundPACSEigVecPSCF_did,2)
         do partIndex = 1, size(groundPACSEigVecPSCF_did,1)
            call h5dclose_f (groundPACSEigVecPSCF_did(partIndex,j,i),hdferr)
            if (hdferr /= 0) stop 'Failed to close groundPACSEigVecPSCF_did'
         enddo
      enddo
   enddo
   deallocate (groundPACSEigVecPSCF_did)

   ! Close the eigenvector group.
   call h5gclose_f (groundPACSEigVecPSCF_gid,hdferr)
   if (hdferr /= 0) stop 'Failed to close groundPACSEigVecPSCF_gid'

end subroutine closeGroundPACSEigVecHDF5

end module O_PSCFEigVecHDF5
