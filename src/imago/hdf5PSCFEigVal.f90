!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

module O_PSCFEigValHDF5

   ! Use the HDF5 module (for hsize_t and hid_t).
   use HDF5

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access
   public

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! Declare arrays that hold the dimensions of the eigenvalue dataset.
   integer(hsize_t), dimension (1) :: states

   ! Declare the eigenvalue subgroup of the pscf_fid.
   integer(hid_t) :: eigenValuesPSCF_gid

   ! Declare the eigenvalue dataspace.
   integer(hid_t) :: statesPSCF_dsid

   ! Declare the property list for the eigenvalue data space.
   integer(hid_t) :: statesPSCF_plid

   ! Declare the eigenvalue dataset array.  The number of datasets will depend
   !   on the number of kpoints and so it will vary.  Those datasets will be
   !   given ID numbers dynamically.  (Index1=1..kpoints; Index2=1..spin)
   integer(hid_t), allocatable, dimension (:,:)   :: eigenValuesPSCF_did

   ! No status attributes are used for the eigenvalues. If the eigenvectors
   !   are completed, then it is assumed that the eigenvalues are also
   !   complete.

   ! A second set of handles, for the ground state's post-SCF file in a
   !   near-edge (PACS) calculation, which takes the energies of its initial
   !   states from that file (DESIGN 49.5). It is opened read only by that
   !   job and by no other; an ordinary ground-state run reaches its own
   !   file through the first set above. See the longer note beside the
   !   matching handles in O_PSCFEigVecHDF5.
   integer(hid_t) :: groundPACSEigValPSCF_gid
   integer(hid_t), allocatable, dimension (:,:) :: groundPACSEigValPSCF_did

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains

subroutine initPSCFEigValHDF5 (pscf_fid,numStates)

   ! Import any necessary definition modules.
   use HDF5

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_Potential, only: spin

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   integer(hid_t) :: pscf_fid
   integer, intent(in) :: numStates

   ! Define local variables.
   integer :: i,j
   integer :: hdferr
   character*30 :: currentName

   ! Initialize data structure dimensions.
   states(1) = numStates

   ! Create the eigenValues group in the pscf_fid.
   call h5gcreate_f (pscf_fid,"eigenValues",eigenValuesPSCF_gid,hdferr)

   ! Create the dataspace that will be used for the energy eigen values.
   call h5screate_simple_f(1,states,statesPSCF_dsid,hdferr)

   ! Create the property list first.  Then set the properties one at a time.
   call h5pcreate_f(H5P_DATASET_CREATE_F,statesPSCF_plid,hdferr)
   call h5pset_layout_f(statesPSCF_plid,H5D_CHUNKED_F,hdferr)
   call h5pset_chunk_f(statesPSCF_plid,1,states,hdferr)
!   call h5pset_shuffle_f(statesPSCF_plid,hdferr)
   call h5pset_deflate_f   (statesPSCF_plid,1,hdferr)

   ! Allocate space to hold the IDs for the datasets in the eigenvalues group.
   allocate (eigenValuesPSCF_did(numKPoints,spin))

   ! Create the datasets for the eigen values.
   do i = 1, spin
      do j = 1, numKPoints
         write (currentName,fmt="(i7.7,i7.7)") j,i
         currentName = trim (currentName)
         call h5dcreate_f(eigenValuesPSCF_gid,currentName,H5T_NATIVE_DOUBLE,&
               & statesPSCF_dsid,eigenValuesPSCF_did(j,i),hdferr,&
               & statesPSCF_plid)
      enddo
   enddo

end subroutine initPSCFEigValHDF5


subroutine accessPSCFEigValHDF5 (pscf_fid, numStates)

   ! Import any necessary definition modules.
   use HDF5

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_Potential, only: spin

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   integer(hid_t) :: pscf_fid
   integer, intent(in) :: numStates

   ! Define local variables.
   integer :: hdferr
   logical :: allOpened ! True when the group and every dataset were opened.

   ! Initialize data structure dimensions.
   states(1) = numStates

   ! Open the eigenValues group in the pscf_fid, allocate space to hold the
   !   IDs of its datasets, and open every one of them. The routine that does
   !   so is shared with the second set of handles (see the module data) so
   !   that the names of the group and of the datasets are spelled once.
   call openEigValDatasets (pscf_fid,eigenValuesPSCF_gid,&
         & eigenValuesPSCF_did,allOpened)
   if (.not. allOpened) stop 'Failed to open eigenValues datasets PSCF'

   ! Checkpointing attributes are only used for the eigen vectors.

   ! Obtain the property list for the eigenvalues.
   call h5dget_create_plist_f(eigenValuesPSCF_did(1,1),statesPSCF_plid,hdferr)
   if (hdferr /= 0) stop 'Failed to obtain eigenvalues property list PSCF'

   ! Obtain the dataspace for the eigenvalues.
   call h5dget_space_f(eigenValuesPSCF_did(1,1),statesPSCF_dsid,hdferr)
   if (hdferr /= 0) stop 'Failed to obtain eigenvalues dataspace PSCF'

end subroutine accessPSCFEigValHDF5


subroutine closePSCFEigValHDF5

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

   ! Close the eigenvalue dataspace.
   call h5sclose_f (statesPSCF_dsid,hdferr)
   if (hdferr /= 0) stop 'Failed to close statesPSCF_dsid PSCF'

   ! Close the eigenvalue datasets next.
   do i = 1, spin
      do j = 1, numKPoints
         call h5dclose_f (eigenValuesPSCF_did(j,i),hdferr)
         if (hdferr /= 0) stop 'Failed to close eigenValuesPSCF_did PSCF'
      enddo
   enddo

   ! Dellocate space used to hold IDs for datasets in the eigenvalues group.
   deallocate (eigenValuesPSCF_did)

   ! Close the eigenvalue property list.
   call h5pclose_f (statesPSCF_plid,hdferr)
   if (hdferr /= 0) stop 'Failed to close statesPSCF_plid PSCF'

   ! Close the eigenvalues group.
   call h5gclose_f (eigenValuesPSCF_gid,hdferr)
   if (hdferr /= 0) stop 'Failed to close eigen values gid PSCF'

end subroutine closePSCFEigValHDF5


! Open the group "eigenValues" under the given k-point group of a post-SCF
!   file, and open every eigenvalue dataset in it: one for each k-point and
!   spin.
!
! This is the one routine that spells the name of the group and the names of
!   the datasets for a file that already exists. It serves both sets of
!   handles of this module: the set of the file that this call of the program
!   computes (accessPSCFEigValHDF5), and the set of the ground state's file
!   that a near-edge calculation reads the energies of its initial states
!   from (accessGroundPACSEigValHDF5). The caller passes the variables of the
!   set it wants filled.
!
! The routine does not stop when something is missing. It asks the file
!   whether each object exists before opening it and reports the outcome in
!   allOpened, and each caller says what that means for its own file.
subroutine openEigValDatasets (parent_gid,eigVal_gid,eigVal_did,allOpened)

   ! Import any necessary definition modules.
   use HDF5

   ! Import necessary object modules.
   use O_KPoints, only: numKPoints
   use O_Potential, only: spin

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   integer(hid_t), intent(in) :: parent_gid ! The k-point group of the file.
   integer(hid_t), intent(out) :: eigVal_gid ! The "eigenValues" group.
   integer(hid_t), allocatable, dimension (:,:), intent(out) :: eigVal_did
         ! Dataset IDs. (Index1=1..kpoints; Index2=1..spin)
   logical, intent(out) :: allOpened ! False if any object was not found.

   ! Define local variables.
   integer :: i,j
   integer :: hdferr
   logical :: objectExists
   character*30 :: currentName

   ! Assume failure until every object has been opened.
   allOpened = .false.

   ! Open the eigenValues group.
   call h5lexists_f (parent_gid,"eigenValues",objectExists,hdferr)
   if ((hdferr /= 0) .or. (.not. objectExists)) return
   call h5gopen_f (parent_gid,"eigenValues",eigVal_gid,hdferr)
   if (hdferr /= 0) return

   ! Allocate space to hold the IDs for the datasets in the eigenvalues group.
   allocate (eigVal_did(numKPoints,spin))

   ! Open the datasets for the eigenvalues. The name is the k-point number
   !   and then the spin, each as seven digits.
   do i = 1, spin
      do j = 1, numKPoints
         write (currentName,fmt="(i7.7,i7.7)") j,i
         currentName = trim (currentName)
         call h5lexists_f (eigVal_gid,currentName,objectExists,hdferr)
         if ((hdferr /= 0) .or. (.not. objectExists)) return
         call h5dopen_f (eigVal_gid,currentName,eigVal_did(j,i),hdferr)
         if (hdferr /= 0) return
      enddo
   enddo

   ! Everything was found and opened.
   allOpened = .true.

end subroutine openEigValDatasets


! Open the eigenvalue datasets of the ground state's post-SCF file for a
!   near-edge (PACS) calculation, through the second set of handles of this
!   module. A dataset must exist for every k-point and spin of this run, or
!   the run stops and says so. Nothing is created or written: the file was
!   opened read only.
subroutine accessGroundPACSEigValHDF5 (parent_gid,fileName)

   ! Import any necessary definition modules.
   use HDF5

   ! Make sure that there are not accidental variable declarations.
   implicit none

   ! Define the passed parameters.
   integer(hid_t), intent(in) :: parent_gid ! K-point group, ground file.
   character(len=*), intent(in) :: fileName ! For the message only.

   ! Define local variables.
   logical :: allOpened

   ! Open the group and every dataset.
   call openEigValDatasets (parent_gid,groundPACSEigValPSCF_gid,&
         & groundPACSEigValPSCF_did,allOpened)
   if (.not. allOpened) then
      write (20,*) trim(fileName),' holds no wave functions for the'
      write (20,*) 'post-SCF k-points of this run.'
      call flush (20)
      stop 'accessGroundPACSEigValHDF5: ground state k-points not found'
   endif

end subroutine accessGroundPACSEigValHDF5


! Close the eigenvalue datasets and the group of the ground state's post-SCF
!   file that accessGroundPACSEigValHDF5 opened.
subroutine closeGroundPACSEigValHDF5

   ! Import any necessary definition modules.
   use HDF5

   ! Make sure that no variables are implicitly declared.
   implicit none

   ! Declare local loop variables and error control.
   integer :: i,j
   integer :: hdferr

   ! Close every dataset, whatever the number of k-points and spins.
   do i = 1, size(groundPACSEigValPSCF_did,2)
      do j = 1, size(groundPACSEigValPSCF_did,1)
         call h5dclose_f (groundPACSEigValPSCF_did(j,i),hdferr)
         if (hdferr /= 0) stop 'Failed to close groundPACSEigValPSCF_did'
      enddo
   enddo
   deallocate (groundPACSEigValPSCF_did)

   ! Close the eigenvalues group.
   call h5gclose_f (groundPACSEigValPSCF_gid,hdferr)
   if (hdferr /= 0) stop 'Failed to close groundPACSEigValPSCF_gid'

end subroutine closeGroundPACSEigValHDF5

end module O_PSCFEigValHDF5
