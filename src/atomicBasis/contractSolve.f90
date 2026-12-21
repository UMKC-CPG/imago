!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! The blocks of the atom's equation and their solution (PSEUDOCODE 51.8).
!
! The program solves one of four problems, chosen by the input value
!   EQUATION (DESIGN 25.2):
!
!   schroedinger   The non-relativistic equation. One block for each l, of
!                  size N (the number of Gaussians that l uses):
!
!!                    (T + V) A = E S A
!
!   dirac          The Dirac equation. One block for each (l, j), of size
!                  2N, with coefficients A for the large component and B
!                  for the small component:
!
!!                    | V        T            | |A|       | S   0        | |A|
!!                    |                       | | |  =  E |              | | |
!!                    | T    W/(4c^2) - T     | |B|       | 0   T/(2c^2) | |B|
!
!                  E is measured from the rest energy of the electron, so a
!                  bound orbital has a small negative E, as in the
!                  Schroedinger equation.
!
!   scalar         The same 2N problem, once for each l, with W replaced
!                  by its average over the two j of that l, each weighted
!                  by the number of states it holds. The average removes
!                  the part of W that depends on the direction of the spin
!                  relative to the orbital motion and keeps the rest; in
!                  the literature this is the spin-free Dirac equation. It
!                  gives one shape for each (n, l).
!
!   dirac_high_j   The Dirac problem for the j = l + 1/2 block of each l
!                  only.
!
! As the speed of light c grows, the second row of the 2N problem forces
!   B = A and the first row becomes the Schroedinger problem.
!
! WHICH SOLUTIONS ARE KEPT. A problem of size 2N has 2N solutions. N of
!   them have energies near -2c^2 (about -37558 Hartree): they belong to
!   the negative-energy branch of the Dirac equation and are not electron
!   states. The other N are the wanted ones. The energies come back
!   sorted, lowest first, so the wanted solutions are the UPPER N. The
!   program checks that exactly N energies lie below -c^2 and stops if
!   not: that count is the direct sign that the small-component functions
!   have done their work.
module O_ContractSolve

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: solveAllBlocks

contains


! Solve every block the chosen equation calls for, and store the lowest
!   numTotalOrbitals(l) solutions of each as finished solution records.
subroutine solveAllBlocks

   ! Import the necessary modules.
   use O_Kinds
   use O_AtomicLabels, only: kappaList, numStatesOfKappa
   use O_ContractData
   use O_ContractMatrices, only: blockMatrices
   use O_ContractResults, only: finishSolution

   implicit none

   ! Define local variables.
   integer :: orbitalAngMom ! l, 0 to 3.
   integer :: angMomIndex   ! l + 1, the index into the input arrays.
   integer :: numGaussians  ! N of the current l.
   integer :: gaussian, blockPosition
   integer :: numKappa      ! How many kappa the current l has.
   integer, dimension (2) :: kappaValues
   integer :: kappaIndex, kappa
   integer :: numBlocks     ! How many blocks are solved for the current l.
   integer :: nextSolution  ! Where the next record is stored.
   real (kind=double) :: stateWeight

   ! The exponents the current l uses, and the matrices of its block.
   real (kind=double), allocatable, dimension (:) :: blockAlphas, norm
   real (kind=double), allocatable, dimension (:,:) :: overlap, kinetic, &
         & potential, smallPotential, largeRadius, smallRadius

   ! Sums over the two kappa of one l, for the "scalar" equation.
   real (kind=double), allocatable, dimension (:,:) :: averagedSmallPot, &
         & averagedSmallRadius

   ! Count the records that will be stored, so that the array can be
   !   allocated once: numTotalOrbitals(l) from every block that is solved.
   numSolutions = 0
   do orbitalAngMom = 0, 3
      angMomIndex = orbitalAngMom + 1
      if ((trim(equation) == equationDirac) .and. (orbitalAngMom > 0)) then
         numBlocks = 2
      else
         numBlocks = 1
      endif
      numSolutions = numSolutions + numBlocks * numTotalOrbitals(angMomIndex)
   enddo
   allocate (solutions(numSolutions))
   nextSolution = 1

   do orbitalAngMom = 0, 3

      angMomIndex = orbitalAngMom + 1
      if (numTotalOrbitals(angMomIndex) == 0) cycle

      ! Gather the exponents this l uses, in increasing order.
      numGaussians = numBasisGaussians(angMomIndex)
      allocate (blockAlphas(numGaussians))
      allocate (norm(numGaussians))
      allocate (overlap(numGaussians,numGaussians))
      allocate (kinetic(numGaussians,numGaussians))
      allocate (potential(numGaussians,numGaussians))
      allocate (smallPotential(numGaussians,numGaussians))
      allocate (largeRadius(numGaussians,numGaussians))
      allocate (smallRadius(numGaussians,numGaussians))
      blockPosition = 0
      do gaussian = 1, maxNumBasisGaussians
         if (selectGaussians(gaussian,angMomIndex) == 1) then
            blockPosition = blockPosition + 1
            blockAlphas(blockPosition) = basisAlphas(gaussian)
         endif
      enddo

      call kappaList (orbitalAngMom, numKappa, kappaValues)

      if (trim(equation) == equationSchroedinger) then

         ! The Schroedinger equation has no j. The matrices S, T, V do not
         !   depend on kappa, so either value serves to build them.
         kappa = -(orbitalAngMom + 1)
         call blockMatrices (orbitalAngMom, kappa, numGaussians, &
               & blockAlphas, norm, overlap, kinetic, potential, &
               & smallPotential, largeRadius, smallRadius)
         call solveOneBlock (.false., 0)

      elseif (trim(equation) == equationScalar) then

         ! Average W and RS over the kappa of this l, each weighted by the
         !   share of the states of the orbital that it holds: l/(2l+1)
         !   for j = l - 1/2 and (l+1)/(2l+1) for j = l + 1/2. For l = 0
         !   there is one kappa and the average is that one matrix.
         allocate (averagedSmallPot(numGaussians,numGaussians))
         allocate (averagedSmallRadius(numGaussians,numGaussians))
         averagedSmallPot(:,:) = 0.0_double
         averagedSmallRadius(:,:) = 0.0_double
         do kappaIndex = 1, numKappa
            kappa = kappaValues(kappaIndex)
            call blockMatrices (orbitalAngMom, kappa, numGaussians, &
                  & blockAlphas, norm, overlap, kinetic, potential, &
                  & smallPotential, largeRadius, smallRadius)
            stateWeight = real(numStatesOfKappa(kappa),double) / &
                  & real(2 * (2*orbitalAngMom + 1),double)
            averagedSmallPot(:,:) = averagedSmallPot(:,:) + &
                  & stateWeight * smallPotential(:,:)
            averagedSmallRadius(:,:) = averagedSmallRadius(:,:) + &
                  & stateWeight * smallRadius(:,:)
         enddo
         smallPotential(:,:) = averagedSmallPot(:,:)
         smallRadius(:,:) = averagedSmallRadius(:,:)
         deallocate (averagedSmallPot)
         deallocate (averagedSmallRadius)
         call solveOneBlock (.true., 0)

      elseif (trim(equation) == equationDirac) then

         ! One block for each j, the lower j first.
         do kappaIndex = 1, numKappa
            kappa = kappaValues(kappaIndex)
            call blockMatrices (orbitalAngMom, kappa, numGaussians, &
                  & blockAlphas, norm, overlap, kinetic, potential, &
                  & smallPotential, largeRadius, smallRadius)
            call solveOneBlock (.true., kappa)
         enddo

      else

         ! "dirac_high_j": the j = l + 1/2 block alone.
         kappa = -(orbitalAngMom + 1)
         call blockMatrices (orbitalAngMom, kappa, numGaussians, &
               & blockAlphas, norm, overlap, kinetic, potential, &
               & smallPotential, largeRadius, smallRadius)
         call solveOneBlock (.true., kappa)

      endif

      deallocate (blockAlphas)
      deallocate (norm)
      deallocate (overlap)
      deallocate (kinetic)
      deallocate (potential)
      deallocate (smallPotential)
      deallocate (largeRadius)
      deallocate (smallRadius)
   enddo

contains


! Solve the block whose matrices are in the host's arrays, write its
!   energies to the log, and store its lowest numTotalOrbitals(l) kept
!   solutions as finished records.
!
! Inputs:
!   isRelativistic  .true. for the 2N problem, .false. for Schroedinger.
!   kappaLabel      The kappa recorded with each solution: the kappa of
!                   the block for the Dirac equation, zero otherwise.
subroutine solveOneBlock (isRelativistic, kappaLabel)

   implicit none

   ! Define the passed parameters.
   logical, intent (in) :: isRelativistic
   integer, intent (in) :: kappaLabel

   ! Define local variables.
   integer :: problemSize  ! N or 2N.
   integer :: firstKept    ! Index of the lowest wanted solution.
   integer :: numNegative  ! Solutions on the negative-energy branch.
   integer :: orbitalIndex
   integer :: solutionColumn
   integer :: info
   integer :: workSize
   real (kind=double) :: lightSpeedSquared
   real (kind=double), dimension (1) :: workQuery
   real (kind=double), allocatable, dimension (:) :: work
   real (kind=double), allocatable, dimension (:) :: energies
   real (kind=double), allocatable, dimension (:,:) :: leftMatrix
   real (kind=double), allocatable, dimension (:,:) :: rightMatrix
   real (kind=double), dimension (numGaussians) :: largePart, smallPart
   character (len=160) :: message

   ! The LAPACK routine for a symmetric problem  H x = E G x  with G
   !   positive definite. On return the columns of the first matrix hold
   !   the solutions x, scaled so that x^T G x = 1, and the energies are
   !   in increasing order.
   interface
      subroutine dsygv (ITYPE,JOBZ,UPLO,N,A,LDA,B,LDB,W,WORK,LWORK,INFO)
         use O_Kinds
         integer     :: ITYPE
         character*1 :: JOBZ
         character*1 :: UPLO
         integer     :: N
         integer     :: LDA
         integer     :: LDB
         integer     :: LWORK
         real        (kind=double), dimension (LDA,N) :: A
         real        (kind=double), dimension (LDB,N) :: B
         real        (kind=double), dimension (N) :: W
         real        (kind=double), dimension (*) :: WORK
         integer     :: INFO
      end subroutine dsygv
   end interface

   lightSpeedSquared = lightSpeed * lightSpeed

   ! Assemble the two matrices of the problem.
   if (isRelativistic) then
      problemSize = 2 * numGaussians
   else
      problemSize = numGaussians
   endif
   allocate (leftMatrix(problemSize,problemSize))
   allocate (rightMatrix(problemSize,problemSize))
   allocate (energies(problemSize))
   leftMatrix(:,:) = 0.0_double
   rightMatrix(:,:) = 0.0_double

   if (isRelativistic) then

      ! Rows and columns 1..N belong to the large component, N+1..2N to
      !   the small component.
      leftMatrix(1:numGaussians,1:numGaussians) = potential(:,:)
      leftMatrix(1:numGaussians,numGaussians+1:problemSize) = kinetic(:,:)
      leftMatrix(numGaussians+1:problemSize,1:numGaussians) = kinetic(:,:)
      leftMatrix(numGaussians+1:problemSize,numGaussians+1:problemSize) = &
            & smallPotential(:,:) / (4.0_double * lightSpeedSquared) - &
            & kinetic(:,:)

      rightMatrix(1:numGaussians,1:numGaussians) = overlap(:,:)
      rightMatrix(numGaussians+1:problemSize,numGaussians+1:problemSize) = &
            & kinetic(:,:) / (2.0_double * lightSpeedSquared)

   else
      leftMatrix(:,:) = kinetic(:,:) + potential(:,:)
      rightMatrix(:,:) = overlap(:,:)
   endif

   ! Ask LAPACK how much work space it wants, then solve.
   call dsygv (1, 'V', 'U', problemSize, leftMatrix, problemSize, &
         & rightMatrix, problemSize, energies, workQuery, -1, info)
   workSize = max(1, int(workQuery(1)))
   allocate (work(workSize))
   call dsygv (1, 'V', 'U', problemSize, leftMatrix, problemSize, &
         & rightMatrix, problemSize, energies, work, workSize, info)
   deallocate (work)
   if (info /= 0) then
      write (message,fmt="(a,i2,a,i3,a,i6)") &
            & "the eigenvalue routine failed for l = ",orbitalAngMom, &
            & ", kappa = ",kappaLabel,", with code ",info
      call abortRun (message)
   endif

   ! Find the wanted solutions. In the relativistic problem the first N
   !   are on the negative-energy branch; check that it is exactly N.
   if (isRelativistic) then
      numNegative = count(energies(:) < -lightSpeedSquared)
      if (numNegative /= numGaussians) then
         write (message,fmt="(a,i2,a,i3,a,i4,a,i4,a)") &
               & "the solve for l = ",orbitalAngMom,", kappa = ", &
               & kappaLabel," gave ",numNegative, &
               & " negative-energy solutions where ",numGaussians, &
               & " were expected"
         call abortRun (message)
      endif
      firstKept = numGaussians + 1
   else
      numNegative = 0
      firstKept = 1
   endif

   ! Report the block in the log.
   write (logUnit,fmt="(a,i2,a,i3,a,i4,a,i4)") "Block l = ",orbitalAngMom, &
         & "  kappa = ",kappaLabel,"  Gaussians = ",numGaussians, &
         & "  negative-energy solutions = ",numNegative
   write (logUnit,fmt="(a)") "  Energies of the kept solutions (Hartree):"
   write (logUnit,fmt="(4es20.11)") &
         & energies(firstKept:firstKept+numTotalOrbitals(angMomIndex)-1)

   ! Store the lowest numTotalOrbitals(l) wanted solutions.
   do orbitalIndex = 1, numTotalOrbitals(angMomIndex)
      solutionColumn = firstKept + orbitalIndex - 1
      largePart(:) = leftMatrix(1:numGaussians,solutionColumn)
      if (isRelativistic) then
         smallPart(:) = leftMatrix(numGaussians+1:problemSize,solutionColumn)
      else
         smallPart(:) = 0.0_double
      endif
      call finishSolution (orbitalAngMom, kappaLabel, orbitalIndex, &
            & energies(solutionColumn), numGaussians, largePart, &
            & smallPart, norm, overlap, kinetic, largeRadius, smallRadius, &
            & solutions(nextSolution))
      nextSolution = nextSolution + 1
   enddo

   deallocate (leftMatrix)
   deallocate (rightMatrix)
   deallocate (energies)

end subroutine solveOneBlock


end subroutine solveAllBlocks


end module O_ContractSolve
