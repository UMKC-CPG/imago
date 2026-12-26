!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

!****************************************************************************
!
! Exercise the module that mixes potentials in the self-consistent cycle,
!   O_SCFMixing (../scfMixing.F90).
!
! Inside the engine the mixing is one step of a long cycle, and what it is
!   given exists only there. The mixing itself, however, needs nothing but
!   lists of numbers (see the head of ../scfMixing.F90 for the method and
!   for the words used). This program hands it lists of numbers read from
!   standard input, so that the method can be checked against known answers
!   with no crystal, no files and no self-consistent cycle. That this
!   program can be built from the precision kinds and the mixing module
!   alone is itself a check: the module depends on no physics.
!
! This program judges nothing. It prints what the module returned, and the
!   companion test (test_scf_mixing.py in src/tests) decides whether that
!   is right.
!
! INPUT, read list-directed from standard input: the number of blocks, then
!   the blocks. The first word of a block says what kind it is.
!
! Kind 1, "sequence": call mixPotential a number of times with exactly the
!   vectors given.
!
!!   sequence
!!   vectorLength  numChannels  numCalls
!!   mixingMethod  spinTreatment  feedbackLevel  relaxFactor
!!   metric                          vectorLength lines, one row on each
!!   then, for each call:
!!      iteration
!!      usedPot   of channel 1       one line
!!      outputPot of channel 1       one line
!!      usedPot   of channel 2       (and so on for every channel)
!!      outputPot of channel 2
!
!   OUTPUT: for each call and each channel, one line
!
!!   next  callNumber  channel  the vector that came back
!
! Kind 2, "linear": close the loop inside this program. The "output" of an
!   iteration is a linear function of what the iteration started from,
!   y = A x + b, standing in for everything the real cycle does between two
!   mixings. One channel.
!
!!   linear
!!   vectorLength  numIterations
!!   mixingMethod  spinTreatment  feedbackLevel  relaxFactor
!!   metric                          vectorLength lines
!!   A                               vectorLength lines
!!   b                               one line
!!   x to start from                 one line
!
!   OUTPUT: for each iteration, one line
!
!!   next  iteration  1  the vector that came back
!
!   which is also the x that the following iteration starts from.
!
! After a block of either of these two kinds one more line is printed:
!
!!   fallbacks  numFallBacks
!
!   the module's count of the times it gave up the use of two earlier
!   iterations for one (see determinantLimit in the module).
!
! Kind 3, "cleanup": call cleanUpSCFMixing, which makes the module forget
!   its history. Nothing follows the word and nothing is printed. Without
!   it, one block's history carries into the next block.
!
! Every number is written with seventeen significant figures, which is
!   enough to recover a double precision number exactly.
!
! The module writes a message to unit 20 (the engine's main output) before
!   it stops for a method or a treatment of spin it does not have. There is
!   no engine here, so this program opens unit 20 on a scratch file. The
!   same message goes to standard output, where the test reads it.
!
!****************************************************************************
program scfMixingTest

   ! Import the precision kinds and the module under test.
   use O_Kinds
   use O_SCFMixing, only: mixPotential, cleanUpSCFMixing, numFallBacks

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the variables of the program.
   character (len=20) :: blockKind ! First word of the current block.
   integer :: numBlocks      ! Number of blocks in the input.
   integer :: block          ! Loop index over the blocks.
   integer :: vectorLength   ! Number of terms in one vector.
   integer :: numChannels    ! Number of vectors mixed separately.
   integer :: numCalls       ! Number of calls (or iterations) in a block.
   integer :: callNumber     ! Loop index over them.
   integer :: channel        ! Loop index over the channels.
   integer :: row            ! Loop index over the rows of a matrix.
   integer :: iteration      ! Iteration number handed to the module.
   integer :: mixingMethod   ! Which method to ask for.
   integer :: spinTreatment  ! Which treatment of spin to ask for.
   integer :: feedbackLevel  ! How many earlier iterations may be used.
   real (kind=double) :: relaxFactor ! Fraction taken in simple mixing.
   real (kind=double), allocatable, dimension (:,:) :: metric
   real (kind=double), allocatable, dimension (:,:) :: linearMatrix ! A
   real (kind=double), allocatable, dimension (:)   :: linearShift  ! b
   real (kind=double), allocatable, dimension (:,:) :: usedPot
   real (kind=double), allocatable, dimension (:,:) :: outputPot
   real (kind=double), allocatable, dimension (:,:) :: nextPot

   ! Give the module's messages somewhere to go (see the note above).
   open (unit=20, status='scratch')

   read (*,*) numBlocks

   do block = 1, numBlocks

      read (*,*) blockKind

      if (trim(blockKind) == 'cleanup') then

         call cleanUpSCFMixing

      elseif (trim(blockKind) == 'sequence') then

         read (*,*) vectorLength, numChannels, numCalls
         read (*,*) mixingMethod, spinTreatment, feedbackLevel, relaxFactor

         allocate (metric    (vectorLength, vectorLength))
         allocate (usedPot   (vectorLength, numChannels))
         allocate (outputPot (vectorLength, numChannels))
         allocate (nextPot   (vectorLength, numChannels))

         do row = 1, vectorLength
            read (*,*) metric(row,:)
         enddo

         do callNumber = 1, numCalls
            read (*,*) iteration
            do channel = 1, numChannels
               read (*,*) usedPot(:,channel)
               read (*,*) outputPot(:,channel)
            enddo

            call mixPotential (usedPot, outputPot, metric, iteration, &
                  & mixingMethod, spinTreatment, feedbackLevel, &
                  & relaxFactor, nextPot)

            do channel = 1, numChannels
               call printVector (callNumber, channel, nextPot(:,channel))
            enddo
         enddo

         write (*,fmt="(a,1x,i0)") 'fallbacks', numFallBacks

         deallocate (metric, usedPot, outputPot, nextPot)

      elseif (trim(blockKind) == 'linear') then

         read (*,*) vectorLength, numCalls
         read (*,*) mixingMethod, spinTreatment, feedbackLevel, relaxFactor

         allocate (metric       (vectorLength, vectorLength))
         allocate (linearMatrix (vectorLength, vectorLength))
         allocate (linearShift  (vectorLength))
         allocate (usedPot      (vectorLength, 1))
         allocate (outputPot    (vectorLength, 1))
         allocate (nextPot      (vectorLength, 1))

         do row = 1, vectorLength
            read (*,*) metric(row,:)
         enddo
         do row = 1, vectorLength
            read (*,*) linearMatrix(row,:)
         enddo
         read (*,*) linearShift(:)
         read (*,*) usedPot(:,1)

         do iteration = 1, numCalls

            ! What the "cycle" makes of the vector it started from.
            outputPot(:,1) = matmul (linearMatrix, usedPot(:,1)) + &
                  & linearShift(:)

            call mixPotential (usedPot, outputPot, metric, iteration, &
                  & mixingMethod, spinTreatment, feedbackLevel, &
                  & relaxFactor, nextPot)

            call printVector (iteration, 1, nextPot(:,1))

            ! The mixed vector is what the next iteration starts from.
            usedPot(:,1) = nextPot(:,1)
         enddo

         write (*,fmt="(a,1x,i0)") 'fallbacks', numFallBacks

         deallocate (metric, linearMatrix, linearShift)
         deallocate (usedPot, outputPot, nextPot)

      else
         write (*,*) 'scfMixingTest: unknown kind of block: ', &
               & trim(blockKind)
         stop 1
      endif
   enddo

   close (20)

contains

   ! Print one vector on one line, labelled with the number of the call (or
   !   iteration) and of the channel it belongs to.
   subroutine printVector (callNumber, channel, vector)

      implicit none

      ! Define the dummy variables that are passed to this subroutine.
      integer, intent (in) :: callNumber
      integer, intent (in) :: channel
      real (kind=double), dimension (:), intent (in) :: vector

      write (*,fmt="(a,2(1x,i0),*(1x,es25.17e3))") 'next', callNumber, &
            & channel, vector(:)

   end subroutine printVector

end program scfMixingTest
