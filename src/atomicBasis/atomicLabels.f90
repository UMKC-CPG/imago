!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! Labels of the orbitals of an atom in the Dirac equation.
!
! In the Schroedinger equation an orbital of an atom is labelled by its
!   principal quantum number n and its orbital angular momentum l. In the
!   Dirac equation the orbital angular momentum and the spin of the
!   electron are no longer conserved one by one; only their sum, the total
!   angular momentum j, is. For a given l (other than zero) there are two
!   values, j = l - 1/2 and j = l + 1/2, and the two have different
!   energies and different radial shapes. This is why a p orbital splits
!   into p(1/2) and p(3/2), a d orbital into d(3/2) and d(5/2), and so on.
!   An s orbital has only j = 1/2.
!
! The radial Dirac equation is written most simply with one whole number,
!   kappa, that carries l and j together:
!
!!    j = l + 1/2 :   kappa = -(l + 1)    s(1/2): -1   p(3/2): -2   d(5/2): -3
!!    j = l - 1/2 :   kappa = +l          p(1/2): +1   d(3/2): +2   f(5/2): +3
!
! Because j is always a half-integer, this module passes "twice j" as a
!   whole number (twoJ) so that no fraction has to be stored or compared.
!
! Nothing here refers to a Gaussian basis or to the input of any one
!   program. The module is written to be shared by every program of
!   src/atomicBasis (PSEUDOCODE 51.2).
module O_AtomicLabels

   ! Make sure that there are not accidental variable declarations.
   implicit none

   private
   public :: kappaOf, numStatesOfKappa, numKappaOf, kappaList, twoJOfKappa

contains


! Return kappa for an orbital angular momentum l and twice the total
!   angular momentum, twoJ. The program stops if twoJ is not one of the two
!   values that l allows.
function kappaOf (orbitalAngMom, twoJ)

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: orbitalAngMom ! l: 0, 1, 2, 3 for s, p, d, f.
   integer, intent (in) :: twoJ          ! Twice j: 1, 3, 5, 7.
   integer :: kappaOf

   if (twoJ == 2*orbitalAngMom + 1) then
      ! j = l + 1/2.
      kappaOf = -(orbitalAngMom + 1)
   elseif ((twoJ == 2*orbitalAngMom - 1) .and. (orbitalAngMom > 0)) then
      ! j = l - 1/2, which exists only when l is not zero.
      kappaOf = orbitalAngMom
   else
      write (0,*) "O_AtomicLabels, kappaOf: no such j for this l."
      write (0,*) "l = ",orbitalAngMom,"  twice j = ",twoJ
      stop 1
   endif

end function kappaOf


! Return twice the total angular momentum j that a value of kappa stands
!   for. From the table at the head of this module, j = |kappa| - 1/2 in
!   both cases.
function twoJOfKappa (kappa)

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: kappa
   integer :: twoJOfKappa

   twoJOfKappa = 2*abs(kappa) - 1

end function twoJOfKappa


! Return the number of states that share one kappa. A level of total
!   angular momentum j holds 2j + 1 states (one for each projection of j on
!   an axis), and 2j + 1 = 2 |kappa|. So p(1/2) holds 2 electrons and
!   p(3/2) holds 4, which together are the 6 of a p shell.
function numStatesOfKappa (kappa)

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: kappa
   integer :: numStatesOfKappa

   numStatesOfKappa = 2*abs(kappa)

end function numStatesOfKappa


! Return how many values of kappa (that is, of j) an orbital angular
!   momentum has: one for s, two for every other l.
function numKappaOf (orbitalAngMom)

   implicit none

   ! Define the passed parameters and the result.
   integer, intent (in) :: orbitalAngMom
   integer :: numKappaOf

   if (orbitalAngMom == 0) then
      numKappaOf = 1
   else
      numKappaOf = 2
   endif

end function numKappaOf


! Fill a list with the values of kappa that an orbital angular momentum
!   has. The j = l - 1/2 partner comes first, followed by the j = l + 1/2
!   partner, so that the two are always met in order of increasing j.
subroutine kappaList (orbitalAngMom, numKappa, kappaValues)

   implicit none

   ! Define the passed parameters.
   integer, intent (in) :: orbitalAngMom
   integer, intent (out) :: numKappa
   integer, dimension (2), intent (out) :: kappaValues

   kappaValues(:) = 0
   numKappa = numKappaOf(orbitalAngMom)

   if (orbitalAngMom == 0) then
      kappaValues(1) = -1
   else
      kappaValues(1) = orbitalAngMom         ! j = l - 1/2
      kappaValues(2) = -(orbitalAngMom + 1)  ! j = l + 1/2
   endif

end subroutine kappaList


end module O_AtomicLabels
