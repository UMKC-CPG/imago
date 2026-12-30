!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! WHAT THE STEPS OF THE SELF-CONSISTENT CYCLE HAND TO EACH OTHER.
!
! One iteration of the self-consistent (SCF) cycle turns the electrons that
!   the wave functions describe into the potential that those electrons
!   produce (makeSCFPot in potentialUpdate.F90). Along the way five
!   families of quantity are formed by one step and read by later ones: the
!   CHARGES of the cell, the pieces of its ELECTROSTATIC POTENTIAL, its
!   EXCHANGE-CORRELATION potential and energies, the DARWIN CORRECTION to
!   the potential of a scalar relativistic calculation, and the ENERGIES
!   of the cell. This module gives each family a derived type, and each
!   quantity in a family a name, so that a statement which uses one says in
!   words which it uses.
!
! A sixth type, at the end, is for what the converged iteration hands to
!   the calculation of the FORCE on the atoms, which runs after the cycle.
!
! The module holds the six types and nothing else: no subroutine and no
!   data of its own. The variables of the first five types belong to
!   makeSCFPot, which hands them to the steps that are in modules of their
!   own. The one variable of the sixth belongs to mainSCF (imago.F90).
!
! WHAT THE ARRAY MEMBERS HAVE IN COMMON. Each function of position is
!   represented the way this program represents every function that has
!   the symmetry of the crystal: as a sum of Gaussian functions centred on
!   the potential sites, the same Gaussians that the potential itself is
!   made of. An array member is therefore a list of numbers, one for each
!   of those Gaussians ("potential terms"; there are potDim of them). The
!   terms are listed type by type: all the terms of the first potential
!   type, from its broadest Gaussian (smallest exponent) to its sharpest
!   (largest exponent), then those of the second type, and so on. The two
!   exceptions are residualByType and projectionMismatch, which have one
!   number for each type. The members of the energies are single numbers.
!
! ONE RULE FOR A ROUTINE THAT RECEIVES ONE OF THESE AS AN ARGUMENT: declare
!   the argument intent(inout) when the routine sets or allocates any
!   member, intent(in) when it only reads, and NEVER intent(out). Fortran
!   releases every allocatable member of an intent(out) argument at the
!   moment the routine is entered, so a routine that was meant to add one
!   member to those already filled would silently destroy the rest.
!
! WHY THE ARRAY MEMBERS ARE ALLOCATABLE. Each of them is an allocatable
!   array inside a type (a feature of Fortran 2003). It is allocated by the
!   step that first gives it a value and released by the step after which
!   nothing reads it; the comments below name both. A member that has not
!   been allocated cannot be read by mistake, and the memory of one that is
!   finished with is given back.
module O_SCFData

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Everything here is for the use of other modules.
   public

   ! THE CHARGES OF THE CELL. Each member holds the coefficients of a charge
   !   density: the density is the sum over terms of (coefficient) times
   !   (Gaussian). All of the charges are electronic except "nuclear". All
   !   are allocated by fitValenceCharge (step 1 of makeSCFPot) and released
   !   by releaseUpdateArrays (step 16).
   !
   !!  total            Charge of all the electrons, core and valence, spin
   !!                   up and spin down together. Set by fitValenceCharge.
   !!  valence          Charge of the valence electrons (spin up + down),
   !!                   corrected to hold exactly the number of valence
   !!                   electrons in the cell. Set by fitValenceCharge.
   !!  core             Charge of the core electrons, read from the setup
   !!                   file (all zeros when no orbital is treated as core).
   !!                   Set by fitValenceCharge.
   !!  neutral          The total charge with the coefficient of the
   !!                   broadest Gaussian of each type changed until the
   !!                   electrons at a site of that type balance its
   !!                   nucleus. Set by divideCharge (step 2).
   !!  residualByTerm   What that change removed: the residual charge. For
   !!                   each type it is held in the FIRST term of the type
   !!                   (its broadest Gaussian); every other place is zero.
   !!                   Set by divideCharge.
   !!  residualByType   The same residuals, gathered one for each potential
   !!                   type in the order of the types (numPotTypes values).
   !!                   Its places do NOT line up with the terms of the
   !!                   other members. Set by divideCharge.
   !!  nuclear          Charge of the nuclei. For each type it is held in
   !!                   the LAST term of the type (its sharpest Gaussian);
   !!                   every other place is zero. Set by divideCharge.
   !!  spinDifference   Charge of the spin up valence electrons less that
   !!                   of the spin down ones, corrected to hold exactly
   !!                   the difference in their numbers. It exists (is
   !!                   allocated) only in a spin polarized calculation.
   !!                   Set by fitValenceCharge.
   type scfCharges
      real (kind=double), allocatable, dimension (:) :: total
      real (kind=double), allocatable, dimension (:) :: valence
      real (kind=double), allocatable, dimension (:) :: core
      real (kind=double), allocatable, dimension (:) :: neutral
      real (kind=double), allocatable, dimension (:) :: residualByTerm
      real (kind=double), allocatable, dimension (:) :: residualByType
      real (kind=double), allocatable, dimension (:) :: nuclear
      real (kind=double), allocatable, dimension (:) :: spinDifference
   end type scfCharges

   ! THE ELECTROSTATIC POTENTIAL. It is first formed as six pieces, by where
   !   the charge that causes each piece sits (at the same site as the
   !   Gaussian the piece is integrated against, or at other sites) and by
   !   which charge it is. A piece is not yet a list of coefficients: each
   !   of its numbers is the piece's potential integrated against one
   !   potential Gaussian. A fit then turns the six into the two lists of
   !   coefficients at the end, whose sum is the electrostatic potential
   !   that an electron feels.
   !
   !!  neutralOtherSites   From the neutral total charge of other sites.
   !!  valenceSameSite     From the neutral valence charge of the same site.
   !!  coreSameSite        From the core charge of the same site.
   !!  nucleiOtherSites    From the nuclei of other sites.
   !!  nucleusSameSite     From the nucleus of the same site.
   !!  residual            From the residual charge (summed in reciprocal
   !!                      space).
   !!  fittedRealSpace     Fitted coefficients of the five real-space pieces
   !!                      together.
   !!  fittedResidual      Fitted coefficients of the residual piece.
   type scfElecStatPot
      real (kind=double), allocatable, dimension (:) :: neutralOtherSites
      real (kind=double), allocatable, dimension (:) :: valenceSameSite
      real (kind=double), allocatable, dimension (:) :: coreSameSite
      real (kind=double), allocatable, dimension (:) :: nucleiOtherSites
      real (kind=double), allocatable, dimension (:) :: nucleusSameSite
      real (kind=double), allocatable, dimension (:) :: residual
      real (kind=double), allocatable, dimension (:) :: fittedRealSpace
      real (kind=double), allocatable, dimension (:) :: fittedResidual
   end type scfElecStatPot

   ! EXCHANGE AND CORRELATION. Three functions of position come from the
   !   functional: the potential that an electron feels, and the energy for
   !   each electron evaluated at two densities.
   !
   !!  potential     The exchange-correlation potential. One column for
   !!                each spin direction: column 1 alone in a calculation
   !!                without spin polarization; column 1 for a spin up
   !!                electron and column 2 for a spin down electron in one
   !!                with it.
   !!  energyTotal   Energy for each electron, at the total density.
   !!  energyCore    Energy for each electron, at the density of the core
   !!                electrons alone. (The total energy needs the valence
   !!                part, which is the first less the second.)
   !
   ! makeSCFPot has two variables of this type, because the same three
   !   functions exist in two forms. In the first, each number is the
   !   function integrated against one potential Gaussian, summed up point
   !   by point over the meshes of all the sites. In the second, each number
   !   is the coefficient of one Gaussian in the fit of the function, which
   !   is the form every later step reads.
   type scfExchCorrPot
      real (kind=double), allocatable, dimension (:,:) :: potential
      real (kind=double), allocatable, dimension (:)   :: energyTotal
      real (kind=double), allocatable, dimension (:)   :: energyCore
   end type scfExchCorrPot

   ! THE DARWIN CORRECTION of a scalar relativistic calculation (DESIGN 16.4
   !   to 16.7). It is an ADDITION TO THE POTENTIAL, expressed as
   !   coefficients of the same Gaussians the potential itself uses, so that
   !   the integrals the SCF cycle already holds carry it into the
   !   Hamiltonian. It is kept as four separate parts because the total
   !   energy counts them differently (see where the Darwin energy is formed
   !   in sumTotalEnergy). All of the members are allocated and set by
   !   makeDarwinPot (step 7 of makeSCFPot), and only in a scalar
   !   relativistic calculation (rel == 1); in any other they are never
   !   allocated. The five potentials are released by formOutputPot (step
   !   9) and the mismatch by releaseUpdateArrays (step 16).
   !
   !!  nuclear    From the nuclei. A narrow Gaussian standing in for a
   !!             delta function.
   !!  core       From the electrostatic repulsion of the frozen core
   !!             electrons.
   !!  valence    From the electrostatic repulsion of the valence
   !!             electrons.
   !!  exchCorr   From the exchange-correlation potential of each spin
   !!             direction (one column for each).
   !!  total      The sum of the four parts above for each spin direction
   !!             (one column for each).
   !!  projectionMismatch
   !!             For each potential type (row) and spin direction
   !!             (column), the built-in check on the exchange-correlation
   !!             part that O_Darwin returns. A few hundredths is what a
   !!             finely spaced potential gives; a few tenths marks a type
   !!             whose exchange-correlation Darwin part is inaccurate.
   type scfDarwinPot
      real (kind=double), allocatable, dimension (:)   :: nuclear
      real (kind=double), allocatable, dimension (:)   :: core
      real (kind=double), allocatable, dimension (:)   :: valence
      real (kind=double), allocatable, dimension (:,:) :: exchCorr
      real (kind=double), allocatable, dimension (:,:) :: total
      real (kind=double), allocatable, dimension (:,:) :: projectionMismatch
   end type scfDarwinPot

   ! THE ENERGIES OF THE CELL in this iteration, in Hartree atomic units.
   !   Each member of the first group is one number; each of the second is
   !   two, for spin up and spin down. The electrostatic energy is set by
   !   sumElecStatEnergy (step 4 of makeSCFPot); every other member by
   !   sumTotalEnergy (step 8). The mass-velocity and Darwin members are
   !   set only in a scalar relativistic calculation (rel == 1) and are not
   !   read in any other.
   !
   !!  kinetic         Kinetic energy of the valence electrons.
   !!  massVelocity    The mass-velocity correction to the kinetic energy.
   !!  exchCorr        Exchange-correlation energy.
   !!  elecStat        Electrostatic energy: electrons with electrons,
   !!                  electrons with nuclei, nuclei with nuclei.
   !!  darwin          The Darwin correction: the sum of the next four.
   !!  darwinNuclear   Valence electrons with the nuclei.
   !!  darwinCore      Valence electrons with the core.
   !!  darwinValence   Valence electrons with each other. This one is
   !!                  counted by half; see where it is formed.
   !!  darwinExchCorr  The exchange-correlation part.
   !!  total           The total energy: the sum of kinetic, elecStat and
   !!                  exchCorr, and of massVelocity and darwin in a scalar
   !!                  relativistic calculation.
   !
   ! THE SAME ENERGIES FOR EACH SPIN DIRECTION: place 1 spin up, place 2
   !   spin down. Set only in a spin polarized calculation (spin == 2), and
   !   printed in the main output. For the first three the two numbers are
   !   (total + difference)/2 and (total - difference)/2 and add up to the
   !   energy of the cell. The last two do NOT add up: a part that does not
   !   depend on the spin is given to each direction in full.
   !
   !!  kineticSpin       Kinetic energy.
   !!  massVelocitySpin  Mass-velocity correction (rel == 1 only).
   !!  exchCorrSpin      Exchange-correlation energy.
   !!  darwinSpin        Darwin correction (rel == 1 only). The nuclear,
   !!                    core and valence parts are in both in full; only
   !!                    the exchange-correlation part is divided.
   !!  sumSpin           The sum of the four above and the electrostatic
   !!                    energy, which is in both in full. It is not "the
   !!                    energy of the spin up electrons".
   type scfEnergies
      real (kind=double) :: kinetic
      real (kind=double) :: massVelocity
      real (kind=double) :: exchCorr
      real (kind=double) :: elecStat
      real (kind=double) :: darwin
      real (kind=double) :: darwinNuclear
      real (kind=double) :: darwinCore
      real (kind=double) :: darwinValence
      real (kind=double) :: darwinExchCorr
      real (kind=double) :: total
      real (kind=double), dimension (2) :: kineticSpin
      real (kind=double), dimension (2) :: massVelocitySpin
      real (kind=double), dimension (2) :: exchCorrSpin
      real (kind=double), dimension (2) :: darwinSpin
      real (kind=double), dimension (2) :: sumSpin
   end type scfEnergies

   ! WHAT THE CONVERGED ITERATION HANDS TO THE FORCE (DESIGN 42.12;
   !   PSEUDOCODE 70.3). The force on an atom is minus the derivative of
   !   the total energy with respect to the position of that atom. It is
   !   computed once, after the cycle has converged, by the module O_Force
   !   (forces.F90). The quantities below are those of the converged
   !   iteration that the energy is differentiated at, or that weight one
   !   of its derivatives. They are COPIED OUT because every one of them is
   !   released when makeSCFPot returns: the hand-over step of makeSCFPot
   !   (step 15a, handOverToForce) allocates and fills the members, and it
   !   runs only on the iteration that converges, in a run that asked for a
   !   force. O_Force releases them when it has finished.
   !
   ! The variable of this type is a local of mainSCF. No module holds one,
   !   so nothing is left over from one calculation of the force to the
   !   next.
   !
   ! The two members with a second index have one column for each spin
   !   direction. Until a spin polarized force exists that index has the
   !   extent one.
   !
   !!  filled          .false. until the hand-over step has run. A cycle
   !!                  that stops without converging leaves it .false., and
   !!                  no force is then computed.
   !
   ! The fitted charges, as in scfCharges above (potDim numbers each, and
   !   numPotTypes for residualByType):
   !!  total, valence, core, neutral, nuclear, residualByType
   !
   ! The potential of every explicit term of the force (DESIGN 42.4):
   !!  modifiedPot     The potential that this iteration's own charge
   !!                  produced (the "output" potential, v) less a multiple
   !!                  of the fit of a constant function, u:
   !!                     modifiedPot = v - u (n.v)/(n.u)
   !!                  where n holds the integral of each potential
   !!                  Gaussian over the cell. The charge fit is corrected
   !!                  so that it holds exactly the right number of
   !!                  electrons, and this is the potential whose
   !!                  Hamiltonian is the derivative of the energy computed
   !!                  WITH that correction.
   !!  potAverage      The multiple, (n.v)/(n.u): the average of the fitted
   !!                  potential. One number for each spin direction.
   !
   ! The lists that the cycle fitted on the exchange-correlation mesh, as
   !   in scfExchCorrPot above (DESIGN 44.7, step 1):
   !!  xcPotential     The exchange-correlation potential (potDim, spin).
   !!  xcEnergyTotal   Energy for each electron at the total density.
   !!  xcEnergyCore    Energy for each electron at the core density.
   !
   ! Numbers for the checks and for the output of the force:
   !!  electronDiff    The electrons that the fit missed before it was
   !!                  corrected.
   !!  electronCount   The number of valence electrons the cycle found
   !!                  from its wave functions: the trace of the density
   !!                  matrix with the overlap matrix.
   !!  occupiedEnergy  The sum of the occupied eigenvalues as the cycle has
   !!                  it: the trace of the density matrix with the
   !!                  Hamiltonian that this iteration solved.
   !!  totalEnergy     The total energy of the converged iteration.
   type scfForceInputs
      logical :: filled = .false.
      real (kind=double), allocatable, dimension (:)   :: total
      real (kind=double), allocatable, dimension (:)   :: valence
      real (kind=double), allocatable, dimension (:)   :: core
      real (kind=double), allocatable, dimension (:)   :: neutral
      real (kind=double), allocatable, dimension (:)   :: nuclear
      real (kind=double), allocatable, dimension (:)   :: residualByType
      real (kind=double), allocatable, dimension (:,:) :: modifiedPot
      real (kind=double), allocatable, dimension (:)   :: potAverage
      real (kind=double), allocatable, dimension (:,:) :: xcPotential
      real (kind=double), allocatable, dimension (:)   :: xcEnergyTotal
      real (kind=double), allocatable, dimension (:)   :: xcEnergyCore
      real (kind=double) :: electronDiff
      real (kind=double) :: electronCount
      real (kind=double) :: occupiedEnergy
      real (kind=double) :: totalEnergy
   end type scfForceInputs

end module O_SCFData
