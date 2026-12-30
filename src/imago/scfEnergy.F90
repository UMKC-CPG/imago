!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! THE ENERGIES OF ONE ITERATION OF THE SELF-CONSISTENT CYCLE.
!
! The total energy of the cell is what a calculation is usually run for:
!   differences of it between structures say which structure is the more
!   stable, and its change from one iteration of the self-consistent (SCF)
!   cycle to the next is one of the measures of convergence. This module
!   holds the two steps of makeSCFPot (potentialUpdate.F90) that form it.
!
!!    sumElecStatEnergy   Step 4. The electrostatic energy: electrons with
!!                        electrons, electrons with nuclei, nuclei with
!!                        nuclei.
!!    sumTotalEnergy      Step 8. The exchange-correlation energy, the
!!                        kinetic energy, the two corrections of a scalar
!!                        relativistic calculation (mass-velocity and
!!                        Darwin), and the sum of them all with the
!!                        electrostatic energy: the total energy.
!
! The two are apart in the list of calls of makeSCFPot because each has to
!   run at its own moment. The electrostatic energy needs the six separate
!   pieces of the electrostatic potential, which are released as soon as
!   they have been fitted (step 5). The total energy needs the fitted
!   exchange-correlation energy (step 6) and the Darwin correction (step
!   7), which do not exist until later.
!
! WHERE THE NUMBERS COME FROM. What this iteration computed is handed in
!   as arguments, in the types of the module O_SCFData: the charges, the
!   pieces of the electrostatic potential, the fitted exchange-correlation
!   energies, the Darwin correction. The energies are handed back in one
!   more argument of the type scfEnergies. What the wave functions gave
!   directly (the kinetic energy and its like, the "trace" arrays of
!   O_ValeCharge), and what does not change during the cycle, each routine
!   takes from the module that owns it with a "use" statement at its head.
!
! All energies are in Hartree atomic units.
module O_SCFEnergy

   ! Import the precision of a real number.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Only the two steps are for the use of other modules.
   private
   public :: sumElecStatEnergy, sumTotalEnergy

contains


! STEP 4. Add up the electrostatic energy.
!
! Every term has the form (a charge) times (the potential of another
!   charge), summed over the Gaussians. The comments in the body list which
!   charge meets which potential and which interactions are left out on
!   purpose. One correction follows the sum: the attraction between the
!   valence electrons and the nuclei is taken from the wave functions
!   directly (nucPotTrace) and not from the fitted charge, because the
!   former is the more accurate of the two.
!
!! Arguments (in):
!!    charges             Its members total, valence, neutral,
!!                        residualByTerm and nuclear: the total, valence,
!!                        neutral, residual and nuclear charges.
!!    elecStat            Its six pieces, from makeElecStatPot.
!! Arguments (in and out):
!!    energies            Its member elecStat is set: the electrostatic
!!                        energy of this iteration. No other member is
!!                        touched.
!! Reads from other modules:
!!    nucPotTrace         Valence electron - nucleus energy from the wave
!!                        functions.
!!    intgConsts          Electrons that a unit coefficient of each term
!!                        of the potential holds, on all sites of its type.
!!    potAlphas           Exponent of the Gaussian of each term.
!!    realCellVolume      Volume of the cell.
!
! A CELL WITH NET CHARGE (DESIGN 46). When the electrons of the cell do not
!   balance its nuclei, one more term is added and three lines are printed;
!   the comment at that place in the body explains it. In a neutral cell
!   the term is zero.
subroutine sumElecStatEnergy (charges, elecStat, energies)

   ! Import necessary modules.
   use O_Constants, only: pi
   use O_Lattice, only: realCellVolume
   use O_Potential, only: intgConsts, potAlphas
   use O_ValeCharge, only: nucPotTrace
   use O_SCFData, only: scfCharges, scfElecStatPot, scfEnergies

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (in) :: charges
   type (scfElecStatPot), intent (in) :: elecStat
   type (scfEnergies), intent (inout) :: energies

   ! Define the local variables of this routine.
   real (kind=double) :: elecStatEnergyDiff ! How much the correction at
         ! the end of this routine changed the electrostatic energy.
   real (kind=double) :: netElectrons ! Electrons of the cell less its
         ! protons: zero for a neutral cell, +1 with one electron added.
   real (kind=double) :: meanNeutralPot ! The potential of the neutral
         ! part of every site, averaged over the cell (DESIGN 46.2).
   real (kind=double) :: netChargeEnergy ! The term that a cell with net
         ! charge adds to the electrostatic energy (DESIGN 46.4).

   ! Calculate the total electrostatic energy minus that of the isolated cores.
   !   The total charge, with the nuclear charge simulated by the shortest
   !   range gaussian on each site, is integrated against all the potentials
   !   produced by the non-local and reciprocal space operators.  Only the
   !   valence charge is integrated against the potentials produced by the
   !   local operators.

   !

   ! Note:
   ! TOTAL  = core+valence and up+down e- charge (inc. deviations from neut)
   ! CORE   = core and up+down e- charge (fully neutral always)
   ! VALE   = valence and up+down e- charge (not neutral)
   ! NUC    = nuclear (protonic) charge
   ! NEUT_T = neutralized modification of TOTAL e- charge
   ! NEUT_V = neutralized modification of VALE e- charge
   ! RES    = residual e- charge (i.e. the difference between TOTAL and NEUT_T)

   ! Additional IMPORTANT reminder: The electrostatic energy that is computed
   !   here excludes the nuclear-nuclear, nuclear-core, and core-core charge
   !   interactions WITHIN one site. Those are properties of the frozen atom
   !   and are the same for every structure. The same three interactions
   !   BETWEEN different sites (including a site and its own periodic images)
   !   are included, through the first two terms below. They do not change
   !   during the self-consistent cycle, but they do change when the atoms
   !   move or the cell changes size, so an energy that is to be compared
   !   between structures must contain them.
   ! A note on names: the operator behind elecStat%residual is called
   !   nonLocalResidualQ, but it also contains the potential that the
   !   residual charge of a site produces AT THAT SAME SITE (see the
   !   zero-separation branch of residualQ in elecStat.f90). Several of the
   !   same-site interactions listed below receive half of their weight from
   !   it: the residual valence charge interacting with itself, with the
   !   neutralized valence charge, with the core, and with the nucleus.

   ! The expanded formula looks like (using a <||> term #comment form):
   ! E = <TOTAL+NUC|nonlocal_neut|NEUT_T> # Neut part of e- --> other sites
   !   + <TOTAL+NUC|nonlocal_res|RES> # Residual part of e- --> other sites
   !   + <VALE|local_neut|NEUT_V> # Neut part of vale e- --> local site vale
   !   + <VALE|local_neut|CORE> # Neut core e- --> local site vale
   !   + <VALE|local_nuc|NUC> # Nuclei p --> local site vale
   !   + <NEUT_V|local_neut|CORE> # Neut core e- --> local site neut-ized vale
   !   + <NEUT_V|local_nuc|NUC> # Nuclei p --> local site neutralized vale
   energies%elecStat = sum( &
         & 0.5_double * (charges%total(:) + charges%nuclear(:)) * & ! TOT+NUC
         & (elecStat%neutralOtherSites(:) + & ! NEUT_T (non-local)
         & elecStat%residual(:)) & ! + RES (non-local)
         & + 0.5_double * charges%valence(:) * & ! VALE, next: NEUT_V, CORE, NUC
         & (elecStat%valenceSameSite(:) + elecStat%coreSameSite(:) + &
         & elecStat%nucleusSameSite(:)) & ! all three local
         & + 0.5_double * &
         & (charges%valence(:) - charges%residualByTerm(:)) * & ! NEUT_V
         & (elecStat%coreSameSite(:) + elecStat%nucleusSameSite(:))) ! CORE+NUC

   ! Interpretation follows: The electrostatic energy is a sum of different
   !   components where each component represents the response of some part of
   !   the total charge to the potential created by some other part of the
   !   total charge (where "total" includes nuclear and electronic parts).
   ! The "first level parts" are the nuclei and the electrons.
   ! The "second level parts" are the core and valence electrons.
   ! The "third level parts" are the valence electrons that (with the help of
   !   the core electrons) would exactly cancel out the nuclear charges and
   !   the residual valence electrons representing the bit of valence charge
   !   that "goes beyond" the isolated atom neutral condition.
   ! The interactions take the form of "local" and "nonlocal". Essentially, we
   !   need to have certain parts (nuclei, core, neutral vale, residual vale)
   !   interact with other parts in a local and nonlocal way *excluding*
   !   and self interactions. Note that non-local means that charge centered
   !   on one site experiences a potential due to charges on other sites and
   !   that local refers to charge centered on one site experiencing a
   !   potential due to charges on the same site (just not with itself
   !   obviously).
   ! To get the useful electrostatic energy, we need to get the energy of the
   !   nuclei, core, neutral valence, and non-neutral (regular) valence in the
   !   potentials created by certain charge distributions. The charge "feeling"
   !   a potential is on the "left" and the charge creating a potential is on
   !   the "right" of the above set of terms in <||> format. All terms are
   !   detailed below.
   ! NUC in the potential due to ANYTHING
   !   nuclear-nonlocal_nuclear : The first term includes a NUC on the left
   !        and a NEUT_T on the right. The nonlocal operator pairs every
   !        Gaussian of NEUT_T with a point charge of equal size and opposite
   !        sign at its centre, and for a neutralized charge those point
   !        charges add up to the nucleus of that site. INCLUDED: it is fixed
   !        during the self-consistent cycle but depends on the structure.
   !   nuclear-local_nuclear: NOT INCLUDED SELF INTERACTION
   !   nuclear-nonlocal_core : The first term includes a NUC on the left and a
   !        NEUT_T on the right which itself includes the CORE and neutralized
   !        valence (NEUT_V). The operator is nonlocal. INCLUDED: it is fixed
   !        during the self-consistent cycle but depends on the structure.
   !   nuclear-local_core : NOT INCLUDED. The same for every structure.
   !   nuclear-nonlocal_neut_vale : The first term includes a NUC on the left
   !        and a NEUT_T on the right which itself includes the neutral
   !        valence. The operator is nonlocal.
   !   nuclear-nonlocal_res_vale : The second term includes a NUC on the left
   !        and a RES on the right. The operator is nonlocal.
   ! CORE in the potential due to ANYTHING
   !   core-nonlocal_core : The first term includes a TOTAL on the left which
   !        itself includes the core and a NEUT_T on the right which itself
   !        includes the CORE. The operator is nonlocal. INCLUDED: it is fixed
   !        during the self-consistent cycle but depends on the structure.
   !   core-local_core : NOT INCLUDED. The same for every structure.
   !   core-nonlocal_neut_vale : The first term includes a TOTAL on the left
   !        which itself includes the CORE and a NEUT_T on the right which
   !        itself includes the neutral valence NEUT_V. The operator is
   !        nonlocal.
   !   core-nonlocal_res_vale : The second term includes a TOTAL on the left
   !        which itself includes the CORE and a RES on the right. The operator
   !        is nonlocal.
   !   core-local_neut_vale : The sixth term includes a NEUT_V on the left and a
   !        CORE on the right. The operator is local.
   !   core-local_res_vale : The fourth term includes VALE on the left which
   !        combines NEUT_V and RES and a CORE on the right. The operator is
   !        local.
   !


   ! THE TERM OF A CELL WITH NET CHARGE (DESIGN 46; PSEUDOCODE 74).
   !
   ! The charge of each site was divided (divideCharge) into a neutral part,
   !   which balances the nucleus of the site, and a residual on the site's
   !   broadest Gaussian. The residuals of the whole cell add up to its net
   !   charge: zero when the electrons balance the nuclei, and not zero when
   !   the user has asked for a cell with an electron added or removed.
   !
   ! The sum above counts the interaction between the residuals and the
   !   neutral parts as one half from each side:
   !!     half 1   the residuals in the potential of the neutral parts,
   !!              summed over the lattice in real space;
   !!     half 2   the neutral parts in the potential of the residuals,
   !!              from the reciprocal-space (Ewald) sum.
   !   The Ewald sum leaves out its term of zero wave vector. That is the
   !   same as spreading a uniform background through the cell which holds
   !   as much charge as the residuals and of the opposite sign, and it is
   !   what makes the sum of a charged cell finite. So half 2 is really
   !   the neutral parts in the potential of the residuals AND the
   !   background. The background meets the potential of the neutral parts
   !   at its average over the cell, which gives
   !!     half 2 = half 1 - netElectrons * meanNeutralPot
   !   In a neutral cell the two halves are equal. In a charged cell the sum
   !   of the two is neither the energy with the background nor the energy
   !   without it. The lines below add what half 2 lacks, so that the
   !   interaction is counted as twice half 1. The energy is then the
   !   derivative partner of the levels as they are printed: the energy to
   !   add one electron is the level that the electron enters. (It still
   !   differs by what the correction of the electron count in
   !   fitValenceCharge leaves; see DESIGN 46.6.)
   !
   ! The average potential. A Gaussian exp(-a r^2) that holds n electrons,
   !   together with a point charge of -n at its centre, has a potential
   !   whose integral over all space is -(pi/a) n. The neutral part of a
   !   site is a sum of such pairs, the point charges adding up to the
   !   nucleus, so the average over a cell of volume V is
   !!     meanNeutralPot = -(pi/V) * sum over terms k of
   !!                       intgConsts(k) * neutral(k) / potAlphas(k)
   !   It is negative (an electron is attracted, on average, into a neutral
   !   atom) and in a solid it does not depend on the size of the cell.
   !
   ! There is no test for a neutral cell. For one, netElectrons is zero to
   !   rounding and the term changes no printed digit; and every run prints
   !   its net charge, so that a charge nobody intended is seen.
   netElectrons = sum(intgConsts(:) * charges%residualByTerm(:))

   meanNeutralPot = -(pi / realCellVolume) * &
         & sum(intgConsts(:) * charges%neutral(:) / potAlphas(:))

   netChargeEnergy = 0.5_double * netElectrons * meanNeutralPot

   energies%elecStat = energies%elecStat + netChargeEnergy

   write (20,*) 'Net electrons of the cell:', netElectrons
   write (20,*) 'Mean potential of the neutral sites:', meanNeutralPot
   write (20,*) 'Net-charge term of the electrostatic energy:', &
         & netChargeEnergy


   ! Correct for the difference between the actual and fitted valence charge
   !   integrated against the gaussian screened nucleus.

   elecStatEnergyDiff = energies%elecStat
   energies%elecStat = energies%elecStat - &
         & sum(charges%valence(:) * elecStat%nucleiOtherSites(:)) + &
         & nucPotTrace(1) ! UP+DOWN or Total
   elecStatEnergyDiff = elecStatEnergyDiff - energies%elecStat


   write (20,*) 'Difference between actual and fitted charge:', &
         & elecStatEnergyDiff
   call flush (20)

end subroutine sumElecStatEnergy


! STEP 8. Compute the remaining energies and the total energy.
!
! The total energy of the iteration is the sum of the kinetic energy, the
!   electrostatic energy (already found by sumElecStatEnergy) and the
!   exchange-correlation energy, plus in a scalar relativistic calculation
!   the mass-velocity and Darwin energies. The kinetic and mass-velocity
!   energies were found from the wave functions by makeValenceRho and are
!   only copied here. The exchange-correlation energy is the fitted energy
!   for each electron integrated against the total charge, less the same
!   for the core charge alone, which leaves the energy of the valence
!   electrons. For a spin polarized calculation each energy is also divided
!   between the two spin directions.
!
!! Arguments (in):
!!    charges             Its members total, core and spinDifference: the
!!                        total, core and spin difference charges (the last
!!                        is read only in a spin polarized calculation).
!!    exchCorr            Its members energyTotal and energyCore: the
!!                        fitted energy for each electron, at the total and
!!                        at the core density.
!!    darwin              Its members nuclear, core, valence and exchCorr:
!!                        the four parts of the Darwin correction to the
!!                        potential (read only in a scalar relativistic
!!                        calculation).
!! Arguments (in and out):
!!    energies            Its member elecStat is read (from
!!                        sumElecStatEnergy). Set are exchCorr, kinetic,
!!                        massVelocity, darwin (and the four parts of the
!!                        last), and total. makeSCFPot copies the total to
!!                        its own argument: the result that the SCF cycle
!!                        receives. In a spin polarized calculation the
!!                        members for each spin direction are set too
!!                        (kineticSpin, massVelocitySpin, exchCorrSpin,
!!                        darwinSpin, sumSpin), for writeIterationRecords
!!                        to print.
!! Reads from other modules:
!!    potAlphaOverlap     Overlap matrix of the potential's Gaussians.
!!    kineticEnergyTrace, massVelocityTrace   From the wave functions.
!!    potRho              Valence charge integrated against each Gaussian
!!                        (for the Darwin energy).
!! Work space of this routine:
!!    valeRhoSpin        Allocated and released here, and only in a scalar
!!                        relativistic calculation with spin polarization.
!
! A positive total energy cannot be right, so the program stops if it finds
!   one.
subroutine sumTotalEnergy (charges, exchCorr, darwin, energies)

   ! Import necessary modules.
   use O_Potential, only: potDim, rel, spin
   use O_ElectroStatics, only: potAlphaOverlap
   use O_ValeCharge, only: potRho, kineticEnergyTrace, massVelocityTrace
   use O_SCFData, only: scfCharges, scfExchCorrPot, scfDarwinPot, &
         & scfEnergies

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   type (scfCharges), intent (in) :: charges
   type (scfExchCorrPot), intent (in) :: exchCorr
   type (scfDarwinPot), intent (in) :: darwin
   type (scfEnergies), intent (inout) :: energies

   ! Define the loop index variables of this routine.
   integer :: i

   ! Define the other local variables of this routine.
   real (kind=double) :: exchCorrEnergyDiff ! The exchange-correlation
         ! energy of the spin difference (up - down) of the charge.
   real (kind=double), allocatable, dimension (:) :: valeRhoSpin ! Work
         ! space: the valence density of ONE spin direction integrated
         ! against each potential Gaussian.
   real (kind=double) :: darwinExchUp   ! Spin up share of the exchange-
         ! correlation part of the Darwin energy (energies%darwinExchCorr).
   real (kind=double) :: darwinExchDown ! Spin down share of the same.

   ! Calculate the total exchange correlation energy minus the core exchange
   !   correlation energy to get the valence exchange correlation energy.
   energies%exchCorr = 0.0_double
   do i = 1, potDim
      energies%exchCorr = energies%exchCorr + &
         & sum(potAlphaOverlap(:,i)*exchCorr%energyTotal(:)) * &
         & charges%total(i) - &
         & sum(potAlphaOverlap(:,i)*exchCorr%energyCore(:)) * charges%core(i)
   enddo

   ! Compute the spin dependent exchange correlation energy. Note that because
   !   charges%spinDifference is a charge spin difference the contribution of
   !   the core is identically zero. Therefore, nothing needs to be subtracted
   !   off.
   if (spin == 2) then
      exchCorrEnergyDiff = 0.0_double
      do i = 1, potDim
         exchCorrEnergyDiff = exchCorrEnergyDiff &
            & + sum(potAlphaOverlap(:,i)*exchCorr%energyTotal(:)) * &
            & charges%spinDifference(i)
      enddo

      ! Compute the up and then down contributions to the total exchange
      !   correlation energy. Up = (Total + Diff)/2; Down = (Total - Diff)/2
      energies%exchCorrSpin(1) = &
            & (energies%exchCorr+exchCorrEnergyDiff) * 0.5_double
      energies%exchCorrSpin(2) = &
            & (energies%exchCorr-exchCorrEnergyDiff) * 0.5_double
   endif


   ! Compute (copy) the kinetic energy and the spin polarized contributions to
   !   the kinetic energy.
   energies%kinetic = kineticEnergyTrace(1) ! UP + DOWN or TOTAL
   if (spin == 2) then
      energies%kineticSpin(1) = &
            & (kineticEnergyTrace(1) + kineticEnergyTrace(2)) * 0.5_double
      energies%kineticSpin(2) = &
            & (kineticEnergyTrace(1) - kineticEnergyTrace(2)) * 0.5_double
   endif

   ! If a scalar relativistic calculation is being performed, then compute
   !   (copy) the mass velocity energy and the spin polarized contributions
   !   to the mass velocity energy.
   if (rel == 1) then
      energies%massVelocity = massVelocityTrace(1) ! UP + DOWN or TOTAL
      if (spin == 2) then
         ! Total + Difference = Spin Up
         energies%massVelocitySpin(1) = &
               & (massVelocityTrace(1) + massVelocityTrace(2)) * 0.5_double
         ! Total - Difference = Spin Down
         energies%massVelocitySpin(2) = &
               & (massVelocityTrace(1) - massVelocityTrace(2)) * 0.5_double
      endif
   endif

   ! If a scalar relativistic calculation is being performed, then compute
   !   the Darwin energy: the valence electron density integrated against
   !   the Darwin correction to the potential (DESIGN 16.7).
   !
   ! The density used is potRho, NOT the fitted density in charges.
   !   potRho(j,1) is the valence density (the one built from the wave
   !   functions) integrated against potential Gaussian j, and potRho(j,2)
   !   is the same for the spin difference (up - down). The Hamiltonian
   !   meets the Darwin correction through exactly these integrals, so a sum
   !   of (coefficient * potRho) is the true expectation value of the
   !   correction.
   !
   ! Each part is counted by the rule that the electrostatic energy above
   !   already follows:
   !
   !!   Part of the correction     Produced by             Counted
   !!   -----------------------    --------------------    -------
   !!   nuclear                    the fixed nuclei        in full
   !!   electrostatic, core        the frozen core         in full
   !!   electrostatic, valence     the valence electrons   by HALF
   !!   exchange-correlation       (see below)             in full
   !
   !   A part of the potential that the valence electrons did not produce is
   !   counted in full. The part that they produced themselves is counted by
   !   half, because adding up "each valence electron times the potential
   !   from all the valence electrons" visits every pair of electrons twice.
   !   That factor of one half appears in the one line below and nowhere
   !   else. In particular it is NOT applied to darwin%valence itself, which
   !   entered the potential at full weight above.
   !
   ! The exchange-correlation part has no rule that is strictly right: the
   !   exchange-correlation energy is not a potential times a density, so
   !   the Darwin correction built from that potential inherits no energy
   !   formula. Potential times density is used as the estimate. In this one
   !   part the reported energy and the potential are therefore not an
   !   exactly matched pair (DESIGN 16.14). The part is small.
   if (rel == 1) then
      energies%darwinNuclear = sum(potRho(:,1) * darwin%nuclear(:))
      energies%darwinCore    = sum(potRho(:,1) * darwin%core(:))
      energies%darwinValence = sum(potRho(:,1) * darwin%valence(:)) &
            & * 0.5_double

      if (spin == 1) then
         energies%darwinExchCorr = sum(potRho(:,1) * darwin%exchCorr(:,1))
      else
         ! Work space for the valence density of one spin direction.
         allocate (valeRhoSpin (potDim))

         ! (Total + Difference) / 2 = Spin Up
         valeRhoSpin(:)   = 0.5_double * (potRho(:,1) + potRho(:,2))
         darwinExchUp     = sum(valeRhoSpin(:) * darwin%exchCorr(:,1))
         ! (Total - Difference) / 2 = Spin Down
         valeRhoSpin(:)   = 0.5_double * (potRho(:,1) - potRho(:,2))
         darwinExchDown   = sum(valeRhoSpin(:) * darwin%exchCorr(:,2))
         energies%darwinExchCorr = darwinExchUp + darwinExchDown

         deallocate (valeRhoSpin)
      endif

      energies%darwin = energies%darwinNuclear + energies%darwinCore &
            & + energies%darwinValence + energies%darwinExchCorr

      ! The energies kept for each spin direction follow the convention of
      !   the lines below for the electrostatic energy: every piece that does
      !   not depend on the spin is given to EACH direction in full. The two
      !   numbers therefore do not add up to energies%darwin.
      if (spin == 2) then
         energies%darwinSpin(1) = energies%darwinNuclear + energies%darwinCore &
               & + energies%darwinValence + darwinExchUp
         energies%darwinSpin(2) = energies%darwinNuclear + energies%darwinCore &
               & + energies%darwinValence + darwinExchDown
      endif
   endif


   ! Calculate the total energy and the spin polarized contributions to the
   !   total energy for the non-relativistic and scalar relativistic cases.
   if (rel == 0) then
      energies%total = energies%kinetic + energies%elecStat &
            & + energies%exchCorr
      if (spin == 2) then
         ! Total + Difference = Spin Up
         energies%sumSpin(1) = energies%kineticSpin(1) + energies%elecStat &
               & + energies%exchCorrSpin(1)
         ! Total - Difference = Spin Down
         energies%sumSpin(2) = energies%kineticSpin(2) + energies%elecStat &
               & + energies%exchCorrSpin(2)
      endif
   else
      ! The mass velocity and Darwin energies are the two relativistic
      !   corrections. They have opposite signs and comparable size, so
      !   neither one means much without the other.
      energies%total = energies%kinetic + energies%massVelocity + &
            & energies%darwin + energies%elecStat + energies%exchCorr
      if (spin == 2) then
         ! Total + Difference = Spin Up
         energies%sumSpin(1) = energies%kineticSpin(1) + &
               & energies%massVelocitySpin(1) + &
               & energies%darwinSpin(1) + energies%elecStat + &
               & energies%exchCorrSpin(1)
         ! Total - Difference = Spin Down
         energies%sumSpin(2) = energies%kineticSpin(2) + &
               & energies%massVelocitySpin(2) + &
               & energies%darwinSpin(2) + energies%elecStat + &
               & energies%exchCorrSpin(2)
      endif
   endif

   if (energies%total > 0.0_double) then
      write (20,*) "Kinetic energy = ", energies%kinetic
      if (rel == 1) then
         write (20,*) "Mass velocity energy = ", energies%massVelocity
         write (20,*) "Darwin energy = ", energies%darwin
      endif
      write (20,*) "Electrostatic energy = ", energies%elecStat
      write (20,*) "Exchange correlation energy = ", energies%exchCorr
      write (20,*) "Total energy = ", energies%total
      write (20,*) "Total energy is positive!"
      write (20,*) "Your structure might have a serious problem. Aborting."
      stop
   endif

end subroutine sumTotalEnergy

end module O_SCFEnergy
