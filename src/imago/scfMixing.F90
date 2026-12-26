!! SPDX-License-Identifier: ECL-2.0
!! Copyright (c) 2026 Paul Rulis

! THE MIXING OF POTENTIALS IN THE SELF-CONSISTENT CYCLE.
!
! One iteration of the self-consistent (SCF) cycle starts from a potential
!   and ends with the potential that the resulting electrons produce. The
!   calculation is self-consistent when the two are the same. Taking the
!   potential that came out as the next one to start from makes the cycle
!   oscillate or diverge, so the next starting potential is a blend ("mix")
!   of what went in and what came out, in this iteration and in earlier
!   ones. This module makes that blend, and it keeps the earlier iterations
!   that the blend needs.
!
! The module knows no physics. It is handed lists of numbers (to the engine
!   they are the coefficients of the potential's Gaussian functions), a
!   matrix that says how the size of such a list is to be measured, and a
!   few settings; it hands back the list for the next iteration. It uses no
!   other module of the program but the one that defines the precision of a
!   real number, and it reads no file. That is on purpose: it lets the
!   method be tested by itself (see auxiliary/scfMixingTest.f90) and lets
!   other methods be added here without touching the rest of the cycle.
!
! THE WORDS USED HERE.
!
!!   used     The vector an iteration started from. Anderson's x.
!!   output   The vector that iteration produced. Anderson's y.
!!   residual output - used. It is zero at self-consistency.
!!   next     The vector for the next iteration to start from: the result.
!!   metric   A symmetric matrix S. The size of a vector r is measured as
!!            r^T S r, and two vectors a, b are compared through a^T S b.
!!            The engine passes the overlap matrix of the potential's
!!            Gaussians, which makes r^T S r the integral over the cell of
!!            the square of the function that the coefficients r stand for.
!!   channel  One vector that is mixed as a whole, with its own mixing
!!            proportions. With the one treatment of spin that exists so
!!            far, each spin direction is a channel.
!!   history  The used and the output vectors of earlier iterations.
!
! THE METHOD is that of D. G. Anderson, J. Assoc. Comput. Mach. 12, 547
!   (1965). Write x0, y0 for the used and output vectors of the current
!   iteration, x1, y1 for those of the iteration before, x2, y2 for those of
!   the one before that, and r0, r1, r2 for the three residuals. The method
!   first forms a combination of the iterations,
!
!!   u = (1 - theta1 - theta2) x0 + theta1 x1 + theta2 x2
!!   v = (1 - theta1 - theta2) y0 + theta1 y1 + theta2 y2
!
!   with theta1 and theta2 chosen so that the residual of the combination,
!   v - u, is as small as the metric can make it, and then takes
!
!!   next = u + relaxFactor (v - u)
!
!   which is ordinary ("simple") mixing applied to the combination. With
!   both thetas zero it is simple mixing of the current iteration alone.
!   Making v - u smallest gives two linear equations for the thetas:
!
!!   s11 theta1 + s12 theta2 = t1          d1 = r0 - r1,  d2 = r0 - r2
!!   s12 theta1 + s22 theta2 = t2          s11 = d1^T S d1,  t1 = d1^T S r0
!!                                         s12 = d1^T S d2,  t2 = d2^T S r0
!!                                         s22 = d2^T S d2
!
!   How many earlier iterations are used is the caller's feedbackLevel:
!
!!   0           theta1 = theta2 = 0. Simple mixing.
!!   1           theta1 = t1 / s11, theta2 = 0, from the second iteration.
!!   2 or more   Both equations are solved, from the third iteration,
!!               unless they are too nearly dependent on one another (see
!!               determinantLimit below). Then the answer for 1 is kept.
!
!   A feedbackLevel above 2 is accepted and acts exactly as 2 does: only
!   two earlier iterations are kept (historyDepth below).
!
! ANDERSON'S PAPER, STEP BY STEP. The paragraphs that follow walk through the
!   paper with its equation numbers. They were written for a general form of
!   the method, with any number of earlier iterations, which is kept (not
!   compiled) at the end of this file; the live code above is the same
!   method with at most two. Where they speak of potential coefficients and
!   of the potAlphaOverlap matrix, read "vector" and "metric": the engine's
!   potentials are what this module was first written for.

! Use the method of D. G. Anderson (J. Assoc. Comp. Mach. 12, 547 (1965)) to
!   compute the potential coefficients for the next SCF iteration. The problem
!   is that we have a non-linear optimization problem but that we have a
!   good(-ish) initial guess for the solution.

! In a generalized secant method one would form a secant hyperplane (in N
!   dimensions, where N is the number of terms in the potential) through two
!   points (possible solutions). In the method used here we will only make a
!   secant hyperline through those same possible solutions. I.e. we will reduce
!   the data in the representation of the coefficients and apply the secant
!   method to that so as to make a simpler overall expression for accelerated
!   convergence with a few practical benefits and some remaining issues. The
!   key idea is that the "most correct" hyperplane approach has a high
!   computational cost (because of the need for large matrix inversion (which
!   I have not yet attempted to apply to this problem so I don't actually know
!   how big of an issue it really it), but a "linearized" form that does not
!   necessarily intesect the subspace defining the solution (as a generalized
!   secant method would) would be easy to compute and it would get close to the
!   right direction. All we have to do then is make an algorithm that will get
!   us as close to the solution subspace as possible and then we should
!   converge to it. (Some issues remain, and they will be discussed later.)

! In the D. G. Anderson paper, the basic iteration is z^l+1 = Gz^l. (Equation
!   4.1). The "l+1" and "l" superscripts are not exponents. Instead they
!   indicate the next iteration and current iteration respectively. The G is an
!   abstract iteration operator, which in our case represents all of the rest of
!   the work in the SCF cycle that is required to take a guess for the
!   potential terms and produce a new guess. The z values represent the
!   potential coefficients from one iteration to the next. The iteration
!   sequence is broken into a coupled pair of two iterative sequences called x
!   and y. The original guess that was actually used is called x^l and the new
!   guess for the next iteration is called y^l. The y^l = Gx^l relationship is
!   defined in equation 4.2. The x and y are each manifest as a 1D array of
!   potential function coefficients. (More explicit details will be givin below
!   about how x, y, and other arrays appear in the program code.)

! Now, there is some difference between what was actually used (x) and the guess
!   for the current iteration (y). This is called a residual and it is defined
!   by equation 4.3: r^l = y^l - x^l.

! At this point the concept of a N-vector inner product is defined as (u,v) =
!   SUM(u_i * v_i * w_i; i=1..N) where the u and v are arbitrary vectors and
!   the w_i are weighting factors, (Equation 4.4). In our scenario, the
!   inner product takes the form <u|O|v> where u is a row vector, v is a column
!   vector, and O is a positive definite matrix (operator) that is manifest as
!   the potAlphaOverlap matrix. (That is, the operator is the matrix that
!   represents the degree of overlap between Gaussians of different potential
!   terms at different potential sites.) In this sense, the weighting factors
!   are defined by the overlap. The overlap carries meaning because a larger
!   overlap indicates a larger potential in that region (or, for charge, a
!   greater degree of electronic repulsion). However, we could in the future
!   consider weighting factors that are additinally designed to favor
!   convergence for certain terms instead of other terms in the array. The
!   rational for pursuing a weighting factor is given in the paragraph
!   beginning with "Variants of these algorithms..." on page 554. Serious
!   consideration should be given to this line of thinking in the future.

! The simplest algorithm is then given in equations 4.5 though 4.9 and it is
!   called the "extrapolation" method. The extrapolation method is in contrast
!   to the "relaxation" method that is introduced in Equation 3.3 and discussed
!   in the subsequent paragraphs. The idea is that there is some operator that
!   acts on z to produce a zero vector (Fz=0, Equation 3.1) only when the
!   "right" z vector has been found. Or, equivalently, there is an operator G
!   that leaves z unchanged (z=Gz, Equation 3.2) only when the "right" z vector
!   has been found. These expressions can be combined generally to give
!   Equation 3.3, Gz=z-HFz, for a regular homogeneous operator H. That equation
!   will be true for some optimal choice of z. The relaxation approach to
!   finding the optimal z starts with successive substitution of z into
!   z^l+1=Gz^l (Equation 3.4). For a best choice of H (often just some
!   empirically discovered multiplicative constant or array of multiplicative
!   constants) the iterative process will drive toward a solution. Indeed, if
!   the value of H is defined as the inverse of the Jacobian matrix of F with
!   respect to z, then a generalized Newton-Raphson method is created. However,
!   the problem is that the relaxation approach is too slow to be tractable
!   for our type of problem. Thus, we use the extrapolation method that will
!   accelerate the convergence. (Again, the simplest extrapolation algorithm is
!   given in equations 4.5 through 4.9. We will further modify that form with
!   equations 4.15 through 4.18 for our work.)

! Ultimately, we will want the potential function coefficients for the next
!   iteration to be defined according to equation 4.9 with B^l being equal to
!   the relaxation factor given in the imago.dat input file and held here as
!   "relaxFactor" (usually 0.2). The purpose of Eqn 4.9 is to mix the currently
!   used potential coefficients x with the terms of the next guess y. Actually,
!   this equation will mix u and v which themselves are constructed from the x
!   and y values of the current and previous iterations. The current u is mixed
!   with a difference between u and v (which is like a residual (r) vector that
!   represents the difference between used and guessed coefficients). The u and
!   v include terms from the current and a number of previous iterations. The u
!   and v are each built using a linearized secant-method approach. The goal of
!   the secant method is to find the root of a function. In this case, the
!   function that we want to find the root of is a type of residual function.
!   It is a real-space difference between the potential that we actually used
!   and the potential that we directly computed (before any blending) for the
!   next iteration.. The potential difference is computed on the
!   exchange-correlation mesh. When that residual function is equal to zero
!   then we have achieved self-consistency. (This is the testableDelta variable
!   of the potential update subroutine, makeSCFPot.)

! Looking just at u (with v being built in the same way) we consider three
!   points 1, 2, and 3. Point 3 is the new point (i.e. u) while point 2 is the
!   current point (x^l) and point 1 (x^l-1) is the previous point. We have that
!   3 = 2 - f(2)/f'(2) which is basically a Newton's method formula. Then we
!   approximate the derivative f'(2) with f'(2) ~= [f(2)-f(1)] / [2-1].
!   Combining we get the expression 3 = 2 - f(2) * [2-1] / [f(2)-f(1)] which
!   when put into the form of the Anderson paper is Equation 4.5: u^l = x^l +
!   theta^l * (x^l-1 -x^l). Theta will be determined next, but it represents
!   the f(2)/[f(2)-f(1)] part of the method. In actuality, it will not
!   explicitly be computed as that part of the method but will instead be
!   selected to try to zero out the residual. Perhaps a better way to say it is
!   that the [2-1] is a difference in the used coefficients from the previous
!   iteration to the current one (the run) while the 1/[f(2)-f(1)] describes
!   the extent to which the residual has changed (the rise).

! The u vector is the base for the next iteration of coefficients and it is
!   blended with some v. The u vector is built from the current x and a
!   difference between the current and previous values of x. The difference is
!   multiplied by a coefficient (theta) that is specifically selected so as to
!   zero out the linearized residual R. We define R as R=0.5*(v-u,v-u). The
!   expression that yields this condition is dR/dTheta = (r^l+1 - r^l,v - u)=0.
!   The linearized residual is designed as such to represent a measure of the
!   difference between our potential function coefficient guesses and the
!   potential function coefficient values that are actually used. The idea being
!   that the more we are able to make the y values we guess look just like the
!   x values we just used, the closer we are to a converged solution. Thus,
!   taking the derivative of R with respect to the undetermined parameters theta
!   and setting the solution equal to zero should point to theta values that
!   will make the residual smaller. With only 3, 2, and 1 points, the value of
!   theta is given by Equation 4.8.

! Now, it is discussed on pages 554-556 (starting near the bottom of 554) that
!   a generalization of the method to higher degrees (M) can be done and that
!   it is useful for M<~5. Beyond that, the earlier iterations are of limited
!   value when determining new iterations. The usefulness of incorporating more
!   previous iterations at all is that it improves the accuracy of the next
!   step. The down side is that as convergence is reached the iterates become
!   more and more alike and thus the system of equations becomes ill
!   conditioned and possibly singular.

! The implementation of this generalized approach is a straightforward extension
!   of the previous discussion with the following exception. The dR/dTheta = 0
!   requirement will lead to a system of M equations (4.18) instead of a single
!   equation for theta. The system of equations must be solved via linear
!   algebra methods, but this is fairly simple. The only caveat is that as the
!   system moves toward convergence, the system of equations will become more
!   ill conditioned. If the determinant of the matrix formulation of the problem
!   becomes close to zero, then the program will need to fall back to a lower
!   degree solution. Similarly, when the number of iterations performed so far
!   is less than the desired degree, then a lower degree solution will need to
!   be used until the higher degree option is available (i.e. when there are
!   enough previous iterations).

module O_SCFMixing

   ! Import the precision of a real number. No other module is used.
   use O_Kinds

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define access. Everything is hidden except what is named here.
   private
   public :: mixPotential, cleanUpSCFMixing
   public :: mixingAnderson, spinSeparate
   public :: numFallBacks

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module data.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ! The methods of mixing that exist. A caller names the one it wants by
   !   passing one of these to mixPotential as mixingMethod.
   integer, parameter :: mixingAnderson = 1 ! Anderson's method (see above).

   ! The treatments of spin that exist. A caller names the one it wants by
   !   passing one of these to mixPotential as spinTreatment.
   integer, parameter :: spinSeparate = 1 ! Each spin direction is a channel
         ! of its own: it is mixed by itself, with its own thetas.

   ! The number of earlier iterations that the history keeps. It is the
   !   deepest feedbackLevel that can have any effect.
   integer, parameter :: historyDepth = 2

   ! The limit on how nearly dependent the two equations for theta1 and
   !   theta2 may be. The quantity tested is det / (s11 s22), with
   !   det = s11 s22 - s12 s12 the determinant of the equations. It is one
   !   minus the square of the cosine of the angle between d1 and d2 as the
   !   metric measures angles: 1 when the two are at right angles, 0 when
   !   they are parallel. Below the limit, the two earlier iterations are
   !   saying nearly the same thing, the solution of the equations would be
   !   a ratio of two small numbers, and the answer for one earlier iteration
   !   is used. A limit of 0.01 puts the change-over where d1 and d2 are
   !   within about 6 degrees of parallel.
   ! THE NUMBER IS EMPIRICAL. The mixing was not working well, and 0.01 was
   !   chosen because calculations converged with it; 1.0e-8 was tried
   !   before it. It is not derived from anything, and why the method fails
   !   where it does is not understood. Work is needed here.
   real (kind=double), parameter :: determinantLimit = 0.01_double

   ! The number of times, since the history was last made, that the two
   !   equations were found too nearly dependent and the answer for one
   !   earlier iteration was used. Counted over all channels. Nothing in
   !   this module prints it; it is here to be read by whoever studies how
   !   the method behaves.
   integer :: numFallBacks = 0

   ! The history. The first index runs over the terms of a vector, the last
   !   over the channels. The middle index is the age of the iteration:
   !   place 1 is the current iteration, place 2 the one before it, place 3
   !   the one before that (historyDepth + 1 places in all). These arrays
   !   are made at the first call of mixPotential and live until
   !   cleanUpSCFMixing, so that they carry over from one SCF iteration to
   !   the next.
   real (kind=double), allocatable, dimension (:,:,:) :: usedHistory
   real (kind=double), allocatable, dimension (:,:,:) :: outputHistory

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Begin list of module subroutines.!
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   contains


! Produce the vectors that the next SCF iteration is to start from.
!
! This is the one routine a caller needs. It is called once in every
!   iteration, with the vectors of that iteration; it remembers them, mixes
!   each channel, and moves its history along by one iteration so that it
!   is ready for the next call.
!
!! Arguments (in):
!!    usedPot        (vectorLength, numChannels) What this iteration
!!                   started from.
!!    outputPot      (vectorLength, numChannels) What this iteration
!!                   produced. It must be COMPLETE from the first call on
!!                   (see the note at the first filling of the history).
!!    metric         (vectorLength, vectorLength) The matrix S above.
!!    iteration      The number of this SCF iteration; 1 for the first.
!!    mixingMethod   Which method: mixingAnderson.
!!    spinTreatment  How the spin directions are laid out in channels:
!!                   spinSeparate.
!!    feedbackLevel  How many earlier iterations the method may use.
!!    relaxFactor    The fraction of the residual taken in simple mixing.
!! Arguments (out):
!!    nextPot        (vectorLength, numChannels) What the next iteration is
!!                   to start from. It must not be the same array as
!!                   usedPot.
!
! The program stops, with a message, if it is asked for a method or a
!   treatment of spin that does not exist.
subroutine mixPotential (usedPot, outputPot, metric, iteration, &
      & mixingMethod, spinTreatment, feedbackLevel, relaxFactor, nextPot)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   real (kind=double), dimension (:,:), intent (in)  :: usedPot
   real (kind=double), dimension (:,:), intent (in)  :: outputPot
   real (kind=double), dimension (:,:), intent (in)  :: metric
   integer, intent (in) :: iteration
   integer, intent (in) :: mixingMethod
   integer, intent (in) :: spinTreatment
   integer, intent (in) :: feedbackLevel
   real (kind=double), intent (in) :: relaxFactor
   real (kind=double), dimension (:,:), intent (out) :: nextPot

   ! Define the local variables used in this subroutine.
   integer :: vectorLength ! Number of terms in one vector.
   integer :: numChannels  ! Number of vectors mixed separately.
   integer :: channel      ! Loop index over the channels.
   integer :: place        ! Loop index over the places of the history.

   ! Refuse a method or a treatment of spin that this module does not have.
   !   The message goes to the main output file (unit 20) and to the screen,
   !   because a stop that says nothing costs a student an afternoon.
   if (mixingMethod /= mixingAnderson) then
      write (20,*) 'O_SCFMixing: unknown mixing method', mixingMethod
      write (*,*)  'O_SCFMixing: unknown mixing method', mixingMethod
      stop 'O_SCFMixing: unknown mixing method'
   endif
   if (spinTreatment /= spinSeparate) then
      write (20,*) 'O_SCFMixing: unknown spin treatment', spinTreatment
      write (*,*)  'O_SCFMixing: unknown spin treatment', spinTreatment
      stop 'O_SCFMixing: unknown spin treatment'
   endif

   ! Take the sizes from the vectors that were handed in.
   vectorLength = size (usedPot, 1)
   numChannels  = size (usedPot, 2)

   ! At the first call (or the first after cleanUpSCFMixing) make the
   !   history. Note that we only need to allocate these entities once
   !   because they are used in every SCF iteration and they don't consume
   !   too much space so they will not "get in the way" of other much larger
   !   data structures that are needed in other parts of the SCF process
   !   (e.g. diagonalization).
   if (.not. allocated (usedHistory)) then
      allocate (usedHistory   (vectorLength, historyDepth+1, numChannels))
      allocate (outputHistory (vectorLength, historyDepth+1, numChannels))
      numFallBacks = 0

      ! There are no earlier iterations yet, so every earlier place is
      !   filled with the vectors of this first one. The differences between
      !   residuals that the method forms are then zero vectors and not
      !   leftovers of memory, and the tests on the iteration number in
      !   mixChannelAnderson keep them from being used.
      ! This is why the output vector must be complete from the first call
      !   on. The method works with the CHANGE between successive output
      !   vectors. In a scalar relativistic calculation, for example, the
      !   engine's output potential includes the Darwin correction; if the
      !   remembered outputs lacked it, the first change the method saw
      !   would be nothing but the Darwin correction appearing, which is not
      !   a change in the calculation at all.
      do place = 2, historyDepth+1
         usedHistory(:,place,:)   = usedPot(:,:)
         outputHistory(:,place,:) = outputPot(:,:)
      enddo
   endif

   ! Put the current iteration in the first place of the history.
   usedHistory(:,1,:)   = usedPot(:,:)
   outputHistory(:,1,:) = outputPot(:,:)

   ! Mix each channel by itself.
   do channel = 1, numChannels
      call mixChannelAnderson (usedHistory(:,:,channel), &
            & outputHistory(:,:,channel), metric, iteration, &
            & feedbackLevel, relaxFactor, nextPot(:,channel))
   enddo

   ! Move the history along by one iteration, the oldest place first, so
   !   that at the next call the current iteration is "the one before".
   do place = historyDepth, 1, -1
      usedHistory(:,place+1,:)   = usedHistory(:,place,:)
      outputHistory(:,place+1,:) = outputHistory(:,place,:)
   enddo

end subroutine mixPotential


! Mix one channel by Anderson's method at a depth of at most two earlier
!   iterations. The head of this file gives the equations.
!
!! Arguments (in):
!!    used           (vectorLength, historyDepth+1) The used vectors of
!!                   this channel: (:,1) current, (:,2) one iteration back,
!!                   (:,3) two iterations back.
!!    output         The output vectors, laid out in the same way.
!!    metric, iteration, feedbackLevel, relaxFactor   As for mixPotential.
!! Arguments (out):
!!    next           (vectorLength) The vector for the next iteration.
!
! The order of the arithmetic below is kept exactly as it has always been,
!   term by term. Do not merge the two loops, or replace the sums by matmul
!   or dot_product, or regroup the last statement, without expecting the
!   last figures of every calculation to change.
subroutine mixChannelAnderson (used, output, metric, iteration, &
      & feedbackLevel, relaxFactor, next)

   ! Make sure that no funny variables are defined.
   implicit none

   ! Define the dummy variables that are passed to this subroutine.
   real (kind=double), dimension (:,:), intent (in) :: used
   real (kind=double), dimension (:,:), intent (in) :: output
   real (kind=double), dimension (:,:), intent (in) :: metric
   integer, intent (in) :: iteration
   integer, intent (in) :: feedbackLevel
   real (kind=double), intent (in) :: relaxFactor
   real (kind=double), dimension (:), intent (out) :: next

   ! Define the local variables used in this subroutine.
   integer :: j            ! Loop index over the terms of a vector.
   integer :: vectorLength ! Number of terms in the vector.
   real (kind=double) :: theta1 ! Share given to the iteration before.
   real (kind=double) :: theta2 ! Share given to the one before that.
   real (kind=double) :: t1  ! d1^T S r0
   real (kind=double) :: t2  ! d2^T S r0
   real (kind=double) :: s11 ! d1^T S d1
   real (kind=double) :: s12 ! d1^T S d2
   real (kind=double) :: s22 ! d2^T S d2
   real (kind=double) :: det ! Determinant of the two equations.
   real (kind=double), allocatable, dimension (:) :: residual0 ! r0
   real (kind=double), allocatable, dimension (:) :: residual1 ! r1
   real (kind=double), allocatable, dimension (:) :: residual2 ! r2
   real (kind=double), allocatable, dimension (:) :: residualChange1 ! d1
   real (kind=double), allocatable, dimension (:) :: residualChange2 ! d2
   real (kind=double), allocatable, dimension (:) :: weightedColumn ! One
         ! column of the metric times one term of d1 or d2: work space for
         ! the sums that build the s and t numbers.

   ! Generate the potentials for the next iteration using the method D.G.
   !   Anderson, J. Assoc. Comp. Mach. 12, 547 (1965).

   ! The parameter here referred to as the feedbackLevel is called M by
   !   Anderson.  If M=0, the straight 'relaxed' iteration is used.  If M=2,
   !   the 2x2 determinant in anderson's method is checked.  If it is too
   !   small, the first order M=1 extrapolation is used instead.  M is
   !   effectively reduced to 0 or 1 if the iteration is 0, 1, or 2.

   vectorLength = size (used, 1)

   allocate (residual0       (vectorLength))
   allocate (residual1       (vectorLength))
   allocate (residual2       (vectorLength))
   allocate (residualChange1 (vectorLength))
   allocate (residualChange2 (vectorLength))
   allocate (weightedColumn  (vectorLength))

   ! Start from simple mixing: no share for either earlier iteration.
   theta1 = 0.0_double
   theta2 = 0.0_double
   if (feedbackLevel /= 0) then
      if (iteration > 1) then

         ! The residuals of the three iterations, and how the current one
         !   differs from each of the two earlier ones.
         residual0(:) = output(:,1) - used(:,1)
         residual1(:) = output(:,2) - used(:,2)
         residual2(:) = output(:,3) - used(:,3)
         residualChange1(:) = residual0(:) - residual1(:)
         residualChange2(:) = residual0(:) - residual2(:)

         ! Initialize the summation variables
         s11 = 0.0_double
         s12 = 0.0_double
         s22 = 0.0_double
         t1  = 0.0_double
         t2  = 0.0_double

         ! The cases for the first residual change are done first. Each pass
         !   of the loop takes one column of the metric, weights it by one
         !   term of d1, and adds its contribution to d1^T S d1 and to
         !   d1^T S r0.
         do j = 1, vectorLength
            weightedColumn(:) = metric(:,j) * residualChange1(j)
            s11 = s11 + sum(weightedColumn(:) * residualChange1(:))
            t1  = t1  + sum(weightedColumn(:) * residual0(:))
         enddo

         ! The cases for the second residual change are done second.
         do j = 1, vectorLength
            weightedColumn(:) = metric(:,j) * residualChange2(j)
            s12 = s12 + sum(weightedColumn(:) * residualChange1(:))
            s22 = s22 + sum(weightedColumn(:) * residualChange2(:))
            t2  = t2  + sum(weightedColumn(:) * residual0(:))
         enddo

         ! The answer when one earlier iteration is used.
         theta1 = t1/s11
         if (feedbackLevel /= 1) then
            if (iteration > 2) then

               ! Calculate the determinate.
               det = s11*s22 - s12*s12

               ! Solve the two equations if they are independent enough
               !   (see determinantLimit). Otherwise keep the answer for
               !   one earlier iteration, and count that this happened.
               if (det/(s11*s22) >= determinantLimit) then
                  theta1 = ( s22*t1 - s12*t2)/det
                  theta2 = (-s12*t1 + s11*t2)/det
               else
                  numFallBacks = numFallBacks + 1
               endif
            endif
         endif
      endif
   endif

   ! Form the next iteration: the combination of the used vectors and the
   !   combination of the output vectors, mixed simply.
   next(:) = &
         & (1.0_double - relaxFactor) * &
         & ((1.0_double-theta1-theta2)*used(:,1) + theta1*used(:,2) + &
         & theta2*used(:,3)) + &
         & relaxFactor * &
         & ((1.0_double-theta1-theta2)*output(:,1) + theta1*output(:,2) + &
         & theta2*output(:,3))

   deallocate (residual0)
   deallocate (residual1)
   deallocate (residual2)
   deallocate (residualChange1)
   deallocate (residualChange2)
   deallocate (weightedColumn)

end subroutine mixChannelAnderson


! Release the history. Called once, when the SCF cycle is over. Calling it
!   when there is no history (no iteration was ever mixed) does nothing. A
!   call of mixPotential after this one starts a new history from nothing.
subroutine cleanUpSCFMixing

   ! Make sure that no funny variables are defined.
   implicit none

   if (allocated (usedHistory)) then
      deallocate (usedHistory)
      deallocate (outputHistory)
   endif

end subroutine cleanUpSCFMixing


! ==========================================================================
! INACTIVE CODE, KEPT ON PURPOSE. Nothing between the "#if 0" line below and
!   the "#endif" line that answers it is compiled. The explanation of the
!   method of D. G. Anderson that these subroutines were written from is at
!   the head of this file, where it serves the live subroutines above too.
!
! This section holds, in order:
!
!!   1. blendPotentialsSCF: Anderson's method for a history of any depth
!!      (feedbackLevel earlier iterations). When its equations become
!!      ill-conditioned it falls back to a shallower depth by itself.
!!   2. blendJointPotentials: the same, with the potentials of the two
!!      spin directions mixed together as one long vector, so that one set
!!      of mixing proportions serves both.
!!   3. "What the caller must supply": the statements that once stood in
!!      makeSCFPot (potentialUpdate.F90) to declare, fill, pass and release
!!      the history of potentials that these two subroutines work on.
!
! The live mixChannelAnderson is the same method with the depth fixed at two
!   earlier iterations and the two spin directions mixed separately. These
!   more general forms are kept because the work on the convergence of the
!   SCF cycle is meant to return to them. They never reached working form,
!   and they have not been compiled since they were set aside: anyone who
!   brings one back to life must expect to repair it, not only to remove
!   the guard. They were written inside the engine's module for the update
!   of the potential, and still reach into the engine for their settings
!   and their metric ("use O_Potential", "use O_ElectroStatics"); the live
!   subroutines above are handed those as arguments instead.
! ==========================================================================

! This subroutine will take a parameter called the feedbackLevel, which is given
!   in the imago.dat input. The feedbackLevel represents the number M from
!   Anderson's paper. Also note, that usedPotCoeffs is equal to x and
!   guessedPotCoeffs is equal to y. Further, the indices are off by one. That
!   is, the 1 in usedPotCoeffs(:,1,:) refers to x^l, not x^l+1 or x^l-1.
!   Further, if a 2 were there, that would be understood as x^l-1. A 3 index
!   would be for x^l-2 etc.
#if 0
subroutine blendPotentialsSCF(firstTerm, numTerms, outCoeffs, inGuessedCoeffs,&
      & inUsedCoeffs, totalEnergyRecord)

   use O_Kinds
   use O_Potential, only: currIteration,feedbackLevel,relaxFactor
   use O_ElectroStatics, only: potAlphaOverlap
   use O_LAPACKDPOSVX

   implicit none

   ! Define the dummy variables that are passed to this function.
   integer, intent(in) :: firstTerm
   integer, intent(in) :: numTerms
   real (kind=double), dimension(:), intent(out) :: outCoeffs
   real (kind=double), dimension(:,:), intent(inout) :: inGuessedCoeffs
   real (kind=double), dimension(:,:), intent(inout) :: inUsedCoeffs
   real (kind=double), dimension(:), intent(inout) :: totalEnergyRecord
!   real (kind=double), dimension(:), intent(inout) :: convergenceRecord

   ! Define the local variables.
   integer :: info
   integer :: i,j,k
   integer :: maxFeedback
   real (kind=double), allocatable, dimension(:) :: theta ! The x from Ax=B.
   real (kind=double), allocatable, dimension(:) :: tempArray ! An intermediate
         ! array for constructing the final set of potential coefficients.
   real (kind=double), allocatable, dimension(:) :: solutions ! The B from Ax=B
   real (kind=double), allocatable, dimension(:,:) :: solutionsTemp ! The B as
         ! it must be passed to the LAPACK DPOSVX subroutine. (I.e. as a matrix
         ! with multiple right hand sides. In this case though, there is only
         ! one right hand side.) Note also that the dimension for solutionsTemp
         ! is determined by a loop index from maxFeedback down to one. It is
         ! not a constant feedbackLevel or maxFeedback. The idea is that if a
         ! higher degree solution fails, we will shift down to a lower degree
         ! one automatically.
   real (kind=double), allocatable, dimension(:,:) :: matrix ! The A from Ax=B
   real (kind=double), allocatable, dimension(:,:) :: matrixTemp ! The A as it
         ! must be passed to the LAPACK DPOSVX subroutine. It is basically the
         ! same as "matrix" except that the dimension is determined as for
         ! solutionsTemp above and for the same reasons.
   real (kind=double), allocatable, dimension(:,:) :: rl ! Difference between
         ! the actually used and the guessed potential coefficients for each of
         ! the feedbackLevel sets that are retained, plus the current iteration.
         ! Thus, the first index is numTerms and the second is feedbackLevel+1.
   real (kind=double), allocatable, dimension(:,:) :: drl ! Differences
         ! between the first rl and the other rl arrays. The first index is
         ! numTerms and the second is feedbackLevel. (The +1 is not needed here
         ! because we don't need a difference between the current set (first rl)
         ! and itself.)

   ! Determine the maximum amount of feedback that is possible (a function of
   !   the currIteration number) or desired (a function of feedbackLevel). A
   !   certain number of iterations must pass before a particular feebackLevel
   !   can be used. For example is the desired feedbackLevel is 2, then at least
   !   two iterations must complete before we will have 2 prior sets of data to
   !   use for feedback. (Thus we must *be on* iteration #3 before a
   !   feedbackLevel of two can become active.)
   maxFeedback = min(feedbackLevel,currIteration-1)
!write (20,*) "feedback",feedbackLevel,currIteration,maxFeedback

!   ! Find the energetically worst iteration and copy the last iteration over it
!   !   so as to save the iteration in the last index from being shifted out if
!   !   it is better than the worst. Obviously, if the last is also the worst,
!   !   then it will just be copied over itself and then shifted out.
!   ! Don't forget to copy the energy as well.
!   if (currIteration > feedbackLevel) then
!      worstEnergyIndex = maxloc(totalEnergyRecord(1:maxFeedback+2))
!      if (worstEnergyIndex(1) == 1) then
!         do i = 1, potDim
!            inUsedCoeffs(i,1) = sum(inUsedCoeffs(i,2:maxFeedback+1)) &
!                  & / (real(maxFeedback+1,double))
!            inGuessedCoeffs(i,1) = sum(inGuessedCoeffs(i,2:maxFeedback+1)) &
!                  & / (real(maxFeedback+1,double))
!            totalEnergyRecord(1) = sum(totalEnergyRecord(2:maxFeedback+2)) &
!                  & / (real(maxFeedback+1,double))
!         enddo
!      endif
!   endif

   ! Allocate space for the operating data structures.
   allocate (tempArray(numTerms))
   allocate (theta(maxFeedback+1)) ! The first index is special (1-sum(others)).
   allocate (rl(numTerms,maxFeedback+1)) ! +1 to hold the current iteration.
   if (maxFeedback > 0) then
      allocate (drl(numTerms,maxFeedback)) ! No +1 needed.
   endif

   ! Initialize all of the operating parameters that are needed for the
   !   algorithm.

   ! In the event that we don't do any feedback we need to initialize theta
   !   to 1. (If there is no feedback then theta in an array of length 1.)
   theta(:) = 0.0_double
   theta(1) = 1.0_double ! Initialized to 1.

   ! Compute the difference between the guessed and actually used potential
   !   coefficients for the current iteration and every level of feedback. We
   !   can call these deltas.
   do i = 1, maxFeedback+1
      rl(:,i) = (inGuessedCoeffs(:,i) - inUsedCoeffs(:,i))
!write (20,*) "rl i=",i
!write (20,*) rl(:,i)
   enddo

   ! Compute the difference between the deltas from different iterations.
   !   Specifically, get the difference between the current delta (1) and
   !   each other delta.
   if (maxFeedback > 0) then
      do i = 1, maxFeedback
         drl(:,i) = rl(:,1) - rl(:,i+1)
      enddo
   endif

   ! If we are going to bother to do any accelerated convergence then we
   !   proceed. Otherwise we just skip to the step where we form the next
   !   iteration.
   if (maxFeedback /= 0) then

      ! Allocate space to hold the A matrix and B solutions in the largest
      !   case scenario.
      allocate (solutions(maxFeedback))
      allocate (solutionsTemp(maxFeedback,1))
      allocate (matrix(maxFeedback,maxFeedback))
      allocate (matrixTemp(maxFeedback,maxFeedback))

      ! Initialize the matrix and solutions in preparation for accumulation.
      matrix(:,:) = 0.0_double
      solutions(:) = 0.0_double
      tempArray(:) = 0.0_double

      ! Assemble the system of linear equations for Ax=B. For A, we only need
      !   to compute the upper triangle. (The variables we have are A=matrix,
      !   B=solutions.)
!write (20,*) "potAlphaOverlap"
!write (20,*) potAlphaOverlap
      do i = 1, maxFeedback
!write (20,*) "drl i=",i
!write (20,*) drl(:,i)
         do j = 1, i
            do k = firstTerm, firstTerm+numTerms-1
               tempArray(1:numTerms) = potAlphaOverlap(firstTerm:numTerms,k) &
                     & * drl(k-firstTerm+1,i)
               matrix(j,i) = matrix(j,i) + sum(tempArray(1:numTerms) &
                     & * drl(1:numTerms,j))
               if (j == 1) then
                  solutions(i) = solutions(i) + sum(tempArray(1:numTerms) &
                        & * rl(1:numTerms,1))
               endif
            enddo
         enddo
      enddo

      ! Work backwards from the most feedback to the least. With each
      !   iteration we will assemble the A and B from Ax=B. On the first
      !   iteration we will compute the maximum possible feedback. However,
      !   we recognize from the D.G. Anderson paper (554-556) that as the
      !   feedbackLevel is increased there is a greater chance that the
      !   system of linear equations will become ill conditioned (and thus
      !   singular). When we compute the DPOSVX solution we check if there
      !   are any errors
      do i = maxFeedback, 1, -1

         ! Copy the actual matrix A and solutions B into temporary data
         !   structures because the originals will be destroyed within the
         !   dposvx subroutine.
         matrixTemp(:,:) = matrix(:,:)
         solutionsTemp(:,1) = solutions(:)

         ! Solve the system of linear equations Ax=B.
         call solveDPOSVX(i,1,matrixTemp(1:i,1:i),i,solutionsTemp(1:i,1),&
               & info)

         ! Determine if the solution is acceptable. If not, then we cycle to
         !   a lower degree attempt and try again. If we are at the last
         !   chance and we still get an error, then we die and complain.
         if (info /= 0) then
            if (i == 1) then
               write (20,*) "Failed to solve DPOSVX for potential blending."
               write (20,*) "This was the last chance. Stopping."
               write (20,*) "matrix:",matrix(1,1)
               write (20,*) "solutions:",solutions(1)
               stop
            else
               write (20,*) "Failed to solve DPOSVX for potential blending."
               write (20,*) "Trying again with fewer feedback terms."
               write (20,*) "Current feedback term was:",i
               write (20,*) "matrix:",matrix(1:i,1:i)
               write (20,*) "solutions:",solutions(1:i)
            endif
            cycle
         endif

         ! Copy the results into the theta array taking note that the first
         !   index of theta is special. It will be used for
         !   1.0-sum(other_theta_values).
         theta(:) = 0.0_double
         theta(1) = 1.0_double - sum(solutionsTemp(1:i,1))
         theta(2:i+1) = solutionsTemp(1:i,1)

         ! If any solution was successfully obtained that is all we need and
         !   we can skip out of the rest of this loop.
         exit
      enddo

      ! Deallocate the data structures for the linear equation problem.
      deallocate (matrix)
      deallocate (matrixTemp)
      deallocate (solutions)
      deallocate (solutionsTemp)
   endif ! if (maxFeedback /= 0)

   ! Form the potential coefficients for the next iteration.

   ! Use a temp array to collect the contribution from all usedPotCoeffs of
   !   each feedback level and the current iteration. Note that theta(1) is
   !   special and that the other theta values were computed from the system
   !   of linear equations.
   tempArray(:) = 0.0_double
   do i = 1, maxFeedback+1
      tempArray(:) = tempArray(:) + theta(i)*inUsedCoeffs(:,i)
   enddo
   outCoeffs(:) = (1.0_double - relaxFactor) * tempArray(:)

   tempArray(:) = 0.0_double
   do i = 1, maxFeedback+1
      tempArray(:) = tempArray(:) + theta(i)*inGuessedCoeffs(:,i)
   enddo
   outCoeffs(:) = outCoeffs(:) + relaxFactor * tempArray(:)

!   ! Find the energetically worst iteration and copy the last iteration over it
!   !   so as to save the iteration in the last index from being shifted out if
!   !   it is better than the worst. Obviously, if the last is also the worst,
!   !   then it will just be copied over itself and then shifted out. Don't
!   !   forget to copy the energy as well.
!   if (currIteration > feedbackLevel) then
!      inUsedCoeffs(:,worstEnergyIndex(1)) = inUsedCoeffs(:,maxFeedback+1)
!      inGuessedCoeffs(:,worstEnergyIndex(1)) = inGuessedCoeffs(:,maxFeedback+1)
!      totalEnergyRecord(worstEnergyIndex(1)) = totalEnergyRecord(maxFeedback+2)
!   endif

   ! Progressively shift the oldest iterations out by replacing them with an
   !   earlier iteration. (Note that this will do a bit more work than needed
   !   during the first few SCF cycles, but then it will work fine.
   do i = feedbackLevel, 1, -1
      inUsedCoeffs(:,i+1) = inUsedCoeffs(:,i)
      inGuessedCoeffs(:,i+1) = inGuessedCoeffs(:,i)
   enddo
!   do i = feedbackLevel, 1, -1
!      inUsedCoeffs(:,i+1) = inUsedCoeffs(:,i)
!      inGuessedCoeffs(:,i+1) = inGuessedCoeffs(:,i)
!      totalEnergyRecord(i+2) = totalEnergyRecord(i+1)
!   enddo
!   totalEnergyRecord(2) = totalEnergyRecord(1)

!   ! Progressively shift the energetically worse iterations out by replacing
!   !   them with energetically more favorable iterations.
!   do i = 1, feedbackLevel+1
!      if (totalEnergy < totalEnergyRecord(i)) then
!         do j = feedbackLevel, i, -1
!            totalEnergyRecord(j+1) = totalEnergyRecord(j)
!            inUsedCoeffs(:,j+1)    = inUsedCoeffs(:,j)
!            inGuessedCoeffs(:,j+1) = inGuessedCoeffs(:,j)
!         enddo
!         totalEnergyRecord(i) = totalEnergy
!         exit
!      endif
!   enddo

   ! Deallocate space for the operating data structures of the algorithm.
   if (maxFeedback > 0) then
      deallocate (drl)
   endif
   deallocate (rl)
   deallocate (theta)
   deallocate (tempArray)
!   deallocate (totalEnergyPercentage)
!   deallocate (convergencePercentage)
!   deallocate (percentageAverage)
!   deallocate (weightFactor)

end subroutine blendPotentialsSCF

subroutine blendJointPotentials(firstTerm, numJointTerms, outCoeffs,&
!      & inGuessedCoeffs, inUsedCoeffs)
      & inGuessedCoeffs, inUsedCoeffs, totalEnergyRecord)

   use O_Kinds
   use O_Potential, only: currIteration, feedbackLevel, relaxFactor
   use O_ElectroStatics, only: potAlphaOverlap
   use O_LAPACKDPOSVX

   implicit none

   ! Define the dummy variables that are passed to this function.
   integer, intent(in) :: firstTerm
   integer, intent(in) :: numJointTerms
   real (kind=double), dimension(:), intent(out) :: outCoeffs
   real (kind=double), dimension(:,:), intent(inout) :: inGuessedCoeffs
   real (kind=double), dimension(:,:), intent(inout) :: inUsedCoeffs
   real (kind=double), dimension(:), intent(inout) :: totalEnergyRecord

   ! Define the local variables.
   integer :: info
   integer :: j,k,l
   integer :: maxFeedback
   real (kind=double), allocatable, dimension(:) :: theta ! The x from Ax=B.
   real (kind=double), allocatable, dimension(:) :: tempArray ! An intermediate
         ! array for constructing the set of linear equations.
   real (kind=double), allocatable, dimension(:) :: tempJointArray ! An
         ! intermediate array for constructing the final set of potential
         ! coefficients.
   real (kind=double), allocatable, dimension(:) :: solutions ! The B from Ax=B
   real (kind=double), allocatable, dimension(:,:) :: solutionsTemp ! The B as
         ! it must be passed to the LAPACK DPOSVX subroutine. (I.e. as a matrix
         ! with multiple right hand sides. In this case though, there is only
         ! one right hand side.) Note also that the dimension for solutionsTemp
         ! is determined by a loop index from maxFeedback down to one. It is
         ! not a constant feedbackLevel or maxFeedback. The idea is that if a
         ! higher degree solution fails, we will shift down to a lower degree
         ! one automatically.
   real (kind=double), allocatable, dimension(:,:) :: matrix ! The A from Ax=B
   real (kind=double), allocatable, dimension(:,:) :: matrixTemp ! The A as it
         ! must be passed to the LAPACK DPOSVX subroutine. It is basically the
         ! same as "matrix" except that the dimension is determined as for
         ! solutionsTemp above and for the same reasons.
   real (kind=double), allocatable, dimension(:,:) :: rl ! Difference between
         ! the actually used and the guessed potential coefficients for each of
         ! the feedbackLevel sets that are retained, plus the current iteration.
         ! Thus, the first index is numJointTerms and the second is
         ! feedbackLevel+1.
   real (kind=double), allocatable, dimension(:,:) :: drl ! Differences
         ! between the first rl and the other rl arrays. The first index is
         ! numJointTerms and the second is feedbackLevel. (The +1 is not needed
         ! here because we don't need a difference between the current set
         ! (first rl) and itself.)

   ! Determine the maximum amount of feedback that is possible (a function of
   !   the currIteration number) or desired (a function of feedbackLevel). A
   !   certain number of iterations must pass before a particular feebackLevel
   !   can be used. For example is the desired feedbackLevel is 2, then at least
   !   two iterations must complete before we will have 2 prior sets of data to
   !   use for feedback. (Thus we must *be on* iteration #3 before a
   !   feedbackLevel of two can become active.)
   maxFeedback = min(feedbackLevel,currIteration-1)

   ! Allocate space for the operating data structures.
   allocate (tempArray(numJointTerms/2))
   allocate (tempJointArray(numJointTerms))
   allocate (theta(maxFeedback+1)) ! The first index is special (1-sum(others)).
   allocate (rl(numJointTerms,maxFeedback+1)) ! +1 to hold current iteration.
   if (maxFeedback > 0) then
      allocate (drl(numJointTerms,maxFeedback)) ! No +1 needed.
   endif

   ! Initialize all of the operating parameters that are needed for the
   !   algorithm.

   ! In the event that we don't do any feedback we need to initialize theta
   !   to 1. (If there is no feedback then theta in an array of length 1.)
   theta(:) = 0.0_double
   theta(1) = 1.0_double ! Initialized to 1.

   ! Compute the difference between the guessed and actually used potential
   !   coefficients for the current iteration and every level of feedback. We
   !   can call these deltas.
   do j = 1, maxFeedback+1
      rl(:,j) = inGuessedCoeffs(:,j) - inUsedCoeffs(:,j)
   enddo

   ! Compute the difference between the deltas from different iterations.
   !   Specifically, get the difference between the current delta (1) and
   !   each other delta.
   if (maxFeedback > 0) then
      do j = 1, maxFeedback
         drl(:,j) = rl(:,1) - rl(:,j+1)
      enddo
   endif

   ! If we are going to bother to do any accelerated convergence then we
   !   proceed. Otherwise we just skip to the step where we form the next
   !   iteration.
   if (maxFeedback /= 0) then

      ! Allocate space to hold the A matrix and B solutions in the largest
      !   case scenario.
      allocate (solutions(maxFeedback))
      allocate (solutionsTemp(maxFeedback,1))
      allocate (matrix(maxFeedback,maxFeedback))
      allocate (matrixTemp(maxFeedback,maxFeedback))

      ! Initialize the matrix and solutions in preparation for accumulation.
      matrix(:,:) = 0.0_double
      solutions(:) = 0.0_double

      ! Assemble the system of linear equations for Ax=B. For A, we only need
      !   to compute the upper triangle.
      do j = 1, maxFeedback
         do k = 1, j
            do l = firstTerm, firstTerm+numJointTerms/2-1
               tempArray(:) = potAlphaOverlap(:,l)*drl(l-firstTerm+1,j)
               matrix(k,j) = matrix(k,j) + sum(tempArray(:) * &
                     & drl(firstTerm:numJointTerms/2,k))
               if (k == 1) then
                  solutions(j) = solutions(j) + sum(tempArray(:) * &
                        & rl(firstTerm:numJointTerms/2,1))
               endif
            enddo
            do l = firstTerm, firstTerm+numJointTerms/2-1
               tempArray(:) = potAlphaOverlap(:,l)*drl(l+numJointTerms/2,j)
               matrix(k,j) = matrix(k,j) + sum(tempArray(:) * &
                     & drl(numJointTerms/2+1:numJointTerms,k))
               if (k == 1) then
                  solutions(j) = solutions(j) + sum(tempArray(:) * &
                        & rl(numJointTerms/2+1:numJointTerms,1))
               endif
            enddo
         enddo
      enddo

      ! Work backwards from the most feedback to the least. With each
      !   iteration we will assemble the A and B from Ax=B. On the first
      !   iteration we will compute the maximum possible feedback. However,
      !   we recognize from the D.G. Anderson paper (554-556) that as the
      !   feedbackLevel is increased there is a greater chance that the
      !   system of linear equations will become ill conditioned (and thus
      !   singular). When we compute the DPOSVX solution we check if there
      !   are any errors.
      do j = maxFeedback, 1, -1

         ! Copy the actual matrix A and solutions B into temporary data
         !   structures because the originals will be destroyed within the
         !   dposvx subroutine.
         matrixTemp(:,:) = matrix(:,:)
         solutionsTemp(:,1) = solutions(:)
!write (20,*) "matrixTemp"
!write (20,*) matrixTemp(1:j,1:j)
!write (20,*) "solutionsTemp"
!write (20,*) solutionsTemp(1:j,1)

         ! Solve the system of linear equations Ax=B.
         call solveDPOSVX(j,1,matrixTemp(1:j,1:j),j,solutionsTemp(1:j,1),&
               & info)

         ! Determine if the solution is acceptable. If not, then we cycle to
         !   a lower degree attempt and try again. If we are at the last
         !   chance and we still get an error, then we die and complain.
         if (info /= 0) then
            if (j == 1) then
               write (20,*) "Failed to solve DPOSVX for potential blending."
               write (20,*) "This was the last chance. Stopping."
               write (20,*) "matrix:",matrix(1,1)
               write (20,*) "solutions:",solutions(1)
               stop
            else
               write (20,*) "Failed to solve DPOSVX for potential blending."
               write (20,*) "Trying again with fewer feedback terms."
               write (20,*) "Current feedback term was:",j
               write (20,*) "matrix:",matrix(1:j,1:j)
               write (20,*) "solutions:",solutions(1:j)
            endif
            cycle
         endif

         ! Copy the results into the theta array taking note that the first
         !   index of theta is special. It will be used for
         !   1.0-sum(other_theta_values).
         theta(:) = 0.0_double
         theta(1) = 1.0_double - sum(solutionsTemp(1:j,1))
         theta(2:j+1) = solutionsTemp(1:j,1)

         ! If any solution was successfully obtained that is all we need and
         !   we can skip out of the rest of this loop.
         exit
      enddo

      ! Deallocate the data structures for the linear equation problem.
      deallocate (matrix)
      deallocate (matrixTemp)
      deallocate (solutions)
      deallocate (solutionsTemp)
   endif ! if (maxFeedback /= 0)

   ! Form the potential coefficients for the next iteration.

   ! Use a temp array to collect the contribution from all usedPotCoeffs of
   !   each feedback level and the current iteration. Note that theta(1) is
   !   special and that the other theta values were computed from the system
   !   of linear equations.
   tempJointArray(:) = 0.0_double
   do j = 1, maxFeedback+1
      tempJointArray(:) = tempJointArray(:) + theta(j)*inUsedCoeffs(:,j)
   enddo
   outCoeffs(:) = (1.0_double - relaxFactor) * tempJointArray(:)

   tempJointArray(:) = 0.0_double
   do j = 1, maxFeedback+1
      tempJointArray(:) = tempJointArray(:) + theta(j)*inGuessedCoeffs(:,j)
   enddo
   outCoeffs(:) = outCoeffs(:) + relaxFactor * tempJointArray(:)

   ! Progressively shift the oldest iterations out by replacing them with an
   !   earlier (lower middle index) iteration.
   do j = feedbackLevel, 1, -1
      inUsedCoeffs(:,j+1) = inUsedCoeffs(:,j)
      inGuessedCoeffs(:,j+1) = inGuessedCoeffs(:,j)
      totalEnergyRecord(j+1) = totalEnergyRecord(j)
   enddo

   ! Deallocate space for the operating data structures of the algorithm.
   if (maxFeedback > 0) then
      deallocate (drl)
   endif
   deallocate (rl)
   deallocate (theta)
   deallocate (tempArray)
   deallocate (tempJointArray)

end subroutine blendJointPotentials


! --------------------------------------------------------------------------
! WHAT THE CALLER MUST SUPPLY. The two subroutines above do not keep the
!   history of potentials themselves: they are handed it. usedPotCoeffs is
!   Anderson's x (the potential each iteration started from) and
!   guessedPotCoeffs is his y (the potential each iteration produced), for
!   the current iteration and for feedbackLevel earlier ones. What follows
!   is the text that declared, filled, passed and released that history. It
!   stood in the data of the module O_PotentialUpdate, in its subroutine
!   makeSCFPot and in its clean-up subroutine (potentialUpdate.F90).
!   Each piece is given as it stood, with the comment marks it had; the note
!   above each says where it belongs.
! --------------------------------------------------------------------------

! (a) The history itself. These are module data: they must outlive one call
!   of makeSCFPot, so they are declared at the head of the module.
   ! Define variables used to update the solid state potential. These arrays are
   !   retained across all SCF iterations.
   real (kind=double), allocatable, dimension (:) :: convergenceRecord
   real (kind=double), allocatable, dimension (:,:) :: totalEnergyRecord
   real (kind=double), allocatable, dimension (:,:,:) :: usedPotCoeffs ! Holds
         ! the currently used potential coefficients along with previous sets
         ! of used coefficients equal to the given feedbackLevel+1. The first
         ! index is potDim, the second is feedbackLevel+1 and the last is spin.
         ! Note that the +1 arises because we need to hold the *current* plus
         ! feedbackLevel number previous iterations.
   real (kind=double), allocatable, dimension (:,:,:) :: guessedPotCoeffs !
         ! Holds the currently guessed potential coefficients along with
         ! previous sets of guessed coefficients equal to the given
         ! feedbackLevel+1. The first index is potDim, the second is
         ! feedbackLevel+1 and the last is spin. Note that the +1 arises
         ! because we need to hold the *current* plus feedbackLevel number
         ! previous iterations.

   real (kind=double), allocatable, dimension (:,:)   :: tempPotCoeffs
   real (kind=double), allocatable, dimension (:,:,:) :: tempGuessedPotCoeffs
   real (kind=double), allocatable, dimension (:,:,:) :: tempUsedPotCoeffs

! (b) Allocating the history and filling every place of it with the first
!   iteration's potentials. Done once, in the first SCF iteration, at the
!   place where the live code makes usedHistory and outputHistory (in
!   mixPotential above).
! In (b) and (d), "elecStatPot(:,1) + elecStatPot(:,2)" is the fitted
!   electrostatic potential, which makeSCFPot holds as
!   elecStat%fittedRealSpace + elecStat%fittedResidual, and
!   "exchCorrPot(:,i)" is the fitted exchange-correlation potential of
!   spin direction i. The sum of the three is the output potential that
!   formOutputPot of makeSCFPot forms (outputPot), which is what a revived
!   form of these statements would be handed.
   ! Note importantly, that the indices for usedPotCoeffs and guessedPotCoeffs
   !   in the second array index are one higher than the numbers expressed in
   !   the Anderson paper. That is, index 1 is for x^l+0 and index 2 is for
   !   x^l-1 and index 3 is for x^l-2, etc.
!   if (.not. allocated(usedPotCoeffs)) then
!      allocate (convergenceRecord(feedbackLevel+1))
!      allocate (totalEnergyRecord(feedbackLevel+2,spin))
!      convergenceRecord(:) = 100000.0_double ! Some large number
!      totalEnergyRecord(:,:) = 0.0_double
!
!      allocate (usedPotCoeffs(potDim,feedbackLevel+1,spin)) ! Anderson's x
!      allocate (guessedPotCoeffs(potDim,feedbackLevel+1,spin)) ! Anderson's y
!
!      allocate (tempPotCoeffs(potDim,spin))
!      allocate (tempGuessedPotCoeffs(potDim,feedbackLevel+1,spin))
!      allocate (tempUsedPotCoeffs(potDim,feedbackLevel+1,spin))
!
!      do i = 1, spin
!         do j = 1, feedbackLevel+1
!            usedPotCoeffs(:,j,i) = potCoeffs(:,i)
!            guessedPotCoeffs(:,j,i) = elecStatPot(:,1) + elecStatPot(:,2) &
!                  & + exchCorrPot(:,i)
!         enddo
!      enddo
!   endif

! (c) Recording the total energy of the current iteration. Done in every
!   iteration once the total energy is known. blendJointPotentials moves
!   this record along with the history; blendPotentialsSCF receives it and
!   does not read it.
!if (spin == 1) then
!   totalEnergyRecord(1,:) = totalEnergy
!else
!   totalEnergyRecord(1,:) = totalEnergySpin(:)
!endif

! (d) Putting the current iteration's potentials in the first place of the
!   history. Done in every iteration, inside a loop over the spin directions
!   (i), at the place where the live code fills usedPot and outputPot (in
!   formOutputPot of makeSCFPot).
!         usedPotCoeffs(:,1,i) = potCoeffs(:,i) ! Anderson's x^l
!         guessedPotCoeffs(:,1,i) = elecStatPot(:,1) + elecStatPot(:,2) &
!               & + exchCorrPot(:,i) ! Anderson's y^l

! (e) The plain use: each spin direction mixed by itself. This stood where
!   makeSCFPot mixes, in place of the live loop over the channels (in
!   mixPotential above).
   ! At this point we must determine what potential coefficients to use during
   !   the next iteration. The D.G. Anderson method implemented in the
   !   blendPotentials subroutine may be used.

   ! Blend the currently used potential, the current guess, and (possibly) a set
   !   number of previous potential functions in an effort to accelerate the
   !   convergence while retaining smooth character to the convergence process.
   !do i = 1, spin
   !   call blendPotentialsSCF(1,potDim,potCoeffs(:,i),&
   !         & guessedPotCoeffs(:,:,i),usedPotCoeffs(:,:,i),&
   !         & totalEnergyRecord(:,i))
   !enddo

! (f) A second use, for a spin polarized calculation: the sum of the two
!   spin potentials (which is the potential of the total charge) and their
!   difference (which is the potential of the magnetization) are mixed
!   separately, and the two spin potentials are formed again from the
!   results.
!   if (spin == 1) then ! Do the simple spin non-polarized case.
!      call blendPotentialsSCF(1,potDim,potCoeffs(:,1),&
!            & guessedPotCoeffs(:,:,1), usedPotCoeffs(:,:,1),totalEnergyRecord)
!   else
!
!      tempGuessedPotCoeffs(:,:,1) = guessedPotCoeffs(:,:,1) &
!            & + guessedPotCoeffs(:,:,2)
!      tempGuessedPotCoeffs(:,:,2) = guessedPotCoeffs(:,:,1) &
!            & - guessedPotCoeffs(:,:,2)
!      tempUsedPotCoeffs(:,:,1) = usedPotCoeffs(:,:,1) &
!            & + usedPotCoeffs(:,:,2)
!      tempUsedPotCoeffs(:,:,2) = usedPotCoeffs(:,:,1) &
!            & - usedPotCoeffs(:,:,2)
!
!      do i = 1, spin
!         call blendPotentialsSCF(1,potDim,tempPotCoeffs(:,i),&
!               & tempGuessedPotCoeffs(:,:,i), tempUsedPotCoeffs(:,:,i),&
!               & totalEnergyRecord)
!      enddo
!
!      potCoeffs(:,1) = (tempPotCoeffs(:,1) + tempPotCoeffs(:,2))/2.0_double
!      potCoeffs(:,2) = (tempPotCoeffs(:,1) - tempPotCoeffs(:,2))/2.0_double
!      guessedPotCoeffs(:,:,1) = (tempGuessedPotCoeffs(:,:,1) &
!            & + tempGuessedPotCoeffs(:,:,2))/2.0_double
!      guessedPotCoeffs(:,:,2) = (tempGuessedPotCoeffs(:,:,1) &
!            & - tempGuessedPotCoeffs(:,:,2))/2.0_double
!      usedPotCoeffs(:,:,1) = (tempUsedPotCoeffs(:,:,1) &
!            & + tempUsedPotCoeffs(:,:,2))/2.0_double
!      usedPotCoeffs(:,:,2) = (tempUsedPotCoeffs(:,:,1) &
!            & - tempUsedPotCoeffs(:,:,2))/2.0_double
!   endif

! (g) A third use, for a spin polarized calculation: the two spin potentials
!   are laid end to end as one vector of twice the length and mixed in one
!   call of blendJointPotentials, then taken apart again. (The three "joint"
!   arrays are declared nowhere; they would be needed too.)
!   jointPotCoeffs(1:potDim)                   = potCoeffs(:,1)
!   jointPotCoeffs(potDim+1:potDim*2)          = potCoeffs(:,2)
!   jointGuessedPotCoeffs(1:potDim,:)          = guessedPotCoeffs(:,:,1)
!   jointGuessedPotCoeffs(potDim+1:potDim*2,:) = guessedPotCoeffs(:,:,2)
!   jointUsedPotCoeffs(1:potDim,:)             = usedPotCoeffs(:,:,1)
!   jointUsedPotCoeffs(potDim+1:potDim*2,:)    = usedPotCoeffs(:,:,2)
!
!   call blendJointPotentials(1,potDim*2,jointPotCoeffs(:),&
!         & jointGuessedPotCoeffs(:,:),jointUsedPotCoeffs(:,:),totalEnergyRecord)
!
!   ! Disassemble both spins into separate arrays.
!   potCoeffs(:,1)          = jointPotCoeffs(1:potDim)
!   potCoeffs(:,2)          = jointPotCoeffs(potDim+1:potDim*2)
!   guessedPotCoeffs(:,:,1) = jointGuessedPotCoeffs(1:potDim,:)
!   guessedPotCoeffs(:,:,2) = jointGuessedPotCoeffs(potDim+1:potDim*2,:)
!   usedPotCoeffs(:,:,1)    = jointUsedPotCoeffs(1:potDim,:)
!   usedPotCoeffs(:,:,2)    = jointUsedPotCoeffs(potDim+1:potDim*2,:)

! (h) Releasing the history. Done once, when the calculation is over, at the
!   place where the live code releases its own (cleanUpSCFMixing above).
!   if (allocated (usedPotCoeffs)) then
!      deallocate (usedPotCoeffs)
!      deallocate (guessedPotCoeffs)
!      deallocate (tempUsedPotCoeffs)
!      deallocate (tempGuessedPotCoeffs)
!      deallocate (tempPotCoeffs)
!   endif
#endif


end module O_SCFMixing
