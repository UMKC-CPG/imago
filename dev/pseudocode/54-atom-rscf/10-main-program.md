### 54.10 The main program (`atomRSCF.f90`)

    read and check the input                          (54.4)
    makeGrid                                          (54.6)
    fixedPotentials; startingDensity                  (54.9)
    electronPotential(startingDensity) -> elecPotIn
    mixingFactor = mixingStart; lastPotChange = huge

    for iteration = 1 .. maxIteration:
       for each orbital with electrons > 0: solveOrbital
          if it is not bound: write the log and the record, and
          stop with the message of DESIGN 28.6
       densityFromOrbitals
       electronPotential(radialDensity) -> elecPotOut
       potChange = largest |elecPotOut(i) - elecPotIn(i)|, i >= 2
       write the line of the log: iteration, potChange,
          mixingFactor, integratedCharge,
          integratedCharge - numElectrons
       write a progress mark to the terminal, as atomSCF does
       if bareNucleusTest == 1 or potChange < convgTolerance:
          converged = true; exit
       if potChange > lastPotChange:
          mixingFactor = max(mixingFloor,
                             mixingReduction * mixingFactor)
       elecPotIn = elecPotIn
                   + mixingFactor * (elecPotOut - elecPotIn)
       lastPotChange = potChange

    if converged:
       # The final pass: every orbital, in the potential the
       #   converged density makes.
       elecPotIn = elecPotOut
       for each orbital: solveOrbital
          (one with electrons that is not bound stops the program;
           one without is recorded as not bound)
       densityFromOrbitals; electronPotential -> elecPotOut
       totalEnergy                                    (54.9)
       measures                                       (54.11)
    write the log tables and the record               (54.12)
    if converged: write numericalRho.dat and
       numericalOrbitals.dat
    if converged and writePotential: write numericalPot.dat
    end with a return code that is not zero if not converged

The potential written is `elecPotIn` of the final pass, the one the
written orbitals were solved in.

The program takes no command-line argument.

