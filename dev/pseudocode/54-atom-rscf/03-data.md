### 54.3 Data (`atomData.f90`)

Module `O_AtomRSCFData`. Names follow `O_ContractData` where the
meaning is the same.

    # Units and file names.
    inputUnit, logUnit, potUnit, rhoUnit, orbUnit, recordUnit
    "atomRSCF.dat", "atomRSCF.out", "numericalPot.dat",
    "numericalRho.dat", "numericalOrbitals.dat", "atomRSCF.toml"

    # Input, in the order it is read (54.4).
    elementName, atomicNumber
    equation, nucleusModel, nuclearAlpha
    lightSpeedFactor, bareNucleusTest
    functionalName, exchangeRelativistic
    shellCharge, shellRadius
    gridMaxRadius, gridInnerFineness, gridPointsPerEfold
    maxIteration, convgTolerance
    mixingStart, mixingReduction, mixingFloor
    initialDensityDecay
    fitNumTerms, fitMinAlpha, fitMaxAlpha
    numInputOrbitals
    inputQNn(:), inputQNl(:), inputElectrons(:), inputIsCore(:)

    # Derived.
    lightSpeed
    numElectrons            # sum of inputElectrons
    numSpin = 1             # the one value of this version
    writePotential          # false if lightSpeedFactor /= 1 or
                            #   bareNucleusTest == 1

    # Numbers of the method. Named parameters with a comment each;
    #   they are not physics and are not input.
    startShrink      = 1e-6   # 54.8, where the starting forms hold
    startLogStep     = 0.005  # 54.8, step in ln(r) of the start
    tailExponent     = 40     # 54.8, practical infinity
    minTailPoints    = 8      # 54.8, room for the inward start
    minTurnPoint     = 10     # 54.8, smallest usable turning point
    energyCeiling    = -1e-9  # 54.8, upper end of every bracket
    energyTolerance  = 1e-12  # 54.8, relative, on one orbital
    maxOrbitalTrials = 200    # 54.8
    maxOrbitalAngMom = 3      # 54.4, largest l of a listed orbital

    # One entry for each orbital that is solved (54.4).
    type orbital
       n, l
       kappa                # 0 unless the equation is "dirac"
       twoJ                 # twice j; 0 unless "dirac"
       electrons
       isCore
       energy
       hasEnergy            # false until first solved
       isBound
       practicalInfinity    # index; 54.8
       cutByGrid            # true if practical infinity is the
                            #   last grid point
       largeFn(:)           # P at every point
       secondFn(:)          # Q or G at every point
       probability(:)       # 28.2, at every point
       # the measures of 54.11
       numNodes, nodeRadii(:)
       peakRadius, meanRadius, rmsRadius
       radius50, radius90, radius99
       smallWeight
    orbitals(:), numOrbitals

    # On the grid. The second index is the spin direction.
    radialDensity(:, numSpin)       # n(r)
    coreDensity(:), valeDensity(:)
    nucleusPot(:), shellPot(:)
    hartreePot(:)
    xcPot(:, numSpin), xcEnergy(:)  # v_xc and e_xc
    elecPotIn(:, numSpin)           # V_H + v_xc that orbitals feel
    elecPotOut(:, numSpin)          # the same, from their density

    # Progress and results.
    iteration, converged, mixingFactor
    potChange, lastPotChange
    integratedCharge
    energyEigenSum, energyHartree, energyXCPot, energyXC,
    energyTotal

