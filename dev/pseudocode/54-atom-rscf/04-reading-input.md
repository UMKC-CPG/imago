### 54.4 Reading the input (`atomInput.f90`)

Open `atomRSCF.dat` as an old file and `atomRSCF.out` as a new one;
the program stops if the log exists, and before anything is computed
it stops if any other output file of 54.12 exists. A title line is
read with `readLabel`. The labelled values are read with `readData`
of `O_ReadDataSubs` (`readDataSerial.f90`, as in `basisContract`),
which echoes each to the log and stops on an unexpected label. All
are required, in this order:

    ELEMENT_NAME             one word
    ATOMIC_NUMBER            one real
    EQUATION                 one word
    NUCLEUS_MODEL            one word
    NUCLEAR_ALPHA            one real
    LIGHT_SPEED_FACTOR       one real
    BARE_NUCLEUS_TEST        one integer
    FUNCTIONAL               one word
    EXCHANGE_RELATIVISTIC    one integer
    SHELL_CHARGE             one real
    SHELL_RADIUS             one real
    RADIAL_GRID              three reals: R_max, A, B
    MAX_ITERATION            one integer
    CONVG_TOLERANCE          one real
    MIXING                   three reals: start, reduction, floor
    INITIAL_DENSITY_DECAY    one real
    FIT_SETTINGS             one integer and two reals
    NUM_ORBITALS             one integer

then `numInputOrbitals` lines read list-directed, each holding n, l,
the number of electrons, and the word `core` or `valence`.

Checks, each stopping with a message that names the label:

    atomicNumber > 0
    equation is "schroedinger", "scalar" or "dirac"
    nucleusModel is "point"
    nuclearAlpha >= 0
    lightSpeedFactor > 0
    bareNucleusTest is 0 or 1
    functionalName is one of the four names of 54.5
    exchangeRelativistic is 0 or 1, and 0 if "schroedinger"
    shellRadius > 0 if shellCharge /= 0
    gridMaxRadius > 0; gridPointsPerEfold > 0
    maxIteration >= 1; convgTolerance > 0
    0 < mixingFloor <= mixingStart <= 1; 0 < mixingReduction < 1
    initialDensityDecay > 0
    fitNumTerms >= 2; 0 < fitMinAlpha < fitMaxAlpha
    numInputOrbitals >= 1
    for each orbital: n >= 1; 0 <= l < n; l <= maxOrbitalAngMom;
       0 <= electrons <= 2 (2l + 1); the fourth word is one of two
    no (n, l) appears twice
    numElectrons > 0
    atomicNumber / lightSpeed < 1 for a relativistic equation
       (the power g of DESIGN 28.6 must be real)

l is limited to 3 because nothing later in the chain holds a g
orbital (ARCHITECTURE 17.3). The limit is one named parameter,
`maxOrbitalAngMom`, of `O_AtomRSCFData`; nothing in the solver
depends on its value. It is a limit on the l an orbital is labelled
by, which is that of its large component. The small component of a
`dirac` orbital has an angular part one unit of l away from the
large one (g-like for an f orbital with j = 7/2), but on the grid
it is only the second radial function Q, and no angular function of
it is ever formed here (DESIGN 28.12).

**Building the list of orbitals.** For "schroedinger" and "scalar"
one orbital for each input line, with kappa = 0 and twoJ = 0. For
"dirac", for each input line, using `kappaOf` and `numStatesOfKappa`
of `O_AtomicLabels`:

    if l > 0:   kappa = +l        electrons * l / (2l + 1)
    always:     kappa = -(l + 1)  electrons * (l + 1) / (2l + 1)

in that order, so that j = l - 1/2 comes first. The order of the
input lines is kept and is the order of every table written.

