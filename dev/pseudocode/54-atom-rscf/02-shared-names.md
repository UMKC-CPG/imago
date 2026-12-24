### 54.2 The shared names (`atomicPhysics.f90`)

Module `O_AtomicPhysics`. It uses `O_Kinds` and, from `O_Constants`,
`fineStructure`. Everything in it is public.

    equationSchroedinger = "schroedinger"
    equationScalar       = "scalar"
    equationDirac        = "dirac"
    equationDiracHighJ   = "dirac_high_j"
    nucleusPoint         = "point"

    function lightSpeedOf (lightSpeedFactor)
       return lightSpeedFactor * 1000 / fineStructure

`fineStructure` holds the fine-structure constant in units of
0.001, hence the 1000 (PSEUDOCODE 51.6).

**The change to `basisContract`.** The five character constants are
deleted from `O_ContractData`, which gains `use O_AtomicPhysics`;
because that module's names are public, every file that uses
`O_ContractData` still sees them and none of them changes. In
`contractInput.f90` the line that computes `lightSpeed` becomes
`lightSpeed = lightSpeedOf(lightSpeedFactor)`. `atomicPhysics.f90`
joins `ATOMIC_BASIS_SHARED_SOURCES`. The check is that
`src/tests/test_basis_contract.py` passes as before and that a
silicon `waveFn.dat` made before and after the change is the same
file.

`dirac_high_j` is a choice of `basisContract` alone. `atomRSCF`
refuses it (54.4): the potential for such a basis is that of a
`dirac` atom.

