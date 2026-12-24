### 28.10 The Total Energy

    E_total = sum over k of w_k E_k
              - (1/2) integral of n V_H
              - integral of n v_xc
              + integral of n e_xc

The first term already holds the attraction of the nucleus and of
the shell, the electrons' repulsion counted twice, and v_xc; the
others remove the double counting and replace v_xc by the energy.
The four terms and their sum go in the log and the record. The total
energy is not handed to any later step. It is there because it is
the number published tables give (check 5 of 28.14).

`atomSCF` also prints each orbital's kinetic and potential energy
and a test of the virial theorem. The two orbital energies are kept
for `schroedinger` and left out for the other two. The virial test
is not carried over (amended 2026-12-23): it needs the correlation
part of the energy and of the potential on their own, and a
functional written to the contract of ARCHITECTURE 18.2 returns
exchange and correlation together.

