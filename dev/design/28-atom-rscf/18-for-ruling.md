### 28.18 For the Programmer's Ruling

1. **Node counting in place of the matrix solver** (28.5). It
   departs from what was said in conversation on 2026-12-23, when
   the matrix solver was to be kept as the first stage. The cost is
   that an orbital that is not bound gets no energy at all.
2. **The functional of Vosko, Wilk and Nusair, for check 5 only**
   (28.14). The engine does not offer it, so it would be marked in
   the program and the record as a reference functional that no
   basis is to be made with. Without it there is no published table
   to compare the relativistic total energies against; checks 1 to
   4 would still stand.
3. **The engine's Ceperley-Alder correlation** (28.8; R42): to be
   confirmed or refuted against Perdew and Zunger's paper. DESIGN
   29.2 gives an argument that does not need the paper; the
   comparison itself is check 5 of DESIGN 29.9.
4. **The comments of the shared grid module** (`radialGrid.f90`).
   They say the meaning of the parameters is unknown. 28.4 could
   replace them, changing comments only and no statement. The module
   is shared with `atomSCF`, which is otherwise left alone.
5. **Every label required, no defaults in the program** (28.12).

RULED 2026-12-23, after the programmer read this section:

1. Node counting is used.
2. The functional of Vosko, Wilk and Nusair is added as a reference
   functional. The programmer intends to add it to the engine soon,
   at which point it stops being reference only.
3. The engine's Ceperley-Alder routines are being corrected
   (DESIGN 29).
4. The comments of `radialGrid.f90` are replaced by the description
   of 28.4.
5. Every label is required.

