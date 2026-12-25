### 28.8 The Functionals

**The interface.** One routine takes the name of the functional,
whether the relativistic correction to exchange is on, and the
density rho at one point; it returns e_xc, the exchange-correlation
energy for each electron, and v_xc, the potential. Nothing else in
the program knows which functional is in use. Each functional
behind it is written to the contract of ARCHITECTURE 18.2 (the
density and the spin difference in; the energy and the potential of
each spin direction out), with the spin difference always zero in
this version, so that a functional can later move into the shared
module of ARCHITECTURE 18 without a change to its arguments. A
functional that needs the gradient of the density (`pbe`), the
functionals of `libxc`, and functionals of Imago's own are later
additions behind this interface (ARCHITECTURE 17.6; TODO R39).

**The names are those of `xc_code.dat`** (R36). The first version
offers the three that do not use the gradient:

| Name | Correlation |
| --- | --- |
| `wigner` | Wigner 1934 |
| `ceperley-alder` | Ceperley and Alder 1980; fit of Perdew and Zunger 1981 |
| `hedin-lundqvist` | Hedin and Lundqvist 1971 |

**A fourth, for reference only** (ruled 2026-12-23):
`vosko-wilk-nusair`, the fit of Vosko, Wilk and Nusair (1980) to
the same Ceperley-Alder energies, in the form for equal spin
populations. It is the functional of the published tables of check
5 (28.14). The engine does not offer it yet, so it is not in
`xc_code.dat`; the record marks a run made with it as
`reference_only`, and the driver is to refuse it for a basis until
the engine has it. Its formula, with x = sqrt(r_s),
X(x) = x^2 + b x + c and Q = sqrt(4 c - b^2):

    e_c = A { ln(x^2 / X(x)) + (2 b / Q) atan(Q / (2x + b))
              - (b x0 / X(x0)) [ ln((x - x0)^2 / X(x))
                + (2 (b + 2 x0) / Q) atan(Q / (2x + b)) ] }
    v_c = e_c - (x / 6) de_c/dx
    A = 0.0310907, x0 = -0.10498, b = 3.72744, c = 12.9352

(The symbol c is the constant of the fit here, not the speed of
light.) *These constants are written from memory and are to be
compared with the paper before the functional is used; the tests
of the pseudocode check that v_c is the derivative the formula
implies and that the published energies are reproduced, which a
wrong constant would not survive.*

**The formulas,** in Hartree, with the density parameter
r_s = (3 / (4 pi rho))^(1/3):

    exchange (all three):
      e_x = -(3/4) (3/pi)^(1/3) rho^(1/3) = -0.458165 / r_s
      v_x = (4/3) e_x

    wigner:
      e_c = -0.44 / (r_s + 7.8)
      v_c = -0.44 (4 r_s / 3 + 7.8) / (r_s + 7.8)^2

    hedin-lundqvist, with x = r_s / 21:
      e_c = -0.0225 [ (1 + x^3) ln(1 + 1/x) + x/2 - x^2 - 1/3 ]
      v_c = -0.0225 ln(1 + 1/x)

    ceperley-alder, r_s >= 1:
      e_c = g / (1 + b1 sqrt(r_s) + b2 r_s)
      v_c = e_c (1 + (7/6) b1 sqrt(r_s) + (4/3) b2 r_s)
                / (1 + b1 sqrt(r_s) + b2 r_s)
      g = -0.1423, b1 = 1.0529, b2 = 0.3334

    ceperley-alder, r_s < 1:
      e_c = A ln(r_s) + B + C r_s ln(r_s) + D r_s
      v_c = A ln(r_s) + (B - A/3) + (2/3) C r_s ln(r_s)
            + (2 D - C) r_s / 3
      A = 0.0311, B = -0.048, C = 0.0020, D = -0.0116

In each case v = d(rho e)/d(rho), and the constants are carried in
double precision with exact fractions.

**The relativistic correction to exchange** (MacDonald and Vosko
1979), when the input asks for it. With

    beta = (3 pi^2 rho)^(1/3) / c  =  0.0140 / r_s
    eta  = sqrt(1 + beta^2)
    xi   = ln(beta + eta)

the exchange above is multiplied by

    e_x:  1 - (3/2) [ (beta eta - xi) / beta^2 ]^2
    v_x:  -1/2 + (3/2) xi / (beta eta)

Both factors are 1 at low density and fall below 1 where the density
is high, close to a heavy nucleus. These are the factors `atomSCF`
applies. It is refused with `EQUATION schroedinger`. The engine has
no such correction (ARCHITECTURE 17.6), so a basis made with it
carries that fact in the record.

**Ceperley-Alder and the correction to exchange are not coded
here at all.** RULED 2026-12-23, later the same day than the ruling
of the next paragraph. `atomRSCF` compiles the module of functionals
that the engine compiles, `O_XCFunctionals` (ARCHITECTURE 18), and
takes from it every functional the module holds. It holds
Ceperley-Alder (DESIGN 29.3), and the relativistic correction to
exchange as a routine of its own (DESIGN 29.12) whose result
`atomRSCF` adds to that of whichever functional is in use. Each
functional is called to the contract of ARCHITECTURE 18.2, with a
spin difference of zero. The formulas above for those two remain as
the statement of what `atomRSCF` expects of the module.

*Superseded 2026-12-25, by ruling (ARCHITECTURE 18.8): Wigner and
Hedin-Lundqvist move into the module too, and nothing the engine
uses is coded a second time. DESIGN 30 is the design and holds
their formulas; the rest of this subsection, down to the note on
Ceperley-Alder, is the record of the arrangement it replaces. The
reference functional stays here.*

**The formulas of Wigner and of Hedin-Lundqvist are coded a second
time,** beside the engine's own routines in `potentialUpdate.F90`,
until each is moved into that module (ruled 2026-12-23; TODO R38).
The reference functional of Vosko, Wilk and Nusair is coded here
and nowhere else, since the engine does not have it. Three things
keep the duplication visible:

- a comment at the head of the functional module of `atomRSCF`
  names the engine's routines and the test;
- a comment beside the engine's routines names the module and the
  test. That comment is an edit to the engine's source and waits for
  the pseudocode of this section, which will say exactly where it
  goes;
- a test evaluates both codings over a range of densities and
  compares them (check 6 of 28.14).

**The two codings do not agree today, and the test says by how
much.** Reading both on 2026-12-23 showed:

- *Wigner.* The engine's constants are rounded to three figures
  and its result is smaller in size by 0.08% to 0.12%. `atomRSCF`
  uses the unrounded form; the engine is to follow (R40). Until it
  does the test allows this difference and no more.
- *Hedin-Lundqvist.* The same formula in both. The engine carries
  some constants in single precision, a difference near one part in
  ten million.
- *Ceperley-Alder.* **The engine appears to apply half the
  correlation.** Its routines add an exchange energy in Rydberg to
  a correlation energy computed with the constants above and then
  halve the sum to reach Hartree. The constants above are already
  in Hartree: A = 0.0311 is (1 - ln 2) / pi^2, the known
  high-density coefficient in Hartree, and `atomSCF`, which works in
  Rydberg, doubles every one of them. If that reading is right the
  engine's codes 101, 301, 150 and 350 have had half the correlation
  of the functional they name. This is recorded as TODO R42 and is
  the programmer's to confirm against the paper; nothing in the
  engine is changed by this section. DESIGN 29, drafted the same
  day, takes the engine's correction up, and by the ruling above
  `atomRSCF` then uses the corrected routine itself, so that for
  this functional there are no two codings to compare.

`atomSCF`'s own codings of Ceperley-Alder and Hedin-Lundqvist are
wrong in other ways (R41) and are not the model for anything here.

