#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Default values for interFit.py, the Gaussian fitter of Grasp2K
orbitals.

A basis definition (see ``interFit.py --help``) states how one basis is
made. Any field a definition leaves out is taken from here, and nothing
is defaulted inside the program itself.

EVERY VALUE BELOW MARKED "provisional" IS A STARTING POINT FOR THE
TESTS OF THE BASIS AND NOT A RESULT. None has been shown to be right.
They are collected here, in view, so that changing one is an edit to
this file (or a field of a definition) and never an edit to the code.
"""


def parameters_and_defaults():
    param_dict = {
        # The kind of basis. Only one_component has a reader in the
        #   engine; two_component and four_component are fitted and
        #   reported but no basis file is written for them.
        "kind": "one_component",

        # The directory that holds the driver's runs, as
        #   <runs>/<element>/<run name>/.
        "runs": ".",

        # The run whose valence orbitals set the reference length of
        #   the compression, and from which every orbital occupied in
        #   the neutral atom is taken when a definition is built by
        #   rule.
        "reference_run": "q0_ground",

        "compression": {
            # "cutoff" multiplies the orbital by
            #   exp(-(r / r_cut)^power); "none" leaves it alone.
            "method": "cutoff",          # provisional
            # r_cut = multiple * reference length. "valence_radius":
            #   the largest mean radius among the neutral atom's
            #   valence orbitals. "bohr": 1 Bohr.
            "reference": "valence_radius",   # provisional
            "multiple": 2.0,             # provisional
            "power": 4.0,                # provisional
            # Which orbitals are compressed: "valence" (every valence
            #   orbital), "added" (only those unoccupied in the
            #   neutral atom), "none". Core orbitals never are.
            "applies_to": "valence",
        },

        "exponents": {
            # How the exponents are spaced from `smallest` to
            #   `largest`. "geometric": one ratio between neighbours
            #   throughout. "widening": closely spaced at the diffuse
            #   end and steadily wider toward the tight end, which on
            #   silicon halved the number of exponents needed.
            #   "explicit": a list given in the definition.
            "series": "widening",        # provisional
            # For a widening series: the last step between neighbours
            #   over the first, in the logarithm. 1 is the geometric
            #   series. One number, or a pair as a range searched,
            #   with `growth_trials` values evenly spaced in the
            #   logarithm (here 1, 1.8, 3.2, 5.6 and 10). On carbon,
            #   silicon and iron most of the gain is reached between
            #   6 and 10; above 10 the most diffuse exponents crowd
            #   together.
            "growth": [1.0, 10.0],       # provisional
            "growth_trials": 5,          # provisional
            # The smallest exponent is never searched.
            "smallest": 0.12,            # provisional
            # One number is used as given; a pair is a range searched.
            "largest": [1.0e3, 1.0e7],   # provisional
            "terms": [12, 30],           # provisional
            # How many trial values of `largest` across its range,
            #   evenly spaced in the logarithm.
            "largest_trials": 9,         # provisional
        },

        # Limits a fit must meet, by class of orbital. A fit error is
        #   the square root of the integral of the squared difference
        #   of two unit-norm functions (0 identical, 1.41 no overlap).
        #   An energy error is in Hartree. A limit left out is not
        #   applied. Whatever the limits, the fitted function must
        #   also have as many sign changes as the orbital.
        "tolerance": {
            "core": {"fit_error": 0.001,       # provisional
                     "energy_error": 0.001},   # provisional
            "valence": {"fit_error": 0.01,     # provisional
                        "energy_error": 0.001},    # provisional
            "added": {"fit_error": 0.02,       # provisional
                      "energy_error": 0.005},  # provisional
        },

        # Cutoff on small singular values in the least-squares
        #   solution, relative to the largest. None: numpy's default.
        "rcond": None,

        # How far the norm of an orbital read from Grasp2K may differ
        #   from 1 before the run is refused.
        "norm_limit": 1.0e-5,            # provisional

        # A sign change is counted only where the function exceeds
        #   this fraction of its largest magnitude.
        "sign_threshold": 1.0e-3,        # provisional
    }
    return param_dict


if __name__ == '__main__':
    print(parameters_and_defaults())
