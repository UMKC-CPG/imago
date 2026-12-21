#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Default values for basisQuality.py, the report on the radial
functions of a basis.

The report states measures of every function and lists *findings*:
measures that crossed one of the limits below. It gives no verdict, so
a limit decides only what is pointed out, never whether a basis is
accepted. Every limit can be changed for one run on the command line
(see ``basisQuality.py --help``), or for every run by placing an
edited copy of this file in the current directory or in $IMAGO_RC.

EVERY VALUE BELOW MARKED "provisional" IS A FIRST GUESS. None has yet
been tried against reports of real basis sets. They are collected
here, in view, so that changing one is an edit to this file and never
an edit to the code.
"""


def parameters_and_defaults():
    param_dict = {
        # A node (a radius where the function changes sign) counts as
        #   significant only if the lobe on each side of it holds more
        #   than this share of the electron. A sum of Gaussians can
        #   change sign far out in its tail, where it holds almost
        #   nothing; such a node is real but means nothing.
        "lobe_weight": 1.0e-6,           # provisional

        # No function can reach further than the widest Gaussian its
        #   list of exponents allows. The reach of a function is given
        #   as a fraction of that Gaussian's; a fraction above this
        #   limit is pointed out, because the outer shape of such a
        #   function is set by the list and not by the atom.
        "reach_limit": 0.9,              # provisional

        # A change of sign of the curvature (an inflection) is counted
        #   only where the function is larger in size than this
        #   fraction of its largest value, so that the wiggles of a
        #   vanishing tail are not counted as bends.
        "bend_threshold": 1.0e-3,        # provisional

        # The number of points of the grid, evenly spaced in the
        #   logarithm of r, on which nodes, peaks and inflections are
        #   first located before each is refined. Doubling it is the
        #   test of whether it is fine enough.
        "points": 4000,

        # A located radius is refined until the interval that holds
        #   it is narrower than this fraction of the radius.
        "root_tolerance": 1.0e-12,

        # The integral of the square of a function should be 1. The
        #   coefficients of a basis file are rounded to eight digits,
        #   so it is 1 to about 1e-8; a departure larger than this
        #   limit is pointed out.
        "norm_tolerance": 1.0e-6,        # provisional

        # The cancellation factor says how many times larger the terms
        #   of a function's norm are than the norm itself; its
        #   logarithm to base ten is the number of digits every matrix
        #   element of the function loses to subtraction, out of the
        #   sixteen of double precision. A factor above this limit is
        #   pointed out.
        "cancellation_limit": 1.0e8,     # provisional
    }
    return param_dict
