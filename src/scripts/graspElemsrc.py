#!/usr/bin/env python3
## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis


import os


def parameters_and_defaults():
    param_dict = {
            # T (F) = Write job files for a batch system (run now).
            "batch" : False,

            # Int = Number of recipes placed in each job file.
            "num_cores" : 1,

            # The radial grid of Grasp2K is
            #   r(i) = grid_rnt * (exp((i-1) * grid_h) - 1)
            #   for i = 1 ... grid_points when grid_hp is zero. Lengths
            #   are in Bohr radii. The number of points may not exceed
            #   the limit compiled into the Grasp2K programs.
            "grid_rnt" : 2.0e-6,
            "grid_h" : 0.05,
            "grid_hp" : 0.0,
            "grid_points" : 590,

            # Int = Largest number of self-consistent-field cycles in
            #   one optimization step.
            "max_cycles" : 200,

            # Real = A step counts as converged only if no orbital
            #   is left with an inconsistency above this number. The
            #   test is made by graspElems.py after Grasp2K finishes,
            #   because Grasp2K also ends a step when the energy has
            #   stopped changing, whatever state the orbitals are in.
            "inconsistency_limit" : 1.0e-4,

            # Name of the sequence of optimization steps. One of:
            #   "fixed_ion": for an orbital the neutral atom leaves
            #     empty, the orbitals of the ion without that
            #     electron are computed first and held fixed, and
            #     only the new orbital is varied;
            #   "configuration_average": every orbital varied at
            #     once, for every level of the electron
            #     configuration weighted by 2J+1;
            #   "lowest_level": that step, then one for the lowest
            #     level alone.
            "process" : "fixed_ion",
            }
    return param_dict


if __name__ == '__main__':
    print(parameters_and_defaults())
