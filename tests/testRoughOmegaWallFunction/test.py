# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Value of omega in the wall-adjacent cell for roughOmegaWallFunction
(default binomial blending, n = 2), at the last three output times
(steady state).
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                ".."))
import wallLaws as wl  # noqa: E402

wl.run_test("roughOmegaWallFunction", omega=wl.omega_rough_log_cell,
            cell=True, last=3)
