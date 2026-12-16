# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2025-2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Wall values of omega and k for knoppOmegaWallFunction and
knoppkWallFunction, transitional regime (viscous bound active).
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                ".."))
import wallLaws as wl  # noqa: E402

wl.run_test("knopp wall functions",
            omega=lambda c: c.omega(wl.omega_knopp(c.ksp, c.y1p)),
            k=lambda c: c.k(wl.k_knopp(c.ksp)))
