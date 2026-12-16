# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Wall values of omega and k for aupoixOmegaWallFunction and
aupoixkWallFunction (Aupoix 2015), Nikuradse correlation.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                ".."))
import wallLaws as wl  # noqa: E402

wl.run_test("aupoix wall functions",
            omega=lambda c: c.omega(wl.omega_aupoix(c.ksp, c.correlation)),
            k=lambda c: c.k(wl.k_aupoix(c.ksp, c.correlation)))
