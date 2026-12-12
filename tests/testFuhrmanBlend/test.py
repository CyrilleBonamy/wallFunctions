"""
Wall value of omega for fuhrmanOmegaWallFunction in the blending range
(ks+ between 5 and 15, where the exponential term matters).
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                ".."))
import wallLaws as wl  # noqa: E402

wl.run_test("fuhrmanOmegaWallFunction, blending range",
            omega=lambda c: c.omega(wl.omega_fuhrman(c.ksp)))
