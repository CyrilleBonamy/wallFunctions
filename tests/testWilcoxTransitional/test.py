"""
Wall value of omega for wilcoxOmegaWallFunction, transitional regime
(ks+ < 25).
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                ".."))
import wallLaws as wl  # noqa: E402

wl.run_test("wilcoxOmegaWallFunction",
            omega=lambda c: c.omega(wl.omega_wilcox(c.ksp)))
