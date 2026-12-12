"""
Test values taken by omega in the wall-adjacent cell for
roughOmegaWallFunction (default binomial blending, n = 2)
"""

import re

import numpy as np
from fluidfoam import readof as rdf
import os
import sys

print(" --- running test rough channel roughOmegaWallFunction --- ")

success = True
tolOm = 1e-3

kn = float(re.search(r"kn\s+([^;]+);", open("0_org/omega").read()).group(1))
nuF = float(  # kinematic viscosity
    re.search(r"^nu\b.*?([-+.\deE]+)\s*;",
              open("constant/transportProperties").read(),
              re.M).group(1))
Cmu = 0.09  # constant of the model
beta1 = 0.075  # constant of the model
kappa = 0.41  # von Karman constant


def getD0(uStar):
    """
    modified hydrodynamic roughness, Knopp et al. (2009)
    Inputs:
    - uStar: ndarray, k-based friction velocity Cmu^1/4 sqrt(k)"""
    knP = kn * uStar / nuF  # roughness Reynolds number
    d0 = 0.03 * kn
    d0 *= np.minimum(1, (knP / 30) ** (2 / 3))
    d0 *= np.minimum(1, (knP / 45) ** (1 / 4))
    d0 *= np.minimum(1, (knP / 60) ** (1 / 4))
    return d0


def omegaRoughLog(k1, y1):
    """
    omega in the wall-adjacent cell
    Inputs:
    - k1: turbulent kinetic energy in the wall-adjacent cell
    - y1: distance of the first cell center to the wall
    """
    uStar = Cmu**0.25 * np.sqrt(k1)
    omVis = 6 * nuF / (beta1 * y1**2)
    omLog = np.sqrt(k1) / (Cmu**0.25 * kappa * (y1 + getD0(uStar)))
    return np.sqrt(omVis**2 + omLog**2)


foamTimes = os.popen("foamListTimes").read()
timeList = foamTimes.split("\n")[:-1]
if not timeList:
    sys.exit("no time directory: run ./Allrun first")

Xmesh, Ymesh, Zmesh = rdf.readmesh("./", verbose=False)
y1 = Zmesh[0]  # first cell centre distance to wall

# steady state: last three output times
omCell = np.zeros(3)
omRef = np.zeros(3)
for i, time in enumerate(timeList[-3:]):
    k = rdf.readscalar("./", time, "k", verbose=False)
    omega = rdf.readscalar("./", time, "omega", verbose=False)
    omCell[i] = omega[0]
    omRef[i] = omegaRoughLog(k[0], y1)

relErrOm = np.abs(omCell - omRef) / omRef

if not np.all(relErrOm <= tolOm):
    success = False
    print(
        "ERROR! omega values OpenFOAM and "
        + "computed from k are not matching"
        + f"\nrelative error on omega: {relErrOm}"
    )
else:
    print(f"omega value OK, maximum relative error {np.max(relErrOm)}")

sys.exit(0 if success else 1)
