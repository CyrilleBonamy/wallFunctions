"""
Test values taken by omega at wall boundary
"""

import re

import numpy as np
from fluidfoam import readof as rdf
import os
import sys

print(" --- running test rough channel fuhrmanOmegaWallFunction --- ")

success = True
tolOm = 1e-3

# equivalent roughness length
kn = float(re.search(r"kn\s+([^;]+);", open("0_org/omega").read()).group(1))
nuF = float(  # kinematic viscosity
    re.search(r"^nu\b.*?([-+.\deE]+)\s*;",
              open("constant/transportProperties").read(),
              re.M).group(1))
betaK = 0.09  # constant of the model
kappa = 0.41  # von Karmann constant


def getSr(knP, knLim=5.0):
    """
    return Sr coefficient
    Inputs:
    - knP: ndarray, roughness Reynolds number
    - knLim: float, transition between hydraulic
    smooth and rough regimes
    """
    SrLow = (200 / knP) ** 2
    SrHigh = (100 / knP) + ((200 / knP) ** 2 - (100 / knP)) * np.exp(
        knLim - knP
    )
    Sr = np.where(knP < knLim, SrLow, SrHigh)
    return Sr


def omegaFuhrman(ustar):
    """
    Inputs:
    - ustar: friction velocity in m/s
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    Sr = getSr(knP)
    omega = Sr * ustar**2 / nuF
    return omega


foamTimes = os.popen("foamListTimes").read()
timeList = foamTimes.split("\n")[:-1]
if not timeList:
    sys.exit("no time directory: run ./Allrun first")
timeArr = np.array([float(t) for t in timeList])
ntimes = len(timeList)

# friction velocity values
ustarArr = np.zeros(ntimes)
# omega values at wall in simulation
omWall = np.zeros(ntimes)
# omega values at first cell center in simulation
omFC = np.zeros(ntimes)
# omega values at wall from formula
omFuhrman = np.zeros(ntimes)

Xmesh, Ymesh, Zmesh = rdf.readmesh("./", verbose=False)
y1 = Zmesh[0]  # first cell center distance to wall

for i, time in enumerate(timeList):
    # specific shear stress exerted by the wall
    tauW = rdf.readvector(
        "./", time, "wallShearStress", boundary="roughWall", verbose=False
    )[0, 0]
    ustarArr[i] = np.sqrt(np.abs(tauW))
    omWall[i] = rdf.readscalar(
        "./", time, "omega", boundary="roughWall", verbose=False
    )[0]
    omFC[i] = rdf.readscalar("./", time, "omega", verbose=False)[0]


omFuhrman[:] = omegaFuhrman(ustarArr)

relErr = np.abs(omWall - omFuhrman) / omFuhrman

if not np.all(relErr <= tolOm):
    success = False
    print(
        "ERROR! omega values OpenFOAM and "
        + "computed from wallShearStress are not matching"
        + f"\nrelative error on omega: {relErr}"
    )
else:
    print(f"omega value OK, maximum relative error {np.max(relErr)}")


sys.exit(0 if success else 1)
