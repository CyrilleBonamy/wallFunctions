"""
Test values taken by omega at wall boundary for knoppOmegaWallFunction
"""

import re

import numpy as np
from fluidfoam import readof as rdf
import os
import sys

print(" --- running test rough channel knoppOmegaWallFunction --- ")

success = True
tolOm = 1e-3
tolK = 1e-3

# equivalent roughness length
kn = float(re.search(r"kn\s+([^;]+);", open("0_org/omega").read()).group(1))
nuF = float(  # kinematic viscosity
    re.search(r"^nu\b.*?([-+.\deE]+)\s*;",
              open("constant/transportProperties").read(),
              re.M).group(1))
betaStar = 0.09  # constant of the model
beta1 = 0.075  # constant of the model
kappa = 0.41  # von Karmann constant


def getD0(ustar):
    """
    corrected hydrodynamical roughness, Knopp et al. (2009)
    Inputs:
    - ustar: ndarray, friction velocity"""
    knP = kn * ustar / nuF  # roughness Reynolds number
    d0 = 0.03 * kn
    d0 *= np.where(knP < 30, (knP / 30) ** (2 / 3), 1)
    d0 *= np.where(knP < 45, (knP / 45) ** (1 / 4), 1)
    d0 *= np.where(knP < 60, (knP / 60) ** (1 / 4), 1)
    return d0


def kKnoppEisfeld(ustar):
    """
    Inputs:
    - ustar: friction velocity in m/s
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    # specific turbulent kinetic energy
    k = np.where(knP < 90, knP / 90, 1) * ustar**2 / np.sqrt(betaStar)
    return k


def omegaKnopp(ustar, y1):
    """
    Inputs:
    - ustar: friction velocity in m/s
    - y1: distance of the first cell center to nearest wall
    """
    d0 = getD0(ustar)
    omega = ustar / (np.sqrt(betaStar) * kappa * d0)
    limiter = 6 * nuF / (beta1 * y1**2)
    omega = np.where(omega < limiter, omega, limiter)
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
# k values at wall in simulation
kWall = np.zeros(ntimes)
# omega values at wall from formula
omKnopp = np.zeros(ntimes)
# k values at wall from formula
kKnopp = np.zeros(ntimes)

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
    kWall[i] = rdf.readscalar(
        "./", time, "k", boundary="roughWall", verbose=False
    )[0]

omKnopp[:] = omegaKnopp(ustarArr, y1)
kKnopp[:] = kKnoppEisfeld(ustarArr)

relErrOm = np.abs(omWall - omKnopp) / omKnopp
relErrK = np.abs(kWall - kKnopp) / kKnopp

if not np.all(relErrOm <= tolOm):
    success = False
    print(
        "ERROR! omega values OpenFOAM and "
        + "computed from wallShearStress are not matching"
        + f"\nrelative error on omega: {relErrOm}"
    )
else:
    print(f"omega value OK, maximum relative error {np.max(relErrOm)}")

if not np.all(relErrK <= tolK):
    success = False
    print(
        "ERROR! k values OpenFOAM and "
        + "computed from wallShearStress are not matching"
        + f"\nrelative error on k: {relErrK}"
    )
else:
    print(f"k value OK, maximum relative error {np.max(relErrK)}")


sys.exit(0 if success else 1)
