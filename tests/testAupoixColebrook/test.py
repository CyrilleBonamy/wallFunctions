"""
Test values taken by k and omega at wall boundary for aupoixkWallFunction
and aupoixOmegaWallFunction (Aupoix 2015). The correlation (Nikuradse or
Colebrook) is read from 0_org/omega.
"""

import numpy as np
from fluidfoam import readof as rdf
import os
import sys
import re

print(" --- running test rough channel aupoix wall functions --- ")

success = True
tolOm = 1e-3
tolK = 1e-3

kn = float(re.search(r"kn\s+([^;]+);", open("0_org/omega").read()).group(1))
nuF = float(  # kinematic viscosity
    re.search(r"^nu\b.*?([-+.\deE]+)\s*;",
              open("constant/transportProperties").read(),
              re.M).group(1))
betaStar = 0.09  # constant of the model

with open("0_org/omega") as f:
    correlation = re.search(r"correlation\s+(\w+);", f.read()).group(1)
print(f"correlation: {correlation}")


def kAupoix(ustar):
    """
    wall value of k, Aupoix (2015), Eqs. (24)-(25)
    Inputs:
    - ustar: ndarray, friction velocity in m/s
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    if correlation == "Nikuradse":
        arg = (
            np.log(knP / 30) / np.log(8) + 0.5 * (1 - np.tanh(knP / 100))
        ) * np.tanh(knP / 75)
    else:
        arg = (
            np.log(knP / 30) / np.log(10) + 1 - np.tanh(knP / 125)
        ) * np.tanh(knP / 125)
    return np.maximum(0, np.tanh(arg)) * ustar**2 / np.sqrt(betaStar)


def omegaAupoix(ustar):
    """
    wall value of omega, Aupoix (2015), Eqs. (24)-(25)
    Inputs:
    - ustar: ndarray, friction velocity in m/s
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    if correlation == "Nikuradse":
        omP = 4e5 / knP**4 / np.tanh(1e4 / (3 * knP**3)) + 70 / knP * (
            1 - np.exp(-knP / 300)
        )
    else:
        omP = 300 / knP**2 / np.tanh(15 / (4 * knP)) + 191 / knP * (
            1 - np.exp(-knP / 250)
        )
    return omP * ustar**2 / nuF


foamTimes = os.popen("foamListTimes").read()
timeList = foamTimes.split("\n")[:-1]
if not timeList:
    sys.exit("no time directory: run ./Allrun first")
ntimes = len(timeList)

ustarArr = np.zeros(ntimes)  # friction velocity
omWall = np.zeros(ntimes)  # omega at wall in simulation
kWall = np.zeros(ntimes)  # k at wall in simulation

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

omRef = omegaAupoix(ustarArr)
kRef = kAupoix(ustarArr)

relErrOm = np.abs(omWall - omRef) / omRef
relErrK = np.abs(kWall - kRef) / kRef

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
