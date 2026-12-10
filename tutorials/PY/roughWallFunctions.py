"""
Reference implementations of the rough-wall boundary conditions provided by
the roughWallFunctions library.

Each function reproduces the wall value imposed by the corresponding
OpenFOAM boundary condition:

- omegaVis / omegaLog / blending functions:
    smooth transitions between the viscous and logarithmic omega solutions
- omegaFuhrman:
    Fuhrman (2010) rough-wall omega
- omegaWilcox:
    Wilcox (2006) rough-wall omega
- omegaLee:
    Knopp/Lee rough-wall omega (with modified hydrodynamic roughness d0)
- kKnoppEisfeld:
    Knopp (2009) rough-wall k
- omegaRoughLog:
    roughOmegaWallFunction, omega in the wall-adjacent cell on coarse grids
- kAupoix, omegaAupoix:
    Aupoix (2015) rough-wall k and omega (Nikuradse or Colebrook)
"""

import numpy as np
from abc import ABC, abstractmethod


def omegaVis(y1, nuF=1e-6, beta1=0.075):
    """
    viscous solution for omega
    Inputs:
    - y1: ndarray, distance from wall boundary
    - nuF: float, fluid kinematic viscosity
    - beta1: float, closure constant, 0.075
    """
    return 6 * nuF / (beta1 * y1**2)


def omegaLog(y1, k, betaStar=0.09, kappa=0.41):
    """
    viscous solution for omega
    Inputs:
    - y1: ndarray, distance from wall boundary
    - k: ndarray, specific turbulent kinetic energy
    - betaStar: float, closure constant, 0.09
    - kappa: float, von karman constant
    """
    return np.sqrt(k) / (np.sqrt(betaStar) * kappa * y1)


def omegaSmooth(
    y1, k, blending, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41
):
    """
    Inputs:
    - y1: ndarray, distance from wall boundary
    - k: ndarray, specific turbulent kinetic energy
    - blending: str, blending function name
    - nuF: float, fluid kinematic viscosity
    - beta1: float, closure constant, 0.075
    - betaStar: float, closure constant, 0.09
    - kappa: float, von karman constant
    """
    F = blendingFunction.create(blending)
    omega = F.blendOmega(
        y1, k, nuF=nuF, beta1=beta1, betaStar=betaStar, kappa=kappa
    )
    return omega


def SrFuhrman(knP, knLim=5.0):
    """
    return Sr coefficient from Fuhrman (2010)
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


def omegaFuhrman(ustar, kn=1e-6, nuF=1e-6):
    """
    Inputs:
    - ustar: friction velocity in m/s
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    Sr = SrFuhrman(knP)
    omega = Sr * ustar**2 / nuF
    return omega


def getSr(knP, knLim=25.0):
    """
    return Sr coefficient from Wilcox
    Inputs:
    - knP: ndarray, roughness Reynolds number
    - knLim: float, transition between hydraulic
    smooth and rough regimes
    """
    SrLow = (50 / knP) ** 2
    SrHigh = 100 / knP
    Sr = np.where(knP < knLim, SrLow, SrHigh)
    return Sr


def omegaWilcox(ustar, kn=1e-6, nuF=1e-6):
    """
    Inputs:
    - ustar: friction velocity in m/s
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    Sr = getSr(knP)
    omega = Sr * ustar**2 / nuF
    return omega


def getD0(ustar, kn=1e-6, nuF=1e-6):
    """
    corrected hydrodynamical roughness, Cheng-Hsien Lee (2017)
    Inputs:
    - ustar: ndarray, friction velocity
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    d0 = 0.03 * kn
    d0 *= np.where(knP < 30, (knP / 30) ** (2 / 3), 1)
    d0 *= np.where(knP < 45, (knP / 45) ** (1 / 4), 1)
    d0 *= np.where(knP < 60, (knP / 60) ** (1 / 4), 1)
    return d0


def omegaLee(
    ustar, y1, kn=1e-6, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41
):
    """
    Inputs:
    - ustar: friction velocity in m/s
    - y1: distance of the first cell center to nearest wall
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    - beta1: float, closure constant, 0.075
    - betaStar: float, closure constant, 0.09
    - kappa: float, von karman constant
    """
    d0 = getD0(ustar, kn=kn, nuF=nuF)
    omega = ustar * np.log(1 + y1 / d0) / (np.sqrt(betaStar) * kappa * y1)
    limiter = 6 * nuF / (beta1 * y1**2)
    omega = np.where(omega < limiter, omega, limiter)
    return omega


def kKnoppEisfeld(ustar, kn=1e-6, nuF=1e-6, betaStar=0.09):
    """
    boundary condition for k, from Knopp (2009)
    Inputs:
    - ustar: friction velocity in m/s
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    - betaStar: float, closure constant, 0.09
    """
    knP = kn * ustar / nuF  # roughness Reynolds number
    # specific turbulent kinetic energy
    k = ustar**2 / np.sqrt(betaStar)
    k *= np.where(knP < 90, knP / 90, 1)
    return k


# - - - - - BLENDING FUNCTIONS - - - - - #


class blendingFunction(ABC):
    """
    Base class of the blendings between the viscous and logarithmic
    values of omega, selected by name with blendingFunction.create(name)
    """

    blend_types = {}

    @classmethod
    def register_blend_type(cls, blend_type):
        def decorator(subclass):
            cls.blend_types[blend_type] = subclass
            return subclass

        return decorator

    @classmethod
    def create(cls, bFuncName):
        if bFuncName not in cls.blend_types:
            raise ValueError("blending function not supported: " + bFuncName)
        return cls.blend_types[bFuncName]()

    @abstractmethod
    def blendOmega(
        self, y1, k, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41
    ):
        """omega in the wall-adjacent cell"""


@blendingFunction.register_blend_type("max")
class maxBlending(blendingFunction):

    def blendOmega(
        self, y1, k, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41
    ):
        omVis = omegaVis(y1, nuF=nuF, beta1=beta1)
        omLog = omegaLog(y1, k, betaStar=betaStar, kappa=kappa)
        return np.where(omVis > omLog, omVis, omLog)


@blendingFunction.register_blend_type("binomial2")
class binomial2Blending(blendingFunction):

    def __init__(self):
        self.n = 2.0

    def blendOmega(
        self, y1, k, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41
    ):
        omVis = omegaVis(y1, nuF=nuF, beta1=beta1)
        omLog = omegaLog(y1, k, betaStar=betaStar, kappa=kappa)
        return (omVis**self.n + omLog**self.n) ** (1 / self.n)


@blendingFunction.register_blend_type("exponential")
class exponentialBlending(blendingFunction):

    def blendOmega(
        self, y1, k, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41
    ):
        """
        smooth exponential blending between the viscous and log solutions

            omega = (1 - w) omega_vis + w omega_log

        with weight based on the ratio of the local solutions:

            w = 1 - exp(-omega_log / omega_vis)

        so that omega -> omega_vis near the wall (omega_log << omega_vis)
        and omega -> omega_log far from it (omega_log >> omega_vis).
        """
        omVis = omegaVis(y1, nuF=nuF, beta1=beta1)
        omLog = omegaLog(y1, k, betaStar=betaStar, kappa=kappa)
        w = 1 - np.exp(-omLog / omVis)
        return (1 - w) * omVis + w * omLog


@blendingFunction.register_blend_type("tanh")
class tanhBlending(blendingFunction):

    def blendOmega(
        self, y1, k, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41
    ):
        """
        smooth hyperbolic-tangent blending between the viscous and
        log solutions

            omega = (1 - w) omega_vis + w omega_log

        with the weight a smooth step in log-space:

            w = 1/2 (1 + tanh(ln(omega_log / omega_vis)))

        so that omega -> omega_vis near the wall (omega_log << omega_vis)
        and omega -> omega_log far from it (omega_log >> omega_vis).
        """
        omVis = omegaVis(y1, nuF=nuF, beta1=beta1)
        omLog = omegaLog(y1, k, betaStar=betaStar, kappa=kappa)
        w = 0.5 * (1 + np.tanh(np.log(omLog / omVis)))
        return (1 - w) * omVis + w * omLog


def omegaRoughLog(
    k1, y1, kn=1e-6, nuF=1e-6, beta1=0.075, betaStar=0.09, kappa=0.41, n=2
):
    """
    omega in the wall-adjacent cell imposed by roughOmegaWallFunction
    (binomial blending of the viscous and rough logarithmic values)
    Inputs:
    - k1: ndarray, turbulent kinetic energy in the wall-adjacent cell
    - y1: distance of the first cell center to nearest wall
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    - beta1: float, closure constant, 0.075
    - betaStar: float, closure constant, 0.09
    - kappa: float, von karman constant
    - n: float, exponent of the binomial blending
    """
    uStar = betaStar**0.25 * np.sqrt(k1)  # k-based friction velocity
    d0 = getD0(uStar, kn=kn, nuF=nuF)
    omVis = 6 * nuF / (beta1 * y1**2)
    omLog = np.sqrt(k1) / (betaStar**0.25 * kappa * (y1 + d0))
    return (omVis**n + omLog**n) ** (1 / n)


def kAupoix(ustar, kn=1e-6, nuF=1e-6, betaStar=0.09, correlation="Nikuradse"):
    """
    wall value of k, Aupoix (2015), Eqs. (24)-(25)
    Inputs:
    - ustar: ndarray, friction velocity in m/s
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    - betaStar: float, closure constant, 0.09
    - correlation: str, "Nikuradse" or "Colebrook"
    """
    knP = np.maximum(kn * ustar / nuF, 1e-30)  # roughness Reynolds number
    if correlation == "Nikuradse":
        arg = (
            np.log(knP / 30) / np.log(8) + 0.5 * (1 - np.tanh(knP / 100))
        ) * np.tanh(knP / 75)
    else:
        arg = (
            np.log(knP / 30) / np.log(10) + 1 - np.tanh(knP / 125)
        ) * np.tanh(knP / 125)
    return np.maximum(0, np.tanh(arg)) * ustar**2 / np.sqrt(betaStar)


def omegaAupoix(ustar, kn=1e-6, nuF=1e-6, correlation="Nikuradse"):
    """
    wall value of omega, Aupoix (2015), Eqs. (24)-(25)
    Inputs:
    - ustar: ndarray, friction velocity in m/s
    - kn: float, Nikuradse-equivalent sand-grain roughness height in m
    - nuF: float, fluid kinematic viscosity
    - correlation: str, "Nikuradse" or "Colebrook"
    """
    knP = np.maximum(kn * ustar / nuF, 1e-3)  # roughness Reynolds number
    if correlation == "Nikuradse":
        omP = 4e5 / knP**4 / np.tanh(1e4 / (3 * knP**3)) + 70 / knP * (
            1 - np.exp(-knP / 300)
        )
    else:
        omP = 300 / knP**2 / np.tanh(15 / (4 * knP)) + 191 / knP * (
            1 - np.exp(-knP / 250)
        )
    return omP * ustar**2 / nuF
