# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Reference wall laws and checks shared by the verification tests.

The formulas are those of the roughWallFunctions library, written in wall
units: k+ = k/u_tau^2, omega+ = omega nu/u_tau^2, ks+ = kn u_tau/nu and
y1+ = y1 u_tau/nu. paper/figures/make_figures.py draws the figures of the
paper from the same functions.

Each test case calls run_test() from its test.py, in the case directory,
after ./Allrun:
    python3 test.py          # check the wall values, exit status 0 or 1
    python3 test.py --plot   # also plot them (needs matplotlib)
"""

import os
import re
import sys

import numpy as np

# Model constants, identical to the C++ defaults
BETA_STAR = 0.09  # C_mu
KAPPA = 0.41
BETA1 = 0.075
KR1, KR2 = 200.0, 100.0  # fuhrmanOmegaWallFunction defaults

WALL = "roughWall"  # name of the rough wall patch in the test cases


# ---------------------------------------------------------------------------
# Wall laws in wall units
# ---------------------------------------------------------------------------

def omega_wilcox(ksp):
    """omega+ for wilcoxOmegaWallFunction."""
    return np.where(ksp <= 25.0, (50.0 / ksp) ** 2, 100.0 / ksp)


def omega_fuhrman(ksp):
    """omega+ for fuhrmanOmegaWallFunction."""
    smooth = (KR1 / ksp) ** 2
    rough = KR2 / ksp + (smooth - KR2 / ksp) * np.exp(5.0 - ksp)
    return np.where(ksp <= 5.0, smooth, rough)


def d0_plus(ksp):
    """Modified hydrodynamic roughness d0~ in wall units (Knopp 2009)."""
    f = np.minimum(1.0, (ksp / 30.0) ** (2.0 / 3.0))
    f *= np.minimum(1.0, (ksp / 45.0) ** 0.25)
    f *= np.minimum(1.0, (ksp / 60.0) ** 0.25)
    return 0.03 * ksp * f


def omega_viscous(y1p):
    """Viscous-sublayer bound 6/(beta1 y1+^2)."""
    return 6.0 / (BETA1 * y1p**2)


def omega_knopp(ksp, y1p):
    """omega+ for knoppOmegaWallFunction."""
    rough = 1.0 / (np.sqrt(BETA_STAR) * KAPPA * d0_plus(ksp))
    return np.minimum(rough, omega_viscous(y1p))


def omega_lee(ksp, y1p):
    """omega+ for leeOmegaWallFunction."""
    d0p = d0_plus(ksp)
    rough = np.log(1.0 + y1p / d0p) / (np.sqrt(BETA_STAR) * KAPPA * y1p)
    return np.minimum(rough, omega_viscous(y1p))


def omega_rough_log(ksp, y1p):
    """omega+ in the wall-adjacent cell for roughOmegaWallFunction, binomial
    blending (n = 2), in units of the k-based velocity Cmu^1/4 sqrt(k)."""
    log = 1.0 / (np.sqrt(BETA_STAR) * KAPPA * (y1p + d0_plus(ksp)))
    return np.hypot(omega_viscous(y1p), log)


def omega_aupoix(ksp, correlation="Nikuradse"):
    """omega+ for aupoixOmegaWallFunction, Aupoix (2015) Eqs. (24)-(25)."""
    if correlation == "Nikuradse":
        return 4e5 / ksp**4 / np.tanh(1e4 / (3 * ksp**3)) + 70 / ksp * (
            1 - np.exp(-ksp / 300))
    return 300 / ksp**2 / np.tanh(15 / (4 * ksp)) + 191 / ksp * (
        1 - np.exp(-ksp / 250))


def k_aupoix(ksp, correlation="Nikuradse"):
    """k+ for aupoixkWallFunction, Aupoix (2015) Eqs. (24)-(25)."""
    if correlation == "Nikuradse":
        arg = (np.log(ksp / 30) / np.log(8)
               + 0.5 * (1 - np.tanh(ksp / 100))) * np.tanh(ksp / 75)
    else:
        arg = (np.log(ksp / 30) / np.log(10)
               + 1 - np.tanh(ksp / 125)) * np.tanh(ksp / 125)
    return np.maximum(0, np.tanh(arg)) / np.sqrt(BETA_STAR)


def k_knopp(ksp):
    """k+ for knoppkWallFunction."""
    return np.minimum(1.0, ksp / 90.0) / np.sqrt(BETA_STAR)


# ---------------------------------------------------------------------------
# Test cases
# ---------------------------------------------------------------------------

def _entry(path, pattern):
    """First group of a regular expression found in a case file."""
    with open(path) as f:
        match = re.search(pattern, f.read(), re.M)
    return match.group(1) if match else None


class Case:
    """Wall values of a finished test case, one entry per output time
    (only the last `last` output times if given)."""

    def __init__(self, path=".", last=None):
        from fluidfoam import readof as rdf

        self.kn = float(_entry(os.path.join(path, "0_org", "omega"),
                               r"kn\s+([^;]+);"))
        kn_k = _entry(os.path.join(path, "0_org", "k"), r"kn\s+([^;]+);")
        if kn_k is not None and float(kn_k) != self.kn:
            sys.exit(f"kn differs in 0_org/k ({kn_k}) and 0_org/omega "
                     f"({self.kn})")
        self.nu = float(_entry(
            os.path.join(path, "constant", "transportProperties"),
            r"^nu\b.*?([-+.\deE]+)\s*;"))
        self.correlation = _entry(os.path.join(path, "0_org", "omega"),
                                  r"correlation\s+(\w+);") or "Nikuradse"

        self.times = os.popen(f"foamListTimes -case {path}").read().split()
        if not self.times:
            sys.exit("no time directory: run ./Allrun first")
        if last:
            self.times = self.times[-last:]

        _, _, z = rdf.readmesh(path, verbose=False)
        self.z = z
        self.y1 = z[0]  # first cell centre distance to the wall

        def wall(name, t):
            return rdf.readscalar(path, t, name, boundary=WALL,
                                  verbose=False)[0]

        def cell(name, t):
            return rdf.readscalar(path, t, name, verbose=False)

        self.utau = np.array([np.sqrt(np.abs(rdf.readvector(
            path, t, "wallShearStress", boundary=WALL, verbose=False)[0, 0]))
            for t in self.times])
        self.omega_wall = np.array([wall("omega", t) for t in self.times])
        self.k_wall = np.array([wall("k", t) for t in self.times])
        # fields in the cells, shape (number of times, number of cells)
        self.omega_cell = np.array([cell("omega", t) for t in self.times])
        self.k_cell = np.array([cell("k", t) for t in self.times])

    @property
    def ksp(self):
        return self.kn * self.utau / self.nu

    @property
    def y1p(self):
        return self.y1 * self.utau / self.nu

    def omega(self, omega_plus):
        """Dimensional omega from omega+."""
        return omega_plus * self.utau**2 / self.nu

    def k(self, k_plus):
        """Dimensional k from k+."""
        return k_plus * self.utau**2


def check(name, sim, ref, tol):
    """Compare simulated and reference values; True if within tol.

    The error is relative, and absolute where the reference is zero (the
    Aupoix k vanishes for small ks+)."""
    err = np.abs(sim - ref) / np.where(ref != 0, np.abs(ref), 1.0)
    if np.all(err <= tol):
        print(f"{name} OK, maximum relative error {np.max(err):.2e}")
        return True
    print(f"ERROR! {name}: OpenFOAM and reference values do not match"
          f"\nrelative error: {err}")
    return False


def plot(case, results):
    """Simulated and reference values against time, and final profiles."""
    import matplotlib.pyplot as plt

    times = np.array([float(t) for t in case.times])
    fig, axes = plt.subplots(2, len(results), squeeze=False,
                             figsize=(5 * len(results), 7))
    for (name, sim, ref, profile), (ax, ax_err) in zip(results, axes.T):
        ax.plot(times, sim, "x", color="firebrick", label="OpenFOAM")
        ax.plot(times, ref, "+", color="forestgreen", label="reference")
        ax.set_title(name)
        ax.legend()
        ax.grid()
        ax_err.plot(times, (sim - ref) / ref, "o", color="steelblue")
        ax_err.set_xlabel("time [s]")
        ax_err.set_ylabel("relative error")
        ax_err.grid()
        inset = ax.inset_axes([0.55, 0.35, 0.4, 0.4])
        inset.plot(profile, case.z, "x-", color="#0072B2", lw=0.8)
        inset.set_title("final profile", fontsize=8)
        inset.tick_params(labelsize=7)
    fig.tight_layout()
    plt.show()


def omega_rough_log_cell(case):
    """Reference omega in the wall-adjacent cell for roughOmegaWallFunction,
    from k in that cell."""
    us = BETA_STAR**0.25 * np.sqrt(case.k_cell[:, 0])
    return omega_rough_log(case.kn * us / case.nu,
                           case.y1 * us / case.nu) * us**2 / case.nu


def run_test(label, omega=None, k=None, tol=1e-3, cell=False, last=None):
    """Check the values of the case in the current directory and exit.

    omega, k: functions of the Case returning the reference values (None:
    the field is not checked).
    cell: compare the value in the wall-adjacent cell instead of the wall
    value.
    last: only use the last output times.
    """
    print(f" --- running test rough channel {label} --- ")
    case = Case(last=last)
    print(f"ks+ = {case.ksp.min():.3g} to {case.ksp.max():.3g}, "
          f"y1+ = {case.y1p.min():.3g} to {case.y1p.max():.3g}, "
          f"correlation {case.correlation}")

    results = []
    if omega is not None:
        sim = case.omega_cell[:, 0] if cell else case.omega_wall
        results.append(("omega", sim, omega(case), case.omega_cell[-1]))
    if k is not None:
        sim = case.k_cell[:, 0] if cell else case.k_wall
        results.append(("k", sim, k(case), case.k_cell[-1]))

    if not results:
        sys.exit("run_test: nothing to check (give omega and/or k)")
    success = all([check(n, s, r, tol) for n, s, r, _ in results])

    if "--plot" in sys.argv:
        plot(case, results)

    sys.exit(0 if success else 1)
