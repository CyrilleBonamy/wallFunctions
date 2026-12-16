# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Generate the analytical figures of the paper.

The wall values are evaluated in wall units (u_tau = nu = 1) from the
formulas implemented in the roughWallFunctions library (tests/wallLaws.py,
also used by the verification tests), so the curves
only depend on the roughness Reynolds number ks+ and, for the Knopp and
Lee omega conditions, on the first-cell distance y1+.

Usage:
    python3 make_figures.py      # writes PDF files next to this script
"""

import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tests"))
from wallLaws import (d0_plus, k_aupoix, k_knopp,  # noqa: E402
                      omega_aupoix, omega_fuhrman, omega_knopp, omega_lee,
                      omega_viscous, omega_wilcox)

# Okabe-Ito colours, same mapping as tutorials/PY/plot_tutoRoughChannel.py
STYLE = {
    "Wilcox": dict(color="#0072B2", ls="solid"),
    "Fuhrman": dict(color="#D55E00", ls="dashed"),
    "Knopp": dict(color="#009E73", ls="dashdot"),
    "Lee": dict(color="#CC79A7", ls="dotted", lw=2.5),
    "Aupoix": dict(color="#000000", ls="solid", lw=1.2),
    "Aupoix-Cole": dict(color="#7F7F7F", ls=(0, (3, 1)), lw=1.2),
}

# Figures are drawn at their printed width (text width of the OpenFOAM
# Journal class: 455 pt = 6.3 in) so that no text is reduced below the
# journal's minimum (80 % of the 10 pt body text) once included.
TEXTWIDTH = 6.3  # in

plt.rcParams.update(
    {
        "font.size": 10,
        "legend.fontsize": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "lines.linewidth": 1.8,
        "savefig.bbox": "tight",
    }
)


def figure_omega(ksp):
    y1_list = (1.0, 30.0)
    fig, axes = plt.subplots(1, 2, figsize=(TEXTWIDTH, 3.0), sharey=True)
    for ax, y1p in zip(axes, y1_list):
        ax.loglog(ksp, omega_wilcox(ksp), label="Wilcox", **STYLE["Wilcox"])
        ax.loglog(ksp, omega_fuhrman(ksp), label="Fuhrman", **STYLE["Fuhrman"])
        ax.loglog(ksp, omega_knopp(ksp, y1p), label="Knopp",
                  **STYLE["Knopp"])
        ax.loglog(ksp, omega_lee(ksp, y1p), label="Lee", **STYLE["Lee"])
        ax.loglog(ksp, omega_aupoix(ksp), label="Aupoix (Nikuradse)",
                  **STYLE["Aupoix"])
        ax.loglog(ksp, omega_aupoix(ksp, "Colebrook"),
                  label="Aupoix (Colebrook)", **STYLE["Aupoix-Cole"])
        ax.axhline(omega_viscous(y1p), color="0.5", lw=0.8, ls=(0, (1, 2)))
        for ks_lim in (5.0, 70.0):
            ax.axvline(ks_lim, color="0.85", lw=0.8, zorder=0)
        ax.set_xlabel(r"$k_s^+$")
        ax.set_title(rf"$y_1^+ = {y1p:g}$", fontsize=10)
        ax.grid(which="major", color="0.92", lw=0.6)
    axes[0].set_ylabel(r"$\omega_w^+ = \omega_w \nu / u_\tau^2$")
    axes[0].legend(frameon=False)
    fig.savefig(os.path.join(HERE, "omegaWall.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


def figure_k_d0(ksp):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(TEXTWIDTH, 2.8))
    ax1.semilogx(ksp, k_knopp(ksp), label="Knopp", **STYLE["Knopp"])
    ax1.semilogx(ksp, k_aupoix(ksp), label="Aupoix (Nikuradse)",
                 **STYLE["Aupoix"])
    ax1.semilogx(ksp, k_aupoix(ksp, "Colebrook"), label="Aupoix (Colebrook)",
                 **STYLE["Aupoix-Cole"])
    ax1.set_xlabel(r"$k_s^+$")
    ax1.set_ylabel(r"$k_w^+ = k_w / u_\tau^2$")
    ax1.set_title("wall value of $k$", fontsize=10)
    ax1.legend(frameon=False)
    ax1.grid(color="0.92", lw=0.6)

    ax2.semilogx(ksp, d0_plus(ksp) / ksp, color="0.2")
    ax2.set_xlabel(r"$k_s^+$")
    ax2.set_ylabel(r"$\tilde d_0 / k_s$")
    ax2.set_title("modified hydrodynamic roughness", fontsize=10)
    ax2.grid(color="0.92", lw=0.6)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "kWallAndRoughness.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


def limiter_threshold(ksp, model):
    """First-cell distance y_c+ above which the viscous limiter is active."""
    yc = np.empty_like(ksp)
    for i, k in enumerate(ksp):
        # bisection on log(y1+): the rough/viscous ratio grows with y1+
        lo, hi = 1e-4, 1e4
        rough = omega_knopp if model == "Knopp" else omega_lee
        for _ in range(200):
            mid = np.sqrt(lo * hi)
            if rough(np.array([k]), mid)[0] < omega_viscous(mid):
                lo = mid
            else:
                hi = mid
        yc[i] = np.sqrt(lo * hi)
    return yc


def figure_threshold(ksp):
    # included at 0.55 \textwidth
    fig, ax = plt.subplots(figsize=(0.55 * TEXTWIDTH, 2.9))
    for model in ("Knopp", "Lee"):
        ax.loglog(ksp, limiter_threshold(ksp, model),
                  label=f"$y_c^+$, {model}", **STYLE[model])
    ax.loglog(ksp, 0.5433 * np.sqrt(ksp), color="0.5", lw=0.8,
              ls=(0, (1, 2)), label=r"$0.54\sqrt{k_s^+}$")
    for ks_lim in (5.0, 70.0):
        ax.axvline(ks_lim, color="0.85", lw=0.8, zorder=0)
    ax.set_xlabel(r"$k_s^+$")
    ax.set_ylabel(r"$y_1^+$")
    ax.set_ylim(0.05, 60)
    # regimes, between the vertical lines
    for x, name in ((2.2, "smooth"), (19.0, "transitional"),
                    (290.0, "fully rough")):
        ax.text(x, 45, name, ha="center", va="center", fontsize=8,
                color="0.45")
    # what sets omega_w on each side of the curves
    ax.text(1.15, 9.0, "viscous bound:\n" r"$\omega_w$ independent of $k_s$",
            ha="left", va="center", fontsize=8, color="0.25")
    ax.text(16.0, 0.12, "rough term:\n" r"$\omega_w$ depends on $k_s$",
            ha="center", va="center", fontsize=8, color="0.25")
    ax.grid(which="major", color="0.92", lw=0.6)
    ax.legend(frameon=False, loc="lower right", fontsize=8.5)
    fig.savefig(os.path.join(HERE, "limiterThreshold.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    ksp = np.logspace(-1, 3, 600)
    figure_omega(ksp)
    figure_k_d0(ksp)
    figure_threshold(np.logspace(0, 3, 200))
