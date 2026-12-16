# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Rough open-channel results (tutorials/roughChannel) for the paper.

Run the six tutorials of the results table first (./Allrun in each case
directory), then:
    python3 plot_channel.py
Writes roughChannelProfiles.pdf and prints the table of converged values.

Velocity and k are scaled by the friction velocity of each simulation,
as the measurements of Fuhrman et al. (2010), so that the comparison does
not depend on the experimental u*, which is not given in the data files.
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from fluidfoam import readof as rdf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "tutorials")
DATA = os.path.join(ROOT, "DATA", "Fuhrman2010")

NU = 9.6e-7
KS = 9.9e-3
H = 0.062
USTAR_EXP = 0.021
TIME = "200"

CASES = {
    "Wilcox": dict(color="#0072B2", ls="solid"),
    "Fuhrman": dict(color="#D55E00", ls="dashed"),
    "Knopp": dict(color="#009E73", ls="dashdot"),
    "Lee": dict(color="#CC79A7", ls="dotted", lw=2.5),
    "Aupoix": dict(color="#000000", ls="solid", lw=1.2),
    "RoughLog": dict(color="#E69F00", ls=(0, (5, 1, 1, 1)), marker="o",
                     ms=3),
}

# Drawn at the printed width (text width of the OpenFOAM Journal class,
# 455 pt = 6.3 in): no text below 80 % of the 10 pt body text once included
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


def friction_velocity(path, time):
    tau = rdf.readvector(path, time, "wallShearStress", boundary="roughWall",
                         verbose=False)[0, 0]
    return np.sqrt(abs(tau))


def main():
    u_dat, zu_dat = np.loadtxt(os.path.join(DATA, "u_rough.txt"),
                               unpack=True)
    k_dat, zk_dat = np.loadtxt(os.path.join(DATA, "k_rough.txt"),
                               unpack=True)

    fig, (ax_u, ax_k) = plt.subplots(1, 2, figsize=(TEXTWIDTH, 3.4))
    print(f"{'case':8s} {'u*':>8s} {'err':>7s} {'ks+':>5s} {'y1+':>5s}"
          f" {'drift':>7s} {'Ub':>6s} {'rms_u':>6s} {'rms_k':>6s}")
    for name, style in CASES.items():
        path = os.path.join(ROOT, "roughChannel", name)
        _, _, z = rdf.readmesh(path, verbose=False)
        ux = rdf.readvector(path, TIME, "U", verbose=False)[0]
        k = rdf.readscalar(path, TIME, "k", verbose=False)
        us = friction_velocity(path, TIME)
        drift = us / friction_velocity(path, "160") - 1.0
        dz = np.diff(np.concatenate([[0.0], 0.5 * (z[1:] + z[:-1]), [H]]))
        ub = np.sum(ux * dz) / H
        # r.m.s. differences at the measurement points (log-z interpolation)
        lz = np.log(z / KS)
        rms_u = np.sqrt(np.mean((np.interp(np.log(zu_dat), lz, ux / us)
                                 - u_dat) ** 2))
        rms_k = np.sqrt(np.mean((np.interp(np.log(zk_dat), lz, k / us**2)
                                 - k_dat) ** 2))
        print(f"{name:8s} {us:8.5f} {us / USTAR_EXP - 1:+7.1%}"
              f" {KS * us / NU:5.0f} {z[0] * us / NU:5.2f}"
              f" {drift:+7.2%} {ub:6.3f} {rms_u:6.2f} {rms_k:6.3f}")
        ax_u.semilogy(ux / us, z / KS, label=name, **style)
        ax_k.plot(k / us**2, z / KS, **style)

    mk = dict(color="0.15", marker="o", s=14, facecolors="none", zorder=5,
              label="Fuhrman et al. (2010)")
    ax_u.scatter(u_dat, zu_dat, **mk)
    ax_k.scatter(k_dat, zk_dat, **mk)
    ax_u.set_xlabel(r"$u^+$")
    ax_u.set_ylabel(r"$y/k_s$")
    ax_k.set_xlabel(r"$k^+$")
    ax_k.set_yscale("log")
    for ax in (ax_u, ax_k):
        ax.set_ylim(1e-2, H / KS)
        ax.grid(which="major", color="0.92", lw=0.6)
    fig.tight_layout()
    # shared legend below the panels, so that it hides no curve
    handles, labels = ax_u.get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncol=4, loc="upper center",
               bbox_to_anchor=(0.5, 0.0))
    fig.savefig(os.path.join(HERE, "roughChannelProfiles.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


if __name__ == "__main__":
    main()
