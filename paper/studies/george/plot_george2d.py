# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Post-processing of the two-dimensional boundary layers (run_george2d.py).

    python3 plot_george2d.py [--work cases2d]

Extracts the profiles at the measurement station x = 2.90 m, prints the
friction velocity, the boundary-layer thickness delta_99.5, the momentum
thickness theta, the roughness function, the r.m.s. difference with the
measured u+ and the mean k+ over the inner region, and writes
../../figures/georgeProfiles.pdf.

The measured profiles are local (x/D = 0.5, z/d = 0); the wall distance
of the measurements is counted from the displaced origin eps (George
2005, Table 4.1), that of the simulations from the virtual wall.
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from fluidfoam import readof as rdf  # noqa: E402

from run_george2d import CASES, KAPPA, NU, RUNS, ks_of  # noqa: E402

# numpy >= 2.0 renamed trapz to trapezoid
trapezoid = getattr(np, "trapezoid", None) or np.trapz

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIGURES = os.path.join(HERE, "..", "..", "figures")
X_MEAS = 2.90

# element height h_e [m] and eps+ (George 2005, Table 4.1)
ELEMENT = {"case0": (0.0, 0.0), "case2": (0.38e-3, 9.0),
           "case4": (0.76e-3, 19.0), "case6": (1.52e-3, 44.0)}
TITLES = {"case0": "smooth wall", "case2": r"G1, $h_e = 0.38$ mm",
          "case4": r"G2, $h_e = 0.76$ mm", "case6": r"G3, $h_e = 1.52$ mm"}

STYLE = {
    "OF-smooth": dict(color="#555555", ls="solid"),
    "Wilcox": dict(color="#0072B2", ls="solid"),
    "Fuhrman": dict(color="#D55E00", ls="dashed"),
    "Knopp": dict(color="#009E73", ls="dashdot"),
    "Lee": dict(color="#CC79A7", ls="dotted", lw=2.5),
    "Aupoix": dict(color="#000000", ls="solid", lw=1.2),
    "Aupoix-Cole": dict(color="#56B4E9", ls=(0, (3, 1, 1, 1, 1, 1))),
    "RoughLog": dict(color="#E69F00", ls=(0, (5, 1, 1, 1)), marker="o",
                     ms=2.5),
}

# Drawn at the printed width (text width of the OpenFOAM Journal class,
# 455 pt = 6.3 in): no text below 80 % of the 10 pt body text once included
TEXTWIDTH = 6.3  # in

plt.rcParams.update({"font.size": 9.5, "axes.titlesize": "medium",
                     "axes.spines.top": False,
                     "axes.spines.right": False, "lines.linewidth": 1.4,
                     "savefig.bbox": "tight"})


def last_time(path):
    times = [d for d in os.listdir(path)
             if d.replace(".", "", 1).isdigit() and d != "0"]
    return max(times, key=float)


def intercept(yplus, uplus, lo, hi):
    """Mean of u+ - ln(y+)/kappa over lo <= y+ <= hi."""
    sel = (yplus >= lo) & (yplus <= hi)
    return np.mean(uplus[sel] - np.log(yplus[sel]) / KAPPA)


def profile_2d(path):
    """Profiles at x = X_MEAS and friction velocity there."""
    time = last_time(path)
    x, y, _ = rdf.readmesh(path, verbose=False)
    xc = np.unique(np.round(x, 9))
    x0 = xc[np.argmin(abs(xc - X_MEAS))]
    sel = np.isclose(x, x0)
    order = np.argsort(y[sel])
    yy = y[sel][order]
    ux = rdf.readvector(path, time, "U", verbose=False)[0][sel][order]
    k = rdf.readscalar(path, time, "k", verbose=False)[sel][order]
    patch = "roughWall"
    xf, _, _ = rdf.readmesh(path, boundary=patch, verbose=False)
    tau = rdf.readvector(path, time, "wallShearStress", boundary=patch,
                         verbose=False)[0]
    xw = xf[: len(tau)] if np.ndim(xf) else xf
    utau = np.sqrt(abs(tau[np.argmin(abs(xw - X_MEAS))]))
    ue = ux.max()
    delta = np.interp(0.995 * ue, ux[: np.argmax(ux)], yy[: np.argmax(ux)])
    return yy, ux, k, utau, ue, delta


def momentum_thickness(y, u, ue, delta):
    """Momentum thickness, integrated from the wall to delta."""
    sel = (y >= 0) & (y <= delta)
    uu = u[sel]
    return float(trapezoid(uu / ue * (1 - uu / ue), y[sel]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", default=os.path.join(HERE, "cases2d"))
    args = parser.parse_args()

    order = ("case0", "case2", "case4", "case6")
    fig, axes = plt.subplots(2, 4, figsize=(TEXTWIDTH, 4.8), sharey="row")
    a_smooth = None
    print(f"{'case':6s} {'run':12s} {'ks+':>5s} {'y1+':>5s} {'u_tau':>6s}"
          f" {'err':>6s} {'delta':>6s} {'d_exp':>6s} {'theta':>6s}"
          f" {'th_exp':>6s} {'th_err':>6s} {'dU+':>5s} {'dU+exp':>6s}"
          f" {'diff':>6s}"
          f" {'rms_u':>5s} {'k+':>5s} {'k+exp':>6s}")
    for col, case in enumerate(order):
        d_exp, ut_exp, du_exp = CASES[case]
        kel, eps_plus = ELEMENT[case]
        eps = eps_plus * NU / ut_exp
        num = case[-1]
        yu, uu = np.loadtxt(os.path.join(DATA, f"Uplus_case{num}_George.txt"),
                            unpack=True)
        yk, kk = np.loadtxt(os.path.join(DATA, f"kplus_case{num}_George.txt"),
                            unpack=True)
        th_exp = momentum_thickness(yu * NU / ut_exp, uu * ut_exp,
                                    uu.max() * ut_exp, d_exp)
        yk = yk * d_exp - eps
        lo = max(3 * kel, 50 * NU / ut_exp)
        hi = 0.2 * d_exp
        sel_u = (yu * NU / ut_exp >= lo) & (yu * NU / ut_exp <= hi)
        sel_k = (yk >= lo) & (yk <= hi)
        k_exp = np.mean(kk[sel_k])
        ax_u, ax_k = axes[0, col], axes[1, col]
        for name in RUNS[case]:
            path = os.path.join(args.work, case, name)
            log = os.path.join(path, "log")
            if not os.path.isfile(log) or "\nEnd" not in open(log).read():
                print(f"{case:6s} {name:12s} not run or not finished")
                continue
            y, ux, k, us, ue, delta = profile_2d(path)
            yp, up = y * us / NU, ux / us
            a = intercept(yp, up, lo * us / NU, hi * us / NU)
            if case == "case0":
                a_smooth = a
            du = a_smooth - a
            rms_u = np.sqrt(np.mean(
                (np.interp(np.log(yu[sel_u]), np.log(yp), up)
                 - uu[sel_u]) ** 2))
            sel = (y >= lo) & (y <= hi)
            kp = np.mean(k[sel] / us**2)
            th = momentum_thickness(y, ux, ue, delta)
            ksp = ks_of(case) * us / NU if du_exp > 0 else 0.0
            print(f"{case:6s} {name:12s} {ksp:5.0f} {yp[0]:5.2f} {us:6.3f}"
                  f" {us / ut_exp - 1:+6.1%}"
                  f" {delta * 1e3:6.1f} {d_exp * 1e3:6.1f}"
                  f" {th * 1e3:6.2f} {th_exp * 1e3:6.2f}"
                  f" {th / th_exp - 1:+6.1%} {du:5.2f} {du_exp:6.1f}"
                  f" {du - du_exp:+6.3f}"
                  f" {rms_u:5.2f} {kp:5.2f} {k_exp:6.2f}")
            label = "OpenFOAM smooth" if name == "OF-smooth" else name
            ax_u.semilogx(yp, up, label=label, **STYLE[name])
            ax_k.semilogx(y / delta, k / us**2, **STYLE[name])
        if case == "case0":
            print(f"smooth intercept of the model (2D): {a_smooth:.2f}")
        mk = dict(color="0.15", marker="o", s=10, facecolors="none",
                  zorder=5, lw=0.7)
        ax_u.scatter(yu, uu, label="George (2005)", **mk)
        ax_k.scatter(yk / d_exp, kk, **mk)
        for ax, x in ((ax_u, (lo * ut_exp / NU, hi * ut_exp / NU)),
                      (ax_k, (lo / d_exp, hi / d_exp))):
            ax.axvspan(*x, color="0.93", zorder=0)
            ax.grid(which="major", color="0.92", lw=0.6)
        ax_u.set_xlim(10, 1e4)
        ax_k.set_xlim(1e-3, 1.2)
        ax_u.set_title(TITLES[case])
        ax_u.set_xlabel(r"$y^+$")
        ax_k.set_xlabel(r"$y/\delta$")
    axes[0, 0].set_ylabel(r"$u^+$")
    axes[1, 0].set_ylabel(r"$k^+$")
    axes[0, 0].set_ylim(0, 30)
    axes[1, 0].set_ylim(0, 9)
    handles, labels = [], []
    for ax in axes[0]:
        for hd, lb in zip(*ax.get_legend_handles_labels()):
            if lb not in labels:
                handles.append(hd)
                labels.append(lb)
    fig.tight_layout()
    # legend below the panels, clear of the titles
    fig.legend(handles, labels, loc="upper center", ncol=5, frameon=False,
               bbox_to_anchor=(0.5, 0.0))
    fig.savefig(os.path.join(FIGURES, "georgeProfiles.pdf"),
                metadata={"CreationDate": None})
    fig.savefig(os.path.join(HERE, "georgeProfiles.png"), dpi=90)
    plt.close(fig)


if __name__ == "__main__":
    main()
