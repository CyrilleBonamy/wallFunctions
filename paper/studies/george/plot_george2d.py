"""
Post-processing of the two-dimensional boundary layers (run_george2d.py).

    python3 plot_george2d.py [--work cases2d] [--work1d cases]

Extracts the profiles at the measurement station x = 2.90 m, prints the
friction velocity, the boundary-layer thickness delta_99.5, the momentum
thickness theta, the roughness function and the mean k+ over the inner
region, and writes
../../figures/george2dProfiles.pdf, with the one-dimensional channel
results (Knopp condition) for comparison.
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from fluidfoam import readof as rdf  # noqa: E402

from plot_george import (DATA, ELEMENT, FIGURES, STYLE, TITLES,  # noqa: E402
                         intercept, last_time, read_case)
from run_george import CASES, NU, ks_of  # noqa: E402
from run_george2d import RUNS  # noqa: E402

# numpy >= 2.0 renamed trapz to trapezoid
trapezoid = getattr(np, "trapezoid", None) or np.trapz

HERE = os.path.dirname(os.path.abspath(__file__))
X_MEAS = 2.90

# Drawn at the printed width (text width of the OpenFOAM Journal class,
# 455 pt = 6.3 in): no text below 80 % of the 10 pt body text once included
TEXTWIDTH = 6.3  # in

plt.rcParams.update({"font.size": 9.5, "axes.titlesize": "medium",
                     "axes.spines.top": False,
                     "axes.spines.right": False, "lines.linewidth": 1.4,
                     "savefig.bbox": "tight"})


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
    parser.add_argument("--work1d", default=os.path.join(HERE, "cases"))
    args = parser.parse_args()

    order = ("case0", "case2", "case4", "case6")
    fig, axes = plt.subplots(2, 4, figsize=(TEXTWIDTH, 4.8), sharey="row")
    a_smooth = None
    print(f"{'case':6s} {'run':14s} {'ks+':>5s} {'u_tau':>6s} {'err':>6s}"
          f" {'delta':>6s} {'d_exp':>6s} {'theta':>6s}"
          f" {'th_exp':>6s} {'dU+':>5s} {'dU+exp':>6s}"
          f" {'k+':>5s} {'k+exp':>6s}")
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
        sel_k = (yk >= lo) & (yk <= hi)
        k_exp = np.mean(kk[sel_k])
        ax_u, ax_k = axes[0, col], axes[1, col]
        for name in RUNS[case]:
            for dim in ("2D", "1D"):
                if dim == "1D" and name == "Fuhrman":
                    continue
                path = os.path.join(args.work if dim == "2D" else
                                    args.work1d, case, name)
                if not os.path.isfile(os.path.join(path, "log")):
                    continue
                if dim == "2D":
                    y, ux, k, us, ue, delta = profile_2d(path)
                else:
                    y, ux, k, us = read_case(path)
                    delta = CASES[case][0]
                    ue = ux.max()
                yp, up = y * us / NU, ux / us
                a = intercept(yp, up, lo * us / NU, hi * us / NU)
                if case == "case0" and dim == "2D":
                    a_smooth = a
                du = (a_smooth - a) if a_smooth is not None else np.nan
                sel = (y >= lo) & (y <= hi)
                kp = np.mean(k[sel] / us**2)
                th = momentum_thickness(y, ux, ue, delta)
                ksp = ks_of(case) * us / NU if du_exp > 0 else 0.0
                print(f"{case:6s} {dim + ' ' + name:14s} {ksp:5.0f}"
                      f" {us:6.3f} {us / ut_exp - 1:+6.1%}"
                      f" {delta * 1e3:6.1f} {d_exp * 1e3:6.1f}"
                      f" {th * 1e3:6.2f} {th_exp * 1e3:6.2f} {du:5.1f}"
                      f" {du_exp:6.1f} {kp:5.2f} {k_exp:6.2f}")
                style = dict(STYLE[name])
                if dim == "1D":
                    style.update(color="0.55", ls=(0, (1, 1)), lw=1.4)
                label = f"{name} ({dim})"
                ax_u.semilogx(yp, up, label=label, **style)
                ax_k.semilogx(y / delta, k / us**2, **style)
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
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.0))
    fig.savefig(os.path.join(FIGURES, "george2dProfiles.pdf"),
                metadata={"CreationDate": None})
    fig.savefig(os.path.join(HERE, "george2dProfiles.png"), dpi=90)
    plt.close(fig)


if __name__ == "__main__":
    main()
