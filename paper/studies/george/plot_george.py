"""
Post-processing of the George (2005) boundary layers (run_george.py).

    python3 plot_george.py [--work cases]

Writes ../../figures/georgeProfiles.pdf and prints, for each case and
condition, the friction velocity, the roughness function and the r.m.s.
differences with the measured u+ and k+ in the inner region,
3 k < y - eps < 0.2 delta, above the layer where the flow depends on the
position relative to the elements (George 2005, Sec. 4.2).

The measured profiles are local (x/D = 0.5, z/d = 0); the wall distance
of the measurements is counted from the displaced origin eps (Table 4.1),
that of the simulations from the virtual wall.
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from fluidfoam import readof as rdf  # noqa: E402

from run_george import CASES, KAPPA, NU, ROUGH_CONDITIONS, ks_of  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
FIGURES = os.path.join(HERE, "..", "..", "figures")

# element height k [m] and eps+ (George 2005, Table 4.1)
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

plt.rcParams.update(
    {
        "font.size": 9.5, "axes.titlesize": "medium",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "lines.linewidth": 1.4,
        "savefig.bbox": "tight",
    }
)


def last_time(path):
    times = [d for d in os.listdir(path)
             if d.replace(".", "", 1).isdigit() and d != "0"]
    return max(times, key=float)


def read_case(path):
    time = last_time(path)
    _, _, z = rdf.readmesh(path, verbose=False)
    ux = rdf.readvector(path, time, "U", verbose=False)[0]
    k = rdf.readscalar(path, time, "k", verbose=False)
    tau = rdf.readvector(path, time, "wallShearStress", boundary="roughWall",
                         verbose=False)[0, 0]
    return z, ux, k, np.sqrt(abs(tau))


def intercept(yplus, uplus, lo, hi):
    """Mean of u+ - ln(y+)/kappa over lo <= y+ <= hi."""
    sel = (yplus >= lo) & (yplus <= hi)
    return np.mean(uplus[sel] - np.log(yplus[sel]) / KAPPA)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", default=os.path.join(HERE, "cases"))
    args = parser.parse_args()

    # smooth intercept of the model (OF-smooth, smooth case)
    z, ux, _, us = read_case(os.path.join(args.work, "case0", "OF-smooth"))
    h0 = CASES["case0"][0]
    a_smooth = intercept(z * us / NU, ux / us, 50, 0.2 * h0 * us / NU)
    print(f"smooth intercept of the model: {a_smooth:.2f}")

    order = ("case0", "case2", "case4", "case6")
    fig, axes = plt.subplots(2, 4, figsize=(TEXTWIDTH, 4.8), sharey="row")
    print(f"{'case':6s} {'condition':12s} {'ks+':>5s} {'u_tau':>6s}"
          f" {'err':>6s} {'dU+':>5s} {'dU+exp':>6s} {'rms_u':>6s}"
          f" {'rms_k':>6s}")
    for col, case in enumerate(order):
        delta, ut_exp, du_exp = CASES[case]
        kel, eps_plus = ELEMENT[case]
        eps = eps_plus * NU / ut_exp
        num = case[-1]
        yu, uu = np.loadtxt(os.path.join(DATA,
                                         f"Uplus_case{num}_George.txt"),
                            unpack=True)
        yk, kk = np.loadtxt(os.path.join(DATA,
                                         f"kplus_case{num}_George.txt"),
                            unpack=True)
        # U+ data are already given against (y - eps)+; the k data are
        # against y/delta, so shift them to the displaced origin [m]
        yk = yk * delta - eps
        # inner region compared with the simulations
        lo = max(3 * kel, 50 * NU / ut_exp)
        hi = 0.2 * delta
        sel_u = (yu * NU / ut_exp >= lo) & (yu * NU / ut_exp <= hi)
        sel_k = (yk >= lo) & (yk <= hi)
        ax_u, ax_k = axes[0, col], axes[1, col]
        names = ("OF-smooth",) if case == "case0" else ROUGH_CONDITIONS
        for name in names:
            path = os.path.join(args.work, case, name)
            log = os.path.join(path, "log")
            if not os.path.isfile(log) or "\nEnd" not in open(log).read():
                continue
            z, ux, k, us = read_case(path)
            yp, up = z * us / NU, ux / us
            du = a_smooth - intercept(yp, up, lo * us / NU, hi * us / NU)
            rms_u = np.sqrt(np.mean(
                (np.interp(np.log(yu[sel_u]), np.log(yp), up)
                 - uu[sel_u]) ** 2))
            rms_k = np.sqrt(np.mean(
                (np.interp(np.log(yk[sel_k]), np.log(z), k / us**2)
                 - kk[sel_k]) ** 2))
            ksp = ks_of(case) * us / NU if du_exp > 0 else 0.0
            print(f"{case:6s} {name:12s} {ksp:5.0f} {us:6.3f}"
                  f" {us / ut_exp - 1:+6.1%} {du:5.1f} {du_exp:6.1f}"
                  f" {rms_u:6.2f} {rms_k:6.2f}")
            ax_u.semilogx(yp, up, label=name, **STYLE[name])
            ax_k.semilogx(z / delta, k / us**2, **STYLE[name])
        mk = dict(color="0.15", marker="o", s=10, facecolors="none",
                  zorder=5, lw=0.7)
        ax_u.scatter(yu, uu, label="George (2005)", **mk)
        ax_k.scatter(yk / delta, kk, **mk)
        for ax, x in ((ax_u, (lo * ut_exp / NU, hi * ut_exp / NU)),
                      (ax_k, (lo / delta, hi / delta))):
            ax.axvspan(*x, color="0.93", zorder=0)
            ax.grid(which="major", color="0.92", lw=0.6)
        ax_u.set_xlim(10, 1e4)
        ax_k.set_xlim(1e-3, 1)
        ax_u.set_title(TITLES[case])
        ax_u.set_xlabel(r"$y^+$")
        ax_k.set_xlabel(r"$y/\delta$")
    axes[0, 0].set_ylabel(r"$u^+$")
    axes[1, 0].set_ylabel(r"$k^+$")
    axes[0, 0].set_ylim(0, 30)
    axes[1, 0].set_ylim(0, 9)
    handles, labels = [], []
    for ax in (axes[0, 0], axes[0, 1]):
        for hd, lb in zip(*ax.get_legend_handles_labels()):
            if lb not in labels:
                handles.append(hd)
                labels.append(lb)
    fig.tight_layout()
    # legend below the panels, clear of the titles
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.0))
    fig.savefig(os.path.join(FIGURES, "georgeProfiles.pdf"),
                metadata={"CreationDate": None})
    fig.savefig(os.path.join(HERE, "georgeProfiles.png"), dpi=90)
    plt.close(fig)


if __name__ == "__main__":
    main()
