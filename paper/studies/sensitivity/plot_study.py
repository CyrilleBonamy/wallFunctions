# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Post-processing of the sensitivity study (run_study.py).

    python3 plot_study.py [--work cases]

Writes ../../figures/gridSensitivity.pdf and
../../figures/roughnessFunction.pdf and prints the tables.

The roughness function is obtained, as in Lee (2018), by fitting
u+ = ln(z+)/kappa + A over 0.03 <= z/H <= 0.2; Delta U+ = A_s - A, with
A_s the intercept of the smooth OpenFOAM case (same model and grid).
"""

import argparse
import glob
import os
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from fluidfoam import readof as rdf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "..", "..", "figures")
DATA = os.path.join(HERE, "..", "..", "..", "tutorials", "DATA",
                    "Fuhrman2010")

NU = 9.6e-7
H = 0.062
KAPPA = 0.41
USTAR_EXP = 0.021
KS_REF = 9.9e-3

STYLE = {
    "Wilcox": dict(color="#0072B2", ls="solid", marker="o"),
    "Fuhrman": dict(color="#D55E00", ls="dashed", marker="s"),
    "Knopp": dict(color="#009E73", ls="dashdot", marker="^"),
    "Lee": dict(color="#CC79A7", ls="dotted", marker="v", lw=2.2),
    "Aupoix": dict(color="#000000", ls="solid", marker="X", lw=1.2),
    "Aupoix-Cole": dict(color="#7F7F7F", ls=(0, (3, 1)), marker="x", lw=1.2),
    "RoughLog": dict(color="#E69F00", ls="solid", marker="P", lw=2.0),
    "OF-rough": dict(color="#56B4E9", ls=(0, (5, 1, 1, 1)), marker="D"),
    "OF-rough-Cs0.33": dict(color="#56B4E9", ls=(0, (1, 1)), marker="d"),
    "OF-smooth": dict(color="0.45", ls=(0, (1, 1)), marker="x"),
}
# letters of the configuration table of the paper (Section 5.2)
LABEL = {
    "Wilcox": "A: Wilcox",
    "Fuhrman": r"B: Fuhrman ($K_r=180$)",
    "Knopp": "C: Knopp",
    "Lee": "D: Lee",
    "Aupoix": "E: Aupoix (Nikuradse)",
    "Aupoix-Cole": "F: Aupoix (Colebrook)",
    "RoughLog": r"G: roughOmega + nutkRough ($C_s=0.33$)",
    "OF-rough": r"H: OpenFOAM nutkRough ($C_s=0.5$)",
    "OF-rough-Cs0.33": r"I: OpenFOAM nutkRough ($C_s=0.33$)",
    "OF-smooth": "J: OpenFOAM smooth",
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
        "lines.linewidth": 1.5,
        "lines.markersize": 4,
        "savefig.bbox": "tight",
    }
)


WALL_FUNCTIONS = ("OF-rough", "OF-rough-Cs0.33", "RoughLog")


def converged(case):
    log = os.path.join(case, "log")
    if not os.path.isfile(log):
        return False
    with open(log) as f:
        return "\nEnd" in f.read()


def latest_time(case):
    times = [d for d in os.listdir(case) if re.fullmatch(r"[0-9.]+", d)
             and float(d) > 0]
    return max(times, key=float)


def read_case(case):
    t = latest_time(case)
    _, _, z = rdf.readmesh(case, verbose=False)
    ux = rdf.readvector(case, t, "U", verbose=False)[0]
    tau = rdf.readvector(case, t, "wallShearStress", boundary="roughWall",
                         verbose=False)[0, 0]
    return z, ux, np.sqrt(abs(tau))


def parse(case):
    m = re.match(r"(.+)_ks([\d.]+)mm_y([\d.]+)$", os.path.basename(case))
    return m.group(1), float(m.group(2)) * 1e-3, float(m.group(3))


def intercept(z, ux, us):
    sel = (z >= 0.03 * H) & (z <= 0.2 * H)
    return np.mean(ux[sel] / us - np.log(z[sel] * us / NU) / KAPPA)


def grid_study(work):
    u_dat, zu_dat = np.loadtxt(os.path.join(DATA, "u_rough.txt"),
                               unpack=True)
    res = {}
    for case in glob.glob(os.path.join(work, "grid", "*")):
        name, _, y1p_target = parse(case)
        if not converged(case):
            print(f"  diverged: {os.path.basename(case)}")
            continue
        z, ux, us = read_case(case)
        lz = np.log(z / KS_REF)
        rms = np.sqrt(np.mean((np.interp(np.log(zu_dat), lz, ux / us)
                               - u_dat) ** 2))
        res.setdefault(name, []).append((z[0] * us / NU, us, rms))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(TEXTWIDTH, 3.0))
    print("grid study (ks = 9.9 mm): y1+, u*/u*exp - 1, rms(u/u*)")
    for name, style in STYLE.items():
        if name not in res:
            continue
        y1p, us, rms = np.array(sorted(res[name])).T
        print(f"  {name:9s}", " ".join(
            f"[{a:5.2f} {b / USTAR_EXP - 1:+6.1%} {c:4.2f}]"
            for a, b, c in zip(y1p, us, rms)))
        ax1.semilogx(y1p, 100 * (us / USTAR_EXP - 1), label=LABEL[name],
                     **style)
        ax2.semilogx(y1p, rms, **style)
    ax1.axhline(0, color="0.6", lw=0.8)
    ax1.set_xlabel(r"$y_1^+$")
    ax1.set_ylabel(r"$u_\tau/u_\tau^{\mathrm{exp}} - 1$ (%)")
    ax2.set_xlabel(r"$y_1^+$")
    ax2.set_ylabel(r"$\delta u^+$")
    for ax in (ax1, ax2):
        ax.grid(which="major", color="0.92", lw=0.6)
    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncol=2,
               loc="upper center", bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "gridSensitivity.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


def roughness_function(work):
    def selected(case):
        name, _, y1p = parse(case)
        if name == "OF-smooth":
            return y1p == 1.0
        return y1p == (30.0 if name in WALL_FUNCTIONS else 1.0)

    cases = [c for c in glob.glob(os.path.join(work, "ks", "*"))
             if selected(c) and converged(c)]
    smooth = [c for c in cases if parse(c)[0] == "OF-smooth"][0]
    a_s = intercept(*read_case(smooth))
    print(f"smooth intercept A_s = {a_s:.2f}")
    res = {}
    for case in cases:
        name, ks, _ = parse(case)
        if name == "OF-smooth":
            continue
        z, ux, us = read_case(case)
        res.setdefault(name, []).append(
            (ks * us / NU, a_s - intercept(z, ux, us), z[0] * us / NU))

    # axes and legend on the right fill the text width
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    ksp = np.logspace(0, 3, 200)
    ax.semilogx(ksp, np.log(1 + 0.3 * ksp) / KAPPA, color="k", lw=1.0,
                label="Colebrook")
    ax.semilogx(ksp, np.log(ksp) / KAPPA + a_s - 8.5, color="k", lw=0.8,
                ls=(0, (2, 2)), label="Nikuradse, fully rough")
    print("roughness function: ks+, DeltaU+, y1+")
    for name, style in STYLE.items():
        if name not in res:
            continue
        ksp_s, du, y1p = np.array(sorted(res[name])).T
        values = " ".join(f"[{a:5.1f} {b:5.2f} {c:4.2f}]"
                          for a, b, c in zip(ksp_s, du, y1p))
        print(f"  {name:9s}", values)
        ax.semilogx(ksp_s, du, label=LABEL[name], **style)
    ax.set_xlabel(r"$k_s^+$")
    ax.set_ylabel(r"$\Delta U^+$")
    ax.set_ylim(bottom=-1)
    ax.grid(which="major", color="0.92", lw=0.6)
    ax.legend(frameon=False, loc="center left",
              bbox_to_anchor=(1.02, 0.5))
    fig.savefig(os.path.join(FIGS, "roughnessFunction.pdf"),
                metadata={"CreationDate": None})
    plt.close(fig)


def f3_study(work):
    print("F3 term (ks = 9.9 mm, y1+ ~ 1): u*/u*exp - 1 without -> with F3")
    for case in sorted(glob.glob(os.path.join(work, "f3", "*"))):
        name, _, _ = parse(case)
        ref = os.path.join(work, "grid", os.path.basename(case))
        if not (converged(case) and converged(ref)):
            print(f"  {name:9s} missing or diverged")
            continue
        us0 = read_case(ref)[2]
        us1 = read_case(case)[2]
        print(f"  {name:9s} {us0 / USTAR_EXP - 1:+6.1%} -> "
              f"{us1 / USTAR_EXP - 1:+6.1%}")


def kbc_study(work):
    """Combination of each omega condition with each k condition."""
    u_dat, zu_dat = np.loadtxt(os.path.join(DATA, "u_rough.txt"),
                               unpack=True)
    smooth = os.path.join(work, "ks", "OF-smooth_ks9.9mm_y1")
    a_s = intercept(*read_case(smooth))
    rows = {}
    for case in sorted(glob.glob(os.path.join(work, "kbc", "*"))):
        label, ks, _ = parse(case)
        omega, k_name = label.split("+", 1)
        key = (omega, k_name)
        if not converged(case):
            rows.setdefault(key, {})[ks] = None
            continue
        z, ux, us = read_case(case)
        t = latest_time(case)
        kw = rdf.readscalar(case, t, "k", boundary="roughWall",
                            verbose=False)[0]
        nutw = rdf.readscalar(case, t, "nut", boundary="roughWall",
                              verbose=False)[0]
        lz = np.log(z / KS_REF)
        rms = np.sqrt(np.mean((np.interp(np.log(zu_dat), lz, ux / us)
                               - u_dat) ** 2))
        ksp = ks * us / NU
        rows.setdefault(key, {})[ks] = dict(
            err=us / USTAR_EXP - 1, rms=rms, ksp=ksp,
            du=a_s - intercept(z, ux, us),
            cole=np.log(1 + 0.3 * ksp) / KAPPA,
            kw=kw / us**2, nutw=nutw / NU)
    print("k conditions: ks = 9.9 mm [u*err, rms u, kw/u*2, nutw/nu, dU+ - "
          "Colebrook] | ks = 1.5 mm [ks+, dU+, Colebrook]")
    for (omega, k_name), r in rows.items():
        a, b = r.get(9.9e-3, "n/a"), r.get(1.5e-3, "n/a")
        line = f"  {omega:12s} {k_name:9s}"
        if isinstance(a, str):
            line += f" {a}"
        elif a is None:
            line += " diverged"
        else:
            line += (f" {a['err']:+6.1%} {a['rms']:5.2f} {a['kw']:5.2f}"
                     f" {a['nutw']:7.1f} {a['du'] - a['cole']:+5.2f}")
        if isinstance(b, str):
            line += f" | {b}"
        elif b is None:
            line += " | diverged"
        else:
            line += (f" | {b['ksp']:5.1f} {b['du']:5.2f}"
                     f" {b['cole']:5.2f}")
        print(line)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", default=os.path.join(HERE, "cases"))
    args = parser.parse_args()
    grid_study(args.work)
    roughness_function(args.work)
    f3_study(args.work)
    kbc_study(args.work)


if __name__ == "__main__":
    main()
