# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Sensitivity study of the rough-wall conditions in the rough open channel
of Fuhrman et al. (2010), compared with the standard OpenFOAM wall
functions.

Section 5.2 of the paper (post-processing: plot_study.py). Four series
of cases are generated from tutorials/roughChannel/Knopp:
- grid: ks = 9.9 mm (ks+ ~ 200) and a first-cell distance y1+ from 0.3
  to 40 (estimated with u* = 0.021 m/s);
- ks: y1+ ~ 1 and ks from 0.2 to 9.9 mm (hydraulically smooth to fully
  rough regimes);
- f3: the reference case (ks = 9.9 mm, y1+ ~ 1) with the F3 term of
  Hellsten (1998) in the k-omega SST model;
- kbc: k conditions, see below.

The grid and ks series are run with the low-Reynolds-number conditions
of the library (Wilcox, Fuhrman, Knopp, Lee and Aupoix with the
Nikuradse and Colebrook correlations), the high-Reynolds-number
roughOmegaWallFunction (with nutkRoughWallFunction, Cs = 0.33) and
standard OpenFOAM settings: omegaWallFunction with nutkWallFunction
(smooth) or nutkRoughWallFunction (Cs = 0.5, the usual value, and
Cs = 0.33). In the ks series the wall-function treatments are run at
y1+ ~ 30, the others at y1+ ~ 1.
The kbc series combines each low-Reynolds-number omega condition
with four wall conditions on k (zero gradient, k = 0, Knopp, Aupoix), at
y1+ ~ 1 and ks = 9.9 mm (fully rough) and 1.5 mm (transitional). The
coefficients of the omega conditions are kept unchanged (Kr = 180 for
Fuhrman), to isolate the effect of the k condition. With k = 0, the
Fuhrman condition is also run with Kr = 80 (Fuhrman et al. 2010), and
the k = 0 cases are repeated with the F3 term.

Usage (OpenFOAM environment loaded, libroughWallFunctions.so reachable):
    nice -10 python3 run_study.py --work cases --jobs 4
"""

import argparse
import math
import os
import re
import shutil
import subprocess
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "..", "..", "..", "tutorials", "roughChannel",
                        "Knopp")

NU = 9.6e-7
H = 0.062
USTAR_EST = 0.021
KS_REF = 9.9e-3
MAX_RATIO = 1.05  # maximum cell-to-cell expansion ratio

GRID_Y1PLUS = (0.3, 1.0, 3.0, 5.0, 10.0, 20.0, 40.0)
KS_VALUES = (0.2e-3, 0.5e-3, 1.5e-3, 4.0e-3, 9.9e-3)
KS_Y1PLUS = 1.0
KS_Y1PLUS_WF = 30.0  # wall-function treatments in the ks series
WALL_FUNCTIONS = ("OF-smooth", "OF-rough", "OF-rough-Cs0.33", "RoughLog")
KBC_OMEGA = ("Wilcox", "Fuhrman", "Knopp", "Lee", "Aupoix")
KBC_KS = (9.9e-3, 1.5e-3)
K_CONDITIONS = {
    "kqR": "type kqRWallFunction; value $internalField;",
    "kzero": "type fixedValue; value uniform 0;",
    "kKnopp": "type knoppkWallFunction; kn {ks}; value $internalField;",
    "kAupoix": "type aupoixkWallFunction; kn {ks}; correlation Nikuradse;"
               " value $internalField;",
}
F3_CONDITIONS = ("Wilcox", "Fuhrman", "Knopp", "Lee", "Aupoix",
                 "Aupoix-Cole")

# wall treatments: (k, omega, nut) entries of the roughWall patch
CONDITIONS = {
    "Wilcox": (
        "type kqRWallFunction; value $internalField;",
        "type wilcoxOmegaWallFunction; kn {ks}; value $internalField;",
        "type calculated; value uniform 0;",
    ),
    "Fuhrman": (
        "type kqRWallFunction; value $internalField;",
        "type fuhrmanOmegaWallFunction; kn {ks}; kr2 180;"
        " value $internalField;",
        "type calculated; value uniform 0;",
    ),
    "Fuhrman-Kr80": (
        "type fixedValue; value uniform 0;",
        "type fuhrmanOmegaWallFunction; kn {ks}; kr2 80;"
        " value $internalField;",
        "type calculated; value uniform 0;",
    ),
    "Knopp": (
        "type knoppkWallFunction; kn {ks}; value $internalField;",
        "type knoppOmegaWallFunction; kn {ks}; value $internalField;",
        "type calculated; value uniform 0;",
    ),
    "Lee": (
        "type knoppkWallFunction; kn {ks}; value $internalField;",
        "type leeOmegaWallFunction; kn {ks}; value $internalField;",
        "type calculated; value uniform 0;",
    ),
    "Aupoix": (
        "type aupoixkWallFunction; kn {ks}; correlation Nikuradse;"
        " value $internalField;",
        "type aupoixOmegaWallFunction; kn {ks}; correlation Nikuradse;"
        " value $internalField;",
        "type calculated; value uniform 0;",
    ),
    "Aupoix-Cole": (
        "type aupoixkWallFunction; kn {ks}; correlation Colebrook;"
        " value $internalField;",
        "type aupoixOmegaWallFunction; kn {ks}; correlation Colebrook;"
        " value $internalField;",
        "type calculated; value uniform 0;",
    ),
    "RoughLog": (
        "type kqRWallFunction; value $internalField;",
        "type roughOmegaWallFunction; kn {ks}; value $internalField;",
        "type nutkRoughWallFunction; Ks uniform {ks}; Cs uniform 0.33;"
        " value uniform 0;",
    ),
    "OF-smooth": (
        "type kqRWallFunction; value $internalField;",
        "type omegaWallFunction; value $internalField;",
        "type nutkWallFunction; value uniform 0;",
    ),
    "OF-rough": (
        "type kqRWallFunction; value $internalField;",
        "type omegaWallFunction; value $internalField;",
        "type nutkRoughWallFunction; Ks uniform {ks}; Cs uniform 0.5;"
        " value uniform 0;",
    ),
    "OF-rough-Cs0.33": (
        "type kqRWallFunction; value $internalField;",
        "type omegaWallFunction; value $internalField;",
        "type nutkRoughWallFunction; Ks uniform {ks}; Cs uniform 0.33;"
        " value uniform 0;",
    ),
}


def mesh_parameters(dz1):
    """Number of cells and blockMesh grading for a first cell height dz1."""
    if 15 * dz1 >= H:
        return max(3, round(H / dz1)), 1.0
    n = math.ceil(math.log(1 + H * (MAX_RATIO - 1) / dz1)
                  / math.log(MAX_RATIO))
    lo, hi = 1.0 + 1e-9, MAX_RATIO
    for _ in range(200):  # ratio r such that dz1 (r^n - 1)/(r - 1) = H
        r = 0.5 * (lo + hi)
        if dz1 * (r**n - 1) / (r - 1) > H:
            hi = r
        else:
            lo = r
    return n, r ** (n - 1)


def set_patch(path, entries):
    """Replace the roughWall entries of a field file."""
    with open(path) as f:
        text = f.read()
    body = "\n".join("        " + e.strip() + ";"
                     for e in entries.split(";") if e.strip())
    text, count = re.subn(r"(    roughWall\n    \{\n).*?(\n    \})",
                          lambda m: m.group(1) + body + m.group(2), text,
                          flags=re.S)
    assert count == 1, path
    with open(path, "w") as f:
        f.write(text)


def make_case(work, series, name, ks, y1plus, f3=False, k_name=None):
    label = name if k_name is None else f"{name}+{k_name}"
    if f3 and k_name is not None:
        label += "+F3"
    case = os.path.join(work, series,
                        f"{label}_ks{ks * 1e3:g}mm_y{y1plus:g}")
    if os.path.isdir(case):
        # existing cases are kept: remove them after changing CONDITIONS
        return case

    def ignore(_, names):
        skip = {"postProcessing", "log", "polyMesh"}
        return [n for n in names
                if n in skip or re.fullmatch(r"[0-9.eE+-]+", n)]

    shutil.copytree(TEMPLATE, case, ignore=ignore)
    k_bc, omega_bc, nut_bc = (e.format(ks=ks) for e in CONDITIONS[name])
    if k_name is not None:
        k_bc = K_CONDITIONS[k_name].format(ks=ks)
    set_patch(os.path.join(case, "0_org", "k"), k_bc)
    set_patch(os.path.join(case, "0_org", "omega"), omega_bc)
    set_patch(os.path.join(case, "0_org", "nut"), nut_bc)
    n, grading = mesh_parameters(2 * y1plus * NU / USTAR_EST)
    bmd = os.path.join(case, "system", "blockMeshDict")
    with open(bmd) as f:
        text = f.read()
    text = re.sub(r"^nz\s+\d+;", f"nz    {n};", text, flags=re.M)
    text = re.sub(r"^gz\s+[\d.eE+-]+;", f"gz    {grading:.6g};", text,
                  flags=re.M)
    with open(bmd, "w") as f:
        f.write(text)
    if f3:
        tp = os.path.join(case, "constant", "turbulenceProperties")
        with open(tp) as f:
            text = f.read()
        text, count = re.subn(r"(RASModel\s+kOmegaSST;\n)",
                              r"\1\n    kOmegaSSTCoeffs\n    {\n"
                              r"        F3              yes;\n    }\n",
                              text)
        assert count == 1, tp
        with open(tp, "w") as f:
            f.write(text)
    return case


def run_case(case):
    if os.path.isfile(os.path.join(case, "log")):
        with open(os.path.join(case, "log")) as f:
            if "\nEnd" in f.read():
                return case, "done"
    status = subprocess.call(["./Allrun"], cwd=case,
                             stdout=subprocess.DEVNULL,
                             stderr=subprocess.DEVNULL)
    with open(os.path.join(case, "log")) as f:
        ok = status == 0 and "\nEnd" in f.read()
    return case, "ok" if ok else "FAILED"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", default=os.path.join(HERE, "cases"))
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()

    cases = []
    for name in CONDITIONS:
        if name == "Fuhrman-Kr80":
            continue  # k = 0 series only
        for y1p in GRID_Y1PLUS:
            cases.append(make_case(args.work, "grid", name, KS_REF, y1p))
        for ks in KS_VALUES:
            if name == "OF-smooth" and ks != KS_REF:
                continue  # independent of ks
            y1p = KS_Y1PLUS_WF if name in WALL_FUNCTIONS else KS_Y1PLUS
            cases.append(make_case(args.work, "ks", name, ks, y1p))
        if name == "OF-smooth":  # smooth reference for Delta U+
            cases.append(make_case(args.work, "ks", name, KS_REF, KS_Y1PLUS))
        if name in F3_CONDITIONS:
            cases.append(make_case(args.work, "f3", name, KS_REF, KS_Y1PLUS,
                                   f3=True))
    for name in KBC_OMEGA:
        for k_name in K_CONDITIONS:
            for ks in KBC_KS:
                cases.append(make_case(args.work, "kbc", name, ks,
                                       KS_Y1PLUS, k_name=k_name))
        cases.append(make_case(args.work, "kbc", name, KS_REF, KS_Y1PLUS,
                               f3=True, k_name="kzero"))
    for f3 in (False, True):
        for ks in KBC_KS:
            cases.append(make_case(args.work, "kbc", "Fuhrman-Kr80", ks,
                                   KS_Y1PLUS, f3=f3, k_name="kzero"))
    with Pool(args.jobs) as pool:
        for case, status in pool.imap_unordered(run_case, cases):
            print(f"{status:6s} {os.path.relpath(case, args.work)}",
                  flush=True)


if __name__ == "__main__":
    main()
