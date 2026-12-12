"""
Rough-wall boundary layers of George (2005), staggered cylinders, computed
as one-dimensional channels in air with the conditions of the library.

The experiments are zero-pressure-gradient boundary layers. They are
represented by a channel of depth h = delta (symmetry plane at the top),
with a bulk velocity chosen to give the measured friction velocity. Only
the inner region (y < 0.2 delta) is compared.

George (2005) gives the roughness function DeltaU+ (log law with
kappa = 0.40 and C = 5.1) but no sand-grain roughness. The equivalent
sand-grain roughness is defined by the fully rough law of Nikuradse
written with the same constants, U+ = ln(y/ks)/kappa + 8.5, that is
ks+ = exp(kappa (DeltaU+ + 8.5 - C)).

Usage (OpenFOAM environment loaded, libroughWallFunctions.so reachable):
    nice -10 python3 run_george.py --work cases --jobs 4
"""

import argparse
import math
import os
import re
import shutil
import sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "sensitivity"))
from run_study import CONDITIONS, TEMPLATE, run_case, set_patch  # noqa: E402

NU = 1.65576e-5  # air, George (2005), Table 4.1
KAPPA, C_SMOOTH, B_ROUGH = 0.40, 5.1, 8.5
MAX_RATIO = 1.05

# case: (delta [m], u_tau [m/s], DeltaU+), George (2005), Table 4.1
CASES = {
    "case0": (39.00e-3, 0.966, 0.0),  # smooth wall
    "case2": (51.20e-3, 1.144, 4.6),  # k = 0.38 mm, staggered
    "case4": (58.70e-3, 1.295, 8.1),  # k = 0.76 mm, staggered
    "case6": (70.41e-3, 1.420, 10.7),  # k = 1.52 mm, staggered
}
ROUGH_CONDITIONS = ("Wilcox", "Fuhrman", "Knopp", "Lee", "Aupoix",
                    "Aupoix-Cole", "RoughLog")
Y1PLUS = {"RoughLog": 30.0, "OF-smooth": 1.0}  # default 1


def ks_of(case):
    """Equivalent sand-grain roughness [m] from DeltaU+ (Nikuradse)."""
    _, utau, du = CASES[case]
    return math.exp(KAPPA * (du + B_ROUGH - C_SMOOTH)) * NU / utau


def bulk_velocity(h, utau, du):
    """Bulk velocity of a channel with a log profile over the depth."""
    hplus = h * utau / NU
    return utau * (math.log(hplus) / KAPPA + C_SMOOTH - du - 1 / KAPPA)


def mesh_parameters(h, dz1):
    """Number of cells and blockMesh grading for a first cell height dz1."""
    if 15 * dz1 >= h:
        return max(3, round(h / dz1)), 1.0
    n = math.ceil(math.log(1 + h * (MAX_RATIO - 1) / dz1)
                  / math.log(MAX_RATIO))
    lo, hi = 1.0 + 1e-9, MAX_RATIO
    for _ in range(200):  # ratio r such that dz1 (r^n - 1)/(r - 1) = h
        r = 0.5 * (lo + hi)
        if dz1 * (r**n - 1) / (r - 1) > h:
            hi = r
        else:
            lo = r
    return n, r ** (n - 1)


def substitute(path, pattern, repl):
    with open(path) as f:
        text = f.read()
    text, count = re.subn(pattern, repl, text, flags=re.M)
    assert count == 1, (path, pattern)
    with open(path, "w") as f:
        f.write(text)


def make_case(work, case, name):
    h, utau, du = CASES[case]
    ks = ks_of(case) if du > 0 else 1e-6
    path = os.path.join(work, case, name)
    if os.path.isdir(path):
        return path

    def ignore(_, names):
        skip = {"postProcessing", "log", "polyMesh"}
        return [n for n in names
                if n in skip or re.fullmatch(r"[0-9.eE+-]+", n)]

    shutil.copytree(TEMPLATE, path, ignore=ignore)
    k_bc, omega_bc, nut_bc = (e.format(ks=f"{ks:.6g}")
                              for e in CONDITIONS[name])
    set_patch(os.path.join(path, "0_org", "k"), k_bc)
    set_patch(os.path.join(path, "0_org", "omega"), omega_bc)
    set_patch(os.path.join(path, "0_org", "nut"), nut_bc)
    ub = bulk_velocity(h, utau, du)
    substitute(os.path.join(path, "0_org", "k"),
               r"^internalField\s+.*;",
               f"internalField   uniform {utau**2:.4g};")
    substitute(os.path.join(path, "0_org", "omega"),
               r"^internalField\s+.*;",
               f"internalField   uniform "
               f"{utau / (math.sqrt(0.09) * KAPPA * h):.4g};")
    substitute(os.path.join(path, "0_org", "U"),
               r"^internalField\s+.*;",
               f"internalField   uniform ({ub:.4g} 0 0);")
    substitute(os.path.join(path, "constant", "fvOptions"),
               r"^\s*Ubar\s+.*;", f"    Ubar            ({ub:.4g} 0 0);")
    substitute(os.path.join(path, "constant", "transportProperties"),
               r"^nu\s+.*;", f"nu              nu [ 0 2 -1 0 0 0 0 ] {NU};")
    n, grading = mesh_parameters(h, 2 * Y1PLUS.get(name, 1.0) * NU / utau)
    bmd = os.path.join(path, "system", "blockMeshDict")
    substitute(bmd, r"^Hz\s+.*;", f"Hz    {h:.6g};")
    substitute(bmd, r"^nz\s+\d+;", f"nz    {n};")
    substitute(bmd, r"^gz\s+[\d.eE+-]+;", f"gz    {grading:.6g};")
    t_end = 100 * h / utau  # about 100 eddy turnover times
    cd = os.path.join(path, "system", "controlDict")
    substitute(cd, r"^endTime\s+.*;", f"endTime         {t_end:.3g};")
    substitute(cd, r"^deltaT\s+.*;", "deltaT          1e-5;")
    substitute(cd, r"^writeInterval\s+.*;",
               f"writeInterval   {t_end / 10:.3g};")
    substitute(cd, r"^maxDeltaT\s+.*;", "maxDeltaT       1e-2;")
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", default=os.path.join(HERE, "cases"))
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    for case in CASES:
        if CASES[case][2] > 0:
            print(f"{case}: ks = {ks_of(case) * 1e3:.3f} mm, "
                  f"ks+ = {ks_of(case) * CASES[case][1] / NU:.1f}")
    cases = [make_case(args.work, "case0", "OF-smooth")]
    for case in ("case2", "case4", "case6"):
        for name in ROUGH_CONDITIONS:
            cases.append(make_case(args.work, case, name))
    with Pool(args.jobs) as pool:
        for path, status in pool.imap_unordered(run_case, cases):
            print(f"{status:6s} {os.path.relpath(path, args.work)}",
                  flush=True)


if __name__ == "__main__":
    main()
