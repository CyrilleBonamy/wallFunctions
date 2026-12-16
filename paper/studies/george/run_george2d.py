# This file is part of roughWallFunctions
# (https://github.com/SedFoam/wallFunctions).
# Copyright (C) 2026 CNRS, UGA, Grenoble INP
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Two-dimensional, spatially developing boundary layers of George (2005),
Section 5.3 of the paper (post-processing: plot_george2d.py).

The boundary layers develop over the rough fetch, so they are computed
on a flat plate:
- flat plate from x = 0 (blunt leading edge that trips the boundary layer
  in the experiments), smooth up to x = 0.46 m, rough from 0.46 m to the
  end of the domain (fetch of 2.44 m upstream of the measurement station
  at x = 2.90 m, George 2005, Fig. 2.1);
- uniform inflow U_e with a symmetry plane 0.1 m upstream of the plate,
  slip condition at the top (y = 0.5 m), zero gradient at the outlet;
- pimpleFoam with local time stepping (localEuler) up to the steady state,
  k-omega SST, first cell centre at y+ < 1; the run stops when the
  initial residuals of p, U, k and omega fall below 1e-5, 2e-6, 1e-7
  and 1e-7 (plateau of the local time stepping, about 2000 iterations;
  continuing to 13000 iterations changes u_tau by less than 0.03 %).

The rough cases are run with all the conditions of the library, with
the same k conditions as in the channel (run_study.CONDITIONS). George
(2005) gives the roughness function DeltaU+ (log law with kappa = 0.40
and C = 5.1) but no sand-grain roughness; ks is defined by the fully
rough law of Nikuradse written with the same constants,
U+ = ln(y/ks)/kappa + 8.5, that is ks+ = exp(kappa (DeltaU+ + 8.5 - C)).
RoughLog (roughOmegaWallFunction + nutkRoughWallFunction) is run on a
grid whose first cell centre lies at y+ ~ 30 (based on the measured
u_tau), with the standard wall functions on the smooth part of the
plate.

Two runs need special settings:
- Wilcox on case6 becomes unstable with a maximum Courant number of 5;
  it is run with 2, starting from the converged Knopp solution
  (mapFields), which must therefore be computed first;
- RoughLog on case4 and case6: on the coarse grids the residuals level
  off above the thresholds, so the run length is fixed (u_tau is then
  unchanged to four digits over the last 1000 iterations).

Usage (OpenFOAM environment loaded, libroughWallFunctions.so reachable):
    nice -10 python3 run_george2d.py --work cases2d --jobs 4
"""

import argparse
import math
import os
import sys
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "sensitivity"))
from run_study import CONDITIONS, run_case  # noqa: E402

NU = 1.65576e-5  # air, George (2005), Table 4.1
KAPPA, C_SMOOTH, B_ROUGH = 0.40, 5.1, 8.5

# case: (delta [m], u_tau [m/s], DeltaU+), George (2005), Table 4.1
CASES = {
    "case0": (39.00e-3, 0.966, 0.0),  # smooth wall
    "case2": (51.20e-3, 1.144, 4.6),  # h_e = 0.38 mm, staggered
    "case4": (58.70e-3, 1.295, 8.1),  # h_e = 0.76 mm, staggered
    "case6": (70.41e-3, 1.420, 10.7),  # h_e = 1.52 mm, staggered
}

X_IN, X_ROUGH, X_OUT = -0.1, 0.46, 3.3  # m
HEIGHT = 0.5  # m
DY1 = 1.5e-5  # first cell height [m]: y1+ ~ 0.4-0.6
COARSE_Y1PLUS = 30.0  # RoughLog: first cell centre in the log layer
RATIO = 1.06  # wall-normal expansion ratio
DX = 5e-3  # streamwise cell size on the plate [m]
U_E = {"case0": 26.97, "case2": 27.34, "case4": 27.37, "case6": 27.20}
ROUGH = ("Wilcox", "Fuhrman", "Knopp", "Lee", "Aupoix", "Aupoix-Cole",
         "RoughLog")
RUNS = {"case0": ("OF-smooth",), "case2": ROUGH, "case4": ROUGH,
        "case6": ROUGH}
SMOOTH = CONDITIONS["OF-smooth"]
ITERATIONS = 30000  # upper bound, stopped on residuals
END_TIME = {("case4", "RoughLog"): 19000, ("case6", "RoughLog"): 15000}
MAX_CO = {("case6", "Wilcox"): 2}
START_FROM = {("case6", "Wilcox"): "Knopp"}

HEADER = """FoamFile
{{
    version     2.0;
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""


def ks_of(case):
    """Equivalent sand-grain roughness [m] from DeltaU+ (Nikuradse)."""
    _, utau, du = CASES[case]
    return math.exp(KAPPA * (du + B_ROUGH - C_SMOOTH)) * NU / utau


def write(path, cls, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEADER.format(cls=cls, obj=obj) + body)


def entries(text):
    return "\n".join("        " + e.strip() + ";"
                     for e in text.split(";") if e.strip())


def first_cell(case, name):
    """Height of the first cell [m]."""
    if name == "RoughLog":
        return 2 * COARSE_Y1PLUS * NU / CASES[case][1]
    return DY1


def block_mesh(dy1=DY1):
    ny = math.ceil(math.log(1 + HEIGHT * (RATIO - 1) / dy1)
                   / math.log(RATIO))
    gy = RATIO ** (ny - 1)
    n_in = 20
    n_s = round((X_ROUGH - 0.0) / DX)
    n_r = round((X_OUT - X_ROUGH) / DX)
    xs = (X_IN, 0.0, X_ROUGH, X_OUT)
    vertices = []
    for z in (0.0, 0.01):
        for y in (0.0, HEIGHT):
            for x in xs:
                vertices.append(f"    ({x} {y} {z})")

    def v(i, top, front):
        return i + 4 * top + 8 * front

    blocks, faces = [], {"inlet": [], "outlet": [], "top": [],
                         "symmetry": [], "smoothWall": [], "roughWall": [],
                         "frontAndBack": []}
    for i, n in enumerate((n_in, n_s, n_r)):
        hexa = (v(i, 0, 0), v(i + 1, 0, 0), v(i + 1, 1, 0), v(i, 1, 0),
                v(i, 0, 1), v(i + 1, 0, 1), v(i + 1, 1, 1), v(i, 1, 1))
        gx = 0.2 if i == 0 else 1.0  # refine towards the leading edge
        blocks.append(f"    hex ({' '.join(map(str, hexa))}) ({n} {ny} 1)"
                      f" simpleGrading ({gx} {gy:.6g} 1)")
        bottom = (v(i, 0, 0), v(i, 0, 1), v(i + 1, 0, 1), v(i + 1, 0, 0))
        faces[("symmetry", "smoothWall", "roughWall")[i]].append(bottom)
        faces["top"].append((v(i, 1, 0), v(i + 1, 1, 0), v(i + 1, 1, 1),
                             v(i, 1, 1)))
        faces["frontAndBack"].append(hexa[:4][::-1])
        faces["frontAndBack"].append(hexa[4:])
    faces["inlet"].append((v(0, 0, 0), v(0, 1, 0), v(0, 1, 1), v(0, 0, 1)))
    faces["outlet"].append((v(3, 0, 0), v(3, 0, 1), v(3, 1, 1), v(3, 1, 0)))
    types = {"inlet": "patch", "outlet": "patch", "top": "patch",
             "symmetry": "symmetryPlane", "smoothWall": "wall",
             "roughWall": "wall", "frontAndBack": "empty"}
    bnd = []
    for name, fl in faces.items():
        fs = "\n".join("            (" + " ".join(map(str, f)) + ")"
                       for f in fl)
        bnd.append(f"    {name}\n    {{\n        type {types[name]};\n"
                   f"        faces\n        (\n{fs}\n        );\n    }}")
    return ("scale 1;\n\nvertices\n(\n" + "\n".join(vertices)
            + "\n);\n\nblocks\n(\n" + "\n".join(blocks)
            + "\n);\n\nboundary\n(\n" + "\n".join(bnd) + "\n);\n")


def field(dim, internal, patches):
    body = f"dimensions      {dim};\n\ninternalField   {internal};\n\n"
    body += "boundaryField\n{\n"
    for name, text in patches.items():
        body += f"    {name}\n    {{\n{entries(text)}\n    }}\n"
    return body + "}\n"


def make_case(work, case, name):
    path = os.path.join(work, case, name)
    if os.path.isdir(path):
        return path
    ue = U_E[case]
    ks = ks_of(case) if CASES[case][2] > 0 else 1e-6
    k_in = 1.5 * (0.005 * ue) ** 2  # 0.5 % turbulence intensity
    om_in = k_in / (10 * NU)  # nu_t/nu = 10
    rough = [e.format(ks=f"{ks:.6g}") for e in CONDITIONS[name]]
    common = {"symmetry": "type symmetryPlane",
              "frontAndBack": "type empty"}
    sysdir = os.path.join(path, "system")
    write(os.path.join(sysdir, "blockMeshDict"), "dictionary",
          "blockMeshDict", block_mesh(first_cell(case, name)))
    write(os.path.join(sysdir, "controlDict"), "dictionary", "controlDict",
          f"""application     pimpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {END_TIME.get((case, name), ITERATIONS)};
deltaT          1;
writeControl    timeStep;
writeInterval   1000;
purgeWrite      2;
writeFormat     binary;
writePrecision  8;
writeCompression off;
timeFormat      general;
runTimeModifiable true;
libs            ("libroughWallFunctions.so");
functions
{{
    wallShearStress1
    {{
        type            wallShearStress;
        libs            (fieldFunctionObjects);
        patches         (smoothWall roughWall);
        writeControl    writeTime;
    }}
    yPlus1
    {{
        type            yPlus;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
    }}
    steadyState
    {{
        type            runTimeControl;
        libs            (utilityFunctionObjects);
        conditions
        {{
            pResidual
            {{
                type            equationInitialResidual;
                groupID         1;
                fields          (p);
                value           1e-5;
                mode            minimum;
            }}
            UResidual
            {{
                type            equationInitialResidual;
                groupID         1;
                fields          (U);
                value           2e-6;
                mode            minimum;
            }}
            kResidual
            {{
                type            equationInitialResidual;
                groupID         1;
                fields          (k);
                value           1e-7;
                mode            minimum;
            }}
            omegaResidual
            {{
                type            equationInitialResidual;
                groupID         1;
                fields          (omega);
                value           1e-7;
                mode            minimum;
            }}
        }}
        satisfiedAction end;
    }}
}}
""")
    write(os.path.join(sysdir, "fvSchemes"), "dictionary", "fvSchemes",
          """ddtSchemes { default localEuler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,k)      bounded Gauss limitedLinear 1;
    div(phi,omega)  bounded Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
wallDist { method meshWave; }
""")
    write(os.path.join(sysdir, "fvSolution"), "dictionary", "fvSolution",
          """solvers
{
    "p(Final)?"
    {
        solver          GAMG;
        tolerance       1e-10;
        relTol          0.1;
        smoother        DICGaussSeidel;
    }
    "(U|k|omega)(Final)?"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-10;
        relTol          0.1;
    }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 1;
    nCorrectors     2;
    nNonOrthogonalCorrectors 0;
    maxCo           5;
    rDeltaTSmoothingCoeff 0.1;
    rDeltaTDampingCoeff 1;
}
relaxationFactors
{
    equations { "U.*" 0.9; "k.*" 0.7; "omega.*" 0.7; }
}
""".replace("maxCo           5;",
            f"maxCo           {MAX_CO.get((case, name), 5)};"))
    write(os.path.join(path, "constant", "transportProperties"),
          "dictionary", "transportProperties",
          f"transportModel  Newtonian;\nnu              {NU};\n")
    write(os.path.join(path, "constant", "turbulenceProperties"),
          "dictionary", "turbulenceProperties",
          "simulationType  RAS;\nRAS\n{\n    RASModel        kOmegaSST;\n"
          "    turbulence      on;\n    printCoeffs     on;\n}\n")
    zero = os.path.join(path, "0")
    write(os.path.join(zero, "U"), "volVectorField", "U", field(
        "[0 1 -1 0 0 0 0]", f"uniform ({ue} 0 0)",
        {"inlet": "type fixedValue; value uniform (%g 0 0)" % ue,
         "outlet": "type zeroGradient", "top": "type slip",
         "smoothWall": "type noSlip", "roughWall": "type noSlip",
         **common}))
    write(os.path.join(zero, "p"), "volScalarField", "p", field(
        "[0 2 -2 0 0 0 0]", "uniform 0",
        {"inlet": "type zeroGradient",
         "outlet": "type fixedValue; value uniform 0",
         "top": "type zeroGradient", "smoothWall": "type zeroGradient",
         "roughWall": "type zeroGradient", **common}))
    for fname, dim, val, i in (("k", "[0 2 -2 0 0 0 0]", k_in, 0),
                               ("omega", "[0 0 -1 0 0 0 0]", om_in, 1),
                               ("nut", "[0 2 -1 0 0 0 0]", 0.0, 2)):
        free = ("type calculated; value uniform 0" if fname == "nut" else
                f"type fixedValue; value uniform {val:.6g}")
        write(os.path.join(zero, fname), "volScalarField", fname, field(
            dim, f"uniform {val:.6g}",
            {"inlet": free,
             "outlet": ("type calculated; value uniform 0"
                        if fname == "nut" else "type zeroGradient"),
             "top": ("type calculated; value uniform 0"
                     if fname == "nut" else "type zeroGradient"),
             "smoothWall": SMOOTH[i].replace("$internalField",
                                             f"uniform {val:.6g}"),
             "roughWall": rough[i].replace("$internalField",
                                           f"uniform {val:.6g}"),
             **common}))
    with open(os.path.join(path, "Allrun"), "w") as f:
        f.write("#!/bin/sh\ncd \"${0%/*}\" || exit 1\n"
                "blockMesh > log.blockMesh 2>&1\n")
        if (case, name) in START_FROM:
            # same mesh: map the converged solution of another condition,
            # keeping the boundary conditions of this case
            f.write(f"mapFields ../{START_FROM[(case, name)]} -consistent"
                    " -sourceTime latestTime > log.mapFields 2>&1\n"
                    "rm -f 0/wallShearStress 0/yPlus\n")
        f.write("pimpleFoam > log 2>&1\n")
    os.chmod(os.path.join(path, "Allrun"), 0o755)
    return path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", default=os.path.join(HERE, "cases2d"))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--only", nargs="*", help="case/condition to run")
    args = parser.parse_args()
    paths = [make_case(args.work, c, n) for c, names in RUNS.items()
             for n in names]
    if args.only:
        paths = [p for p in paths
                 if os.path.relpath(p, args.work) in args.only]
    # runs that start from another solution go in a second pass
    late = {os.path.join(args.work, c, n) for c, n in START_FROM}
    with Pool(args.jobs) as pool:
        for batch in ([p for p in paths if p not in late],
                      [p for p in paths if p in late]):
            for path, status in pool.imap_unordered(run_case, batch):
                print(f"{status:6s} {os.path.relpath(path, args.work)}",
                      flush=True)


if __name__ == "__main__":
    main()
