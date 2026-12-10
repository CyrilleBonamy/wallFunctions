wallFunctions
============

[![Release](https://img.shields.io/badge/release-0.1-blue.svg)](http://github.com/SedFoam/wallFunctions)
[![OpenFOAM v26xx](https://img.shields.io/badge/OpenFOAM-v26xx-brightgreen.svg)](https://openfoam.com/)
[![OpenFOAM v25xx](https://img.shields.io/badge/OpenFOAM-v25xx-brightgreen.svg)](https://openfoam.com/)
[![OpenFOAM v24xx](https://img.shields.io/badge/OpenFOAM-v24xx-brightgreen.svg)](https://openfoam.com/)

This repository provides **wall functions** implementing **rough-wall boundary
conditions** for the turbulent quantities **k (turbulent kinetic energy)** and
**omega (specific dissipation rate)** of k-omega models in incompressible
flows. Developed at **LEGI**, this library extends the native wall functions
of OpenFOAM (ESI), in which no condition on k or omega depends on the
roughness height. It has been tested with OpenFOAM v2412 and v2606.

Available Models
----------------

 | Model Name                 | Description                                                                                   |
 |----------------------------|-----------------------------------------------------------------------------------------------|
 | `wilcoxOmegaWallFunction`  | Wilcox (1988, 1998) two-branch rough-wall omega, S_R = (50/ks+)^2 or 100/ks+.                 |
 | `fuhrmanOmegaWallFunction` | Wilcox (2006) rough-wall omega with coefficients `kr1`, `kr2` (Fuhrman et al. 2010).          |
 | `knoppOmegaWallFunction`   | Knopp et al. (2009) omega from the rough log layer at the wall, bounded by a viscous limiter. |
 | `knoppkWallFunction`       | Knopp et al. (2009) non-zero wall value of k, increasing with ks+.                            |
 | `leeOmegaWallFunction`     | Lee (2018) rough log-layer omega averaged over the first cell.                                |
 | `aupoixOmegaWallFunction`  | Aupoix (2015) omega, Nikuradse or Colebrook correlation.                                      |
 | `aupoixkWallFunction`      | Aupoix (2015) k, Nikuradse or Colebrook correlation.                                          |
 | `roughOmegaWallFunction`   | Rough log-layer omega for grids with the first cell in the log layer (blending as `omegaWallFunction`). |

All conditions read the equivalent sand-grain roughness height `kn` (m).
The formulations and their assessment are described in the paper in
`paper/` (see `paper/README.md`).

Recommended settings:

 - `fuhrmanOmegaWallFunction`: `kr2 180` with `kqRWallFunction` for k
   (Fuhrman et al. 2010), `kr2 80` with k = 0, `kr2 60` for the
   low-Reynolds-number k-omega model of Wilcox (2006). The default is
   `kr2 100`.
 - `knoppOmegaWallFunction` with `knoppkWallFunction`, and
   `aupoixOmegaWallFunction` with `aupoixkWallFunction`: use the pairs
   together, with the same `kn` (and the same `correlation`, `Nikuradse` by
   default or `Colebrook`, for the Aupoix pair).
 - `wilcoxOmegaWallFunction`, `fuhrmanOmegaWallFunction`,
   `knoppOmegaWallFunction`, `leeOmegaWallFunction`,
   `aupoixOmegaWallFunction`: low-Reynolds-number conditions, first cell
   centre at y+ ~ 1. Knopp and Lee remain within about 5 % on u* up to
   y+ ~ 5; beyond y+ ~ 10 their viscous bound becomes active and they
   degrade, then fail on coarser grids.
   In the rough channel at y+ ~ 1, u* is within 5 % of the measurements
   with the Fuhrman (`kr2 180`), Knopp, Lee and Aupoix conditions, and
   overestimated by about 20 % with the Wilcox condition.
 - `roughOmegaWallFunction`: with `nutkRoughWallFunction` (`Cs 0.33`, which
   gives the Nikuradse roughness length ks/30) and `kqRWallFunction`, on
   grids with y+ of about 20 to 40.
 - With `kOmegaSST` and k = 0 at the wall, activate the F3 term of
   Hellsten (1998), available in OpenFOAM: `kOmegaSSTCoeffs { F3 yes; }`.
   Otherwise the eddy-viscosity limiter cancels most of the roughness
   effect.

Status
------

The roughWallFunctions library is in continuous development.

Pull requests are encouraged!

Installation
------------

```bash
cd $WM_PROJECT_USER_DIR
git clone https://github.com/sedfoam/wallFunctions
cd wallFunctions
./Allwmake
```

Usage
-----

Add the library to your `system/controlDict`:
```
libs ("libroughWallFunctions.so");
```

Then use the desired condition in the `0/` field files, for example:
```
bottom
{
    type            fuhrmanOmegaWallFunction;
    kn              9.9e-3;
    kr2             180;
    value           uniform 1;
}
```

Tests and tutorials
-------------------

 - `tests/`: one verification case per condition (one-dimensional rough
   channel). `cd tests && ./runAllTests` runs the cases
   listed in `listTests.txt` and compares the wall values with the
   formulas recomputed in Python (`test.py`).
 - `tutorials/roughChannel/`: rough open channel of Fuhrman et al. (2010)
   (ks = 9.9 mm, h = 0.062 m, u* = 0.021 m/s), with the Wilcox, Fuhrman,
   Knopp, Lee, Aupoix and RoughLog (`roughOmegaWallFunction`) cases.
   Run `./Allrun` in each case, then `python3 plot_tutoRoughChannel.py` in
   `tutorials/PY` to compare with the measurements of
   `tutorials/DATA/Fuhrman2010`.
 - `tutorials/PY/roughWallFunctions.py`: Python implementation of all wall
   values, used by the tests and the figures.

The Python scripts require numpy, matplotlib and
[fluidfoam](https://github.com/fluiddyn/fluidfoam).

Developers
----------

  * Cyrille Bonamy
  * Julien Chauchat
  * Matthias Renaud
  * Antoine Mathieu
  * Eduard Puig Montella
  * Remi Chassagne
  * Maxime Kaczmarek
  * Tim Nagel

Acknowledgements
----------------

OpenFOAM is free, open source software for computational fluid dynamics (CFD),
developed primarily by [CFD Direct](http://cfd.direct), on behalf of the
[OpenFOAM](http://openfoam.org) Foundation.

