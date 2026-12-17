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
roughness height. It has been tested with OpenFOAM v2412 and v2606; the
continuous integration uses v2512.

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
    value           $internalField;
}
```

Recommended settings
--------------------

For the k-omega SST model. Condition names are given without the
`WallFunction` suffix; nut is `calculated` (its wall value follows from
the wall values of k and omega) unless stated otherwise.

| ks+ | y+ (first cell) | omega condition | k condition | Comments |
|---|---|---|---|---|
| <~ 5 | <~ 1 | `aupoixOmega` (Nikuradse) or `fuhrmanOmega` (`kr2 180`) | `aupoixk` or `kqR` | return to the smooth wall; Lee and Knopp do not |
| 5-70 | <~ 1 | `leeOmega`, `fuhrmanOmega` (`kr2 180`) or `aupoixOmega` | `knoppk`, `kqR`, `aupoixk` | DeltaU+ within 0.6; Knopp too low by 1.8; Colebrook-type surface: Aupoix pair with `correlation Colebrook` |
| >~ 70 | <~ 1 | `leeOmega` or `knoppOmega` | `knoppk` | u* within 5 %, u+ within 0.5 |
| >~ 70 | <~ 1 | `fuhrmanOmega` (`kr2 180`) | `kqR` | u* within 2.5 %, u+ within 0.7; Wilcox with `kqR` +21 % |
| >~ 70 | 1 to 0.54 sqrt(ks+) | `leeOmega` or `knoppOmega` | `knoppk` | bound of Knopp (8 at ks+ = 217), about 10 for Lee; insensitive to roughness above it |
| >~ 6 | 20-40 | `roughOmega` | `kqR` | nut: `nutkRough` with `Cs 0.33` (-2.4 to +0.3 %); the usual `Cs 0.5` gives +5 to +9 % |
| any | 3-20 | - | - | no reliable wall function: refine below the bound (Knopp, Lee), use Aupoix, or coarsen |
| >~ 70, k = 0 | <~ 1 | `wilcoxOmega` or `fuhrmanOmega` (`kr2 80`) | `fixedValue` 0 | needs `kOmegaSSTCoeffs { F3 yes; }`, otherwise u* is 20-27 % too low |

Give the same `kn` to the k and omega conditions (and the same
`correlation` for the Aupoix pair). With the low-Reynolds-number k-omega
model of Wilcox (2006), use `fuhrmanOmegaWallFunction` with `kr2 60`.
Compute the bed shear stress from the wall shear stress, not from k.

Tests and tutorials
-------------------

 - `tests/`: twelve verification cases covering the eight conditions
   (one-dimensional rough channel): fully rough (ks+ ~ 205-265) for all of
   them, transitional (ks+ ~ 3-5) for Wilcox, Fuhrman, Knopp and Lee
   (viscous bound active), the blending range of Fuhrman (ks+ ~ 7),
   and both Aupoix correlations.
   `cd tests && ./runAllTests` runs the cases listed in `listTests.txt` and
   compares the wall values with the formulas recomputed in Python
   (`tests/wallLaws.py`, also used for the figures of the paper); in a
   case directory, `python3 test.py --plot` also plots them.
 - `tutorials/roughChannel/`: rough open channel of Fuhrman et al. (2010)
   (ks = 9.9 mm, h = 0.062 m, u* = 0.021 m/s), with seven cases: Wilcox,
   Fuhrman, Knopp, Lee, Aupoix and RoughLog (`roughOmegaWallFunction`),
   and WilcoxF3 (Wilcox with k = 0 at the wall and the F3 term of the SST
   model, see `constant/turbulenceProperties`).
   Run `./Allrun` in each case, then `python3 tutorials/PY/plot_tutoRoughChannel.py`
   (figures written in `tutorials/PY`) to compare with the measurements of
   `tutorials/DATA/Fuhrman2010`.

The Python scripts require numpy (2.0 or later for the paper scripts),
matplotlib and [fluidfoam](https://github.com/fluiddyn/fluidfoam).

The C++ style is checked in the continuous integration with
[foamStyleCheck](https://github.com/petebachant/foamStyleCheck), a git
submodule: `git submodule update --init`, then `./foamStyleCheck/checkStyle`
(requires vera++).

Status and contributions
------------------------

The roughWallFunctions library is in continuous development.

Pull requests are encouraged!

Developers
----------

  * Cyrille Bonamy
  * Julien Chauchat
  * Matthias Renaud
  * Olivier Bertrand
  * Antoine Mathieu
  * Eduard Puig Montella
  * Remi Chassagne
  * Alban Gilletta de Saint Joseph
  * Maxime Kaczmarek
  * Tim Nagel

Acknowledgements
----------------

OpenFOAM is free, open source software for computational fluid dynamics
(CFD), developed by [OpenCFD Ltd](https://www.openfoam.com) (ESI group).
