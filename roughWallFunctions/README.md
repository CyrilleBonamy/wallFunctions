roughWallFunctions library
==========================

Source code of `libroughWallFunctions.so`: rough-wall boundary conditions
for omega and k of k-omega models (incompressible flows).

| Directory | Condition | Field |
|---|---|---|
| `wilcoxOmegaWallFunction` | Wilcox | omega |
| `fuhrmanOmegaWallFunction` | Fuhrman et al. (2010) | omega |
| `knoppOmegaWallFunction` | Knopp et al. (2009) | omega |
| `knoppkWallFunction` | Knopp et al. (2009) | k |
| `leeOmegaWallFunction` | Lee (2018) | omega |
| `aupoixOmegaWallFunction` | Aupoix (2015) | omega |
| `aupoixkWallFunction` | Aupoix (2015) | k |
| `roughOmegaWallFunction` | rough logarithmic wall function (coarse grids) | omega |
| `roughWallFunctionTools` | shared helpers (friction velocity, ks+) | - |

Compile
-------

With an OpenFOAM (ESI) v2412 to v2606 environment loaded:

```bash
./Allwmake      # from the root of the repository (or wmake libso here)
```

The library is written to `$FOAM_USER_LIBBIN`. Load it in
`system/controlDict` with `libs ("libroughWallFunctions.so");`. See the
README at the root of the repository for usage and recommended settings.
