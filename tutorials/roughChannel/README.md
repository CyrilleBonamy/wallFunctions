Rough open-channel tutorials
============================

Fully developed open-channel flow over the rough bed of Fuhrman et al.
(2010), computed with each rough-wall treatment of the library (Section 5.1
of the paper). Each sub-directory is a complete OpenFOAM case with its own
README, `Allrun` and `Allclean`:

| Case | omega | k | nut |
|---|---|---|---|
| `Wilcox` | `wilcoxOmegaWallFunction` (default $K_r = 100$ in the fully rough regime) | `kqRWallFunction` (zero gradient) | `calculated` |
| `WilcoxF3` | `wilcoxOmegaWallFunction` | `fixedValue` 0 (original k_w = 0) | `calculated` |
| `Fuhrman` | `fuhrmanOmegaWallFunction` with `kr2 180` | `kqRWallFunction` (zero gradient) | `calculated` |
| `Knopp` | `knoppOmegaWallFunction` | `knoppkWallFunction` | `calculated` |
| `Lee` | `leeOmegaWallFunction` | `knoppkWallFunction` | `calculated` |
| `Aupoix` | `aupoixOmegaWallFunction` (`correlation Nikuradse`) | `aupoixkWallFunction` (`correlation Nikuradse`) | `calculated` |
| `RoughLog` | `roughOmegaWallFunction` | `kqRWallFunction` (zero gradient) | `nutkRoughWallFunction` (`Cs 0.33`) |

Running all the cases
-------------------------

Requires OpenFOAM (ESI) v2412 to v2606 (results of the paper: v2606) and
the library compiled with `./Allwmake` at the root of the repository.

```bash
./Allrun     # blockMesh, copy 0_org to 0, pimpleFoam (log in ./log)
./Allclean   # remove the mesh, time directories and logs
```

To run them all:

```bash
for c in */; do (cd "$c" && ./Allrun); done
python3 ../PY/plot_tutoRoughChannel.py
```

The measured profiles are in `../DATA/Fuhrman2010`.
