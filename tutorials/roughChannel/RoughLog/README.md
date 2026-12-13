Rough open channel: RoughLog
============================

Fully developed open-channel flow of water over the rough bed of Fuhrman
et al. (2010): depth h = 0.062 m, bulk velocity 0.22 m/s, equivalent
sand-grain roughness ks = 9.9 mm (`kn 9.9e-3`), nu = 9.6e-7 m2/s,
k-omega SST model, `pimpleFoam`. The mesh is a single column of cells
(cyclic streamwise, `empty` spanwise, symmetry plane at the free surface);
the `meanVelocityForce` source in `constant/fvOptions` keeps the bulk
velocity constant.

Rough logarithmic wall function on a coarse grid of 16 cells (first cell centre at y+ of about 30); the friction velocity is derived from k in the first cell.

Bed conditions:

| Field | Condition |
|---|---|
| omega | `roughOmegaWallFunction` |
| k | `kqRWallFunction` (zero gradient) |
| nut | `nutkRoughWallFunction` (`Cs 0.33`) |
| U | `noSlip` |

Running
-------

Requires OpenFOAM (ESI) v2412 to v2606 (results of the paper: v2606) and
the library compiled with `./Allwmake` at the root of the repository.

```bash
./Allrun     # blockMesh, copy 0_org to 0, pimpleFoam (log in ./log)
./Allclean   # remove the mesh, time directories and logs
```

Post-processing
---------------

`python3 ../../PY/plot_tutoRoughChannel.py` compares the profiles of all
the tutorials with the measurements of `../../DATA/Fuhrman2010` (needs
matplotlib and fluidfoam).
