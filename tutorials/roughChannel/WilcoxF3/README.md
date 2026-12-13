Rough open channel: WilcoxF3
============================

Fully developed open-channel flow of water over the rough bed of Fuhrman
et al. (2010): depth h = 0.062 m, bulk velocity 0.22 m/s, equivalent
sand-grain roughness ks = 9.9 mm (`kn 9.9e-3`), nu = 9.6e-7 m2/s,
k-omega SST model, `pimpleFoam`. The mesh is a single column of cells
(cyclic streamwise, `empty` spanwise, symmetry plane at the free surface);
the `meanVelocityForce` source in `constant/fvOptions` keeps the bulk
velocity constant.

Original Wilcox combination k_w = 0 with the F3 term of the SST model (Hellsten 1998) switched on in `constant/turbulenceProperties`.

Bed conditions:

| Field | Condition |
|---|---|
| omega | `wilcoxOmegaWallFunction` |
| k | `fixedValue` 0 (original k_w = 0) |
| nut | `calculated` |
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
