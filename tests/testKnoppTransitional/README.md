testKnoppTransitional
=====================

Verification case: Wall values of omega and k for knoppOmegaWallFunction and knoppkWallFunction, transitional regime (viscous bound active).

One-dimensional channel (`pimpleFoam`, k-omega SST). After the run,
`test.py` reads the wall values written by OpenFOAM and compares them with
the independent reference functions of `../wallLaws.py`.

```bash
./Allrun              # blockMesh, copy 0_org to 0, pimpleFoam
python3 test.py       # check the wall values (exit status 0 or 1)
python3 test.py --plot   # also plot them (needs matplotlib)
./Allclean
```

Requires OpenFOAM (ESI) v2412 to v2606 and the library compiled with
`./Allwmake` at the root of the repository.
