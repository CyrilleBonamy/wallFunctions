Verification tests
==================

Each case runs a one-dimensional channel with one rough-wall condition and
checks the wall values of omega and k written by OpenFOAM against the
reference functions of `wallLaws.py` (Appendix A of the paper). Each case
has its own README, `Allrun`, `Allclean` and `test.py`.

```bash
./runAllTests   # runs every case of listTests.txt; exit status 1 if one fails
```

| Case | Checks |
|---|---|
| `testWilcoxOmegaWallFunction` | Wall value of omega for wilcoxOmegaWallFunction, fully rough regime. |
| `testWilcoxTransitional` | Wall value of omega for wilcoxOmegaWallFunction, transitional regime (ks+ < 25). |
| `testFuhrmanOmegaWallFunction` | Wall value of omega for fuhrmanOmegaWallFunction, fully rough regime. |
| `testFuhrmanTransitional` | Wall value of omega for fuhrmanOmegaWallFunction, transitional regime (ks+ close to 5). |
| `testFuhrmanBlend` | Wall value of omega for fuhrmanOmegaWallFunction in the blending range (ks+ between 5 and 15, where the exponential term matters). |
| `testKnoppWallFunctions` | Wall values of omega and k for knoppOmegaWallFunction and knoppkWallFunction, fully rough regime. |
| `testKnoppTransitional` | Wall values of omega and k for knoppOmegaWallFunction and knoppkWallFunction, transitional regime (viscous bound active). |
| `testLeeOmegaWallFunction` | Wall values of omega and k for leeOmegaWallFunction and knoppkWallFunction, fully rough regime. |
| `testLeeTransitional` | Wall values of omega and k for leeOmegaWallFunction and knoppkWallFunction, transitional regime. |
| `testRoughOmegaWallFunction` | Value of omega in the wall-adjacent cell for roughOmegaWallFunction (default binomial blending, n = 2), at the last three output times (steady state). |
| `testAupoixWallFunctions` | Wall values of omega and k for aupoixOmegaWallFunction and aupoixkWallFunction (Aupoix 2015), Nikuradse correlation. |
| `testAupoixColebrook` | Wall values of omega and k for aupoixOmegaWallFunction and aupoixkWallFunction (Aupoix 2015), Colebrook correlation. |

Requires OpenFOAM (ESI) v2412 to v2606, the library compiled with
`./Allwmake` at the root of the repository, Python 3 and NumPy.
