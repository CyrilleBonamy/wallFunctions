Paper: rough-wall boundary conditions for k-omega models
========================================================

Article describing the rough-wall boundary conditions of the
`roughWallFunctions` library for incompressible flows: formulations,
OpenFOAM implementation, rough open-channel case of Fuhrman et al. (2010),
sensitivity to the grid, the roughness height and the wall condition on k,
and verification of the implementation (appendix).

Contents
--------

- `main.tex`: manuscript
- `references.bib`: bibliography
- `figures/make_figures.py`: analytical figures (wall values of omega and
  k versus ks+, threshold of the viscous limiter), computed with
  `tutorials/PY/roughWallFunctions.py`
- `figures/make_sketches.py`: conceptual sketches of the two validation
  cases (`sketchChannel.pdf`, `sketchGeorge.pdf`)
- `figures/plot_channel.py`: velocity and k profiles of the rough channel
  tutorials (`roughChannelProfiles.pdf`) and table of converged values
- `studies/sensitivity/run_study.py`: generates and runs the sensitivity
  study from `tutorials/roughChannel/Knopp` (series `grid`, `ks`, `f3`
  and `kbc`); cases are written in `studies/sensitivity/cases/`
  (not versioned)
- `studies/sensitivity/plot_study.py`: post-processing of the study
  (`gridSensitivity.pdf`, `roughnessFunction.pdf` and the tables)
- `studies/george/`: rough-wall boundary layers of George (2005):
  digitized profiles (`data/`), `run_george.py` (one-dimensional air
  channels, cases written in `studies/george/cases/`, not versioned) and
  `plot_george.py` (`georgeProfiles.pdf` and the table of results);
  `run_george2d.py` and `plot_george2d.py` compute the spatially
  developing boundary layers in two dimensions (cases in
  `studies/george/cases2d/`, not versioned; `george2dProfiles.pdf`)
- `Makefile`: `make` regenerates the analytical figures and builds
  `main.pdf`

Workflow
--------

```bash
# library and tutorials (OpenFOAM environment loaded)
./Allwmake
for c in tutorials/roughChannel/*/; do (cd $c && ./Allrun); done
python3 paper/figures/plot_channel.py

# sensitivity study (about 180 short cases)
cd paper/studies/sensitivity
python3 run_study.py --work cases --jobs 4
python3 plot_study.py --work cases

# rough-wall boundary layers of George (2005), 22 short cases
cd ../george
python3 run_george.py --work cases --jobs 4
python3 plot_george.py --work cases
# two-dimensional boundary layers, 7 cases of about 10 min on one core
python3 run_george2d.py --work cases2d --jobs 4
python3 plot_george2d.py --work cases2d --work1d cases

# figures and PDF
cd ../.. && make
```

Requirements: OpenFOAM (ESI) v2412 to v2606, Python 3 with numpy,
matplotlib and [fluidfoam](https://github.com/fluiddyn/fluidfoam), and a
LaTeX distribution with `natbib`, `hyperref`, `listings`, `booktabs`.

Status
------

The text still contains red `[TODO: ...]` notes for the authors:

- DOI (e.g. Zenodo) of the release of the library used in the paper;
- author contributions (CRediT taxonomy);
- funding and computing resources.

Some bibliography entries are marked `TO VERIFY` (fluidfoam author list,
volume and pages of Williams & Fuhrman 2016, unused entry Yu et al. 2025).
