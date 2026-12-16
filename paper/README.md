Paper: rough-wall boundary conditions for k-omega models
========================================================

Article describing the rough-wall boundary conditions of the
`roughWallFunctions` library for incompressible flows: formulations,
OpenFOAM implementation, rough open-channel case of Fuhrman et al. (2010),
sensitivity to the grid, the roughness height and the wall condition on k,
and verification of the implementation (appendix).

Contents
--------

- `FullPaper.tex`: manuscript (OpenFOAM Journal, Full Paper), written with
  the journal's LaTeX template; `FullPaper-review.tex` builds the anonymised
  review version (double spacing, line numbers, no authors, repository or
  acknowledgements)
- `ofj.cls`, `ofjart.cls`, `tensorNotation.sty`, `finiteVolumeNotation.sty`,
  `orcidlink.sty`, `OpenFOAMJournal.pdf`: unmodified files of the
  [journal template](https://github.com/OpenFOAM-Journal/paperLatexTemplate)
- `references.bib`: bibliography
- `figures/make_figures.py`: analytical figures (wall values of omega and
  k versus ks+, threshold of the viscous limiter)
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
  digitized profiles (`data/`); `run_george2d.py` and `plot_george2d.py`
  compute the spatially developing boundary layers in two dimensions,
  as in the paper (cases in `studies/george/cases2d/`, not versioned;
  `georgeProfiles.pdf` and the table of results); `run_george.py` and
  `plot_george.py` give the cheaper one-dimensional air channels (cases
  in `studies/george/cases/`, not versioned; `george1dProfiles.png`),
  used only for comparison
- `make_supplementary.sh`: builds `supplementary.zip`, the anonymised
  supplementary material for the double-blind review (library, tests,
  tutorials, data and scripts of a committed revision, without author
  names, affiliations or repository URL; the script fails if any is left)
- `Makefile`: `make` regenerates the analytical figures and the sketches
  when their scripts change, and builds `FullPaper.pdf`; `make review`
  builds `FullPaper-review.pdf`; `make figures-results`
  regenerates the result figures once the simulations have been run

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

# rough-wall boundary layers of George (2005): one-dimensional channels
# (22 short cases, for comparison), then the two-dimensional boundary
# layers of the paper (22 cases of about 10 min on one core)
cd ../george
python3 run_george.py --work cases --jobs 4
python3 plot_george.py --work cases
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

The text still contains red `[TODO: ...]` notes for the authors. They
cannot be filled automatically:

- DOI (e.g. Zenodo) of the release of the library used in the paper;
- author contributions (CRediT taxonomy).
