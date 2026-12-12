# Build the paper: `make` (figures + PDF), `make clean`
MAIN = main

all: figures $(MAIN).pdf

FIGURES = figures/omegaWall.pdf figures/kWallAndRoughness.pdf \
          figures/limiterThreshold.pdf figures/sketchChannel.pdf \
          figures/sketchGeorge.pdf figures/roughnessFunction.pdf \
          figures/gridSensitivity.pdf figures/roughChannelProfiles.pdf \
          figures/georgeProfiles.pdf figures/george2dProfiles.pdf

# Diagrams and sketches (no simulation results needed). They are
# rebuilt only when their script changes: the PDFs are tracked, and a
# different matplotlib version changes them slightly.
DIAGRAMS = figures/omegaWall.pdf figures/kWallAndRoughness.pdf \
           figures/limiterThreshold.pdf
SKETCHES = figures/sketchChannel.pdf figures/sketchGeorge.pdf

$(DIAGRAMS) &: figures/make_figures.py ../tests/wallLaws.py
	cd figures && python3 make_figures.py

$(SKETCHES) &: figures/make_sketches.py
	cd figures && python3 make_sketches.py

figures: $(DIAGRAMS) $(SKETCHES)

# Result figures: they read the cases of studies/ and tutorials/, so the
# simulations must have been run first (see studies/).
figures-results:
	cd figures && python3 plot_channel.py
	cd studies/sensitivity && python3 plot_study.py
	cd studies/george && python3 plot_george.py && python3 plot_george2d.py

$(MAIN).pdf: $(MAIN).tex references.bib $(FIGURES)
	pdflatex -interaction=nonstopmode $(MAIN)
	bibtex $(MAIN)
	pdflatex -interaction=nonstopmode $(MAIN)
	pdflatex -interaction=nonstopmode $(MAIN)

clean:
	rm -f $(MAIN).aux $(MAIN).bbl $(MAIN).blg $(MAIN).log $(MAIN).out $(MAIN).toc $(MAIN).pdf

.PHONY: all figures figures-results clean
