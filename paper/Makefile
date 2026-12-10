# Build the paper: `make` (figures + PDF), `make clean`
MAIN = main

all: figures $(MAIN).pdf

figures:
	cd figures && python3 make_figures.py && python3 make_sketches.py

$(MAIN).pdf: $(MAIN).tex references.bib figures/omegaWall.pdf figures/kWallAndRoughness.pdf
	pdflatex -interaction=nonstopmode $(MAIN)
	bibtex $(MAIN)
	pdflatex -interaction=nonstopmode $(MAIN)
	pdflatex -interaction=nonstopmode $(MAIN)

clean:
	rm -f $(MAIN).aux $(MAIN).bbl $(MAIN).blg $(MAIN).log $(MAIN).out $(MAIN).toc $(MAIN).pdf

.PHONY: all figures clean
