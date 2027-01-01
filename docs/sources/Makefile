# Makefile for the figures in the documentation. Requires pdflatex and Poppler.
#
# Run `make help` for an overview of the available targets.

.PHONY: help all clean

.DEFAULT_GOAL := help

FIGURES := krotovscheme oct_decision_tree

help:  ## show this help
	@grep -E '^([a-zA-Z_-]+):.*## ' $(MAKEFILE_LIST) | awk -F ':.*## ' '{printf "%-20s %s\n", $$1, $$2}'

all: $(FIGURES:%=%.svg)  ## generate all figures (.pdf and .svg)

%.pdf: %.tex
	pdflatex $<

# The figures are in landscape mode, so the paper width and height are switched.
# The numbers include a scaling factor, to get a bigger svg figure.
krotovscheme.svg: krotovscheme.pdf  # scaling factor 2
	pdftocairo -svg -expand -paperw 340 -paperh 674 $<

oct_decision_tree.svg: oct_decision_tree.pdf  # scaling factor 1.5
	pdftocairo -svg -expand -paperw 400 -paperh 744 $<

clean:  ## remove LaTeX build artifacts
	rm -f *.aux *.log
