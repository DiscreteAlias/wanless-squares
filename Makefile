PYTHON ?= python3
PDFLATEX ?= pdflatex
TEX := docs/Wanless-Third.tex
TEXFLAGS := -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build

.PHONY: check replay coverage pdf

check:
	$(PYTHON) -B verify.py

replay:
	$(PYTHON) -B verify.py --full

coverage:
	$(PYTHON) -B verify.py --coverage

pdf:
	mkdir -p build
	$(PDFLATEX) $(TEXFLAGS) $(TEX)
	$(PDFLATEX) $(TEXFLAGS) $(TEX)
