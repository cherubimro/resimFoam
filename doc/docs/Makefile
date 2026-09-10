# resimFoam User Manual -- build with TeX Live's pdflatex + bibtex.
#   make        -> user-manual-en.pdf
#   make clean  -> remove intermediates (keeps the PDF)

PDF   = user-manual-en.pdf
DEPS  = user-manual-en.tex user-manual.bib

all: $(PDF)

$(PDF): $(DEPS)
	pdflatex -interaction=nonstopmode user-manual-en.tex
	bibtex user-manual-en
	pdflatex -interaction=nonstopmode user-manual-en.tex
	pdflatex -interaction=nonstopmode user-manual-en.tex

clean:
	rm -f *.aux *.log *.out *.toc *.bbl *.blg *.lof *.lot

.PHONY: all clean
