# resimFoam User Manual -- build with TeX Live's pdflatex + bibtex.
#   make        -> user-manual.pdf
#   make clean  -> remove intermediates (keeps the PDF)

PDF   = user-manual.pdf
DEPS  = user-manual.tex user-manual.bib concept.tex \
        implementation-mode1.tex implementation-mode2.tex implementation-mode3.tex \
        v12-additions.tex

all: $(PDF)

$(PDF): $(DEPS)
	pdflatex -interaction=nonstopmode user-manual.tex
	bibtex user-manual
	pdflatex -interaction=nonstopmode user-manual.tex
	pdflatex -interaction=nonstopmode user-manual.tex

clean:
	rm -f *.aux *.log *.out *.toc *.bbl *.blg *.lof *.lot

.PHONY: all clean
