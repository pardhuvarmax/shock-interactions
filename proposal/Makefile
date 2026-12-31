NAME = Shock_Interactions_Research_Proposal
$(NAME).pdf: main.tex refs.tex $(wildcard ch/*.tex) $(wildcard fig/*.pdf)
	pdflatex -interaction=nonstopmode -halt-on-error main.tex > /dev/null
	pdflatex -interaction=nonstopmode -halt-on-error main.tex > /dev/null
	pdflatex -interaction=nonstopmode -halt-on-error main.tex > /dev/null
	mv main.pdf $@
