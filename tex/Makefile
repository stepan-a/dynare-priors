LATEX=pdflatex

.PHONY: all clean clean-all

all: note.pdf clean

note.pdf: note.tex
	while ($(LATEX) note.tex ; \
	grep -q "Rerun to get cross" note.log ) do true ; \
	done

clean:
	rm -f note.aux note.log note.out
	rm -rf auto

clean-all: clean
	rm note.pdf
