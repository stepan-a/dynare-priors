# make serve   application sur http://127.0.0.1:8000/
# make test    compare priors.py et prior_specification.m (MATLAB ou OCTAVE=1)
# make deploy  met l'application en ligne
PYODIDE = 314.0.8
PYODIDE_URL = https://cdn.jsdelivr.net/pyodide/v$(PYODIDE)/full
PYODIDE_FILES = pyodide-lock.json pyodide.asm.mjs pyodide.asm.wasm pyodide.mjs python_stdlib.zip
TARGET ?= puck:/puck/www/dynare.adjemian.eu/prior/
MATLAB ?= matlab
TMP = build

.PHONY: all serve test deploy clean

all: web/priors.json web/pyodide/.complet

web/priors.json: web/priors.py
	python3 -B $< > $@.tmp && mv $@.tmp $@

# Python pour le navigateur : version fixée, contrôlée par web/pyodide.sha256.
web/pyodide/.complet: web/pyodide.sha256
	mkdir -p web/pyodide
	cd web/pyodide && for f in $(PYODIDE_FILES); do curl -fsSL -o $$f $(PYODIDE_URL)/$$f || exit 1; done
	cd web/pyodide && shasum -a 256 -c ../pyodide.sha256
	touch $@

serve: all
	python3 -m http.server --bind 127.0.0.1 --directory web 8000

test:
	mkdir -p $(TMP)
	python3 -B tests/theorie.py
	python3 -B tests/cas.py > $(TMP)/cas.csv
ifdef OCTAVE
	cd tests && octave-cli --quiet compare.m
else
	cd tests && $(MATLAB) -batch compare
endif

deploy: all
	rsync --recursive --links --times --delete --exclude=.complet web/ $(TARGET)

clean:
	rm -rf $(TMP) web/pyodide
