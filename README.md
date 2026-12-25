![CI status](https://img.shields.io/endpoint?url=https://stephane-adjemian.fr/ci-status/dynare-priors.git.json)

# Prior distributions for Dynare

Define a prior distribution by any two of its characteristics (mean, standard
deviation, mode, quantiles), and get the values to declare in the
`estimated_params` block of [Dynare](https://www.dynare.org).

- `web/prior_specification.m`: a function for MATLAB and Octave, without any
  toolbox. See `help prior_specification`.
- `web/`: a web application doing the same with sliders. The computations are
  done in the browser by `priors.py`, with [Pyodide](https://pyodide.org).
  `make serve` runs it locally. Each push to the server publishes it
  (`ithaca-ci.sh`).
- `tests/`: `make test` compares the MATLAB and Python implementations, and
  checks the Python one against the known existence and uniqueness results.
  A correction in one implementation must be made in the other.

`web/priors.js`, `web/priors.css` and `web/priors.json` are also used, as a
submodule, by the notes published on https://stephane-adjemian.fr.

## After a change in `priors.py`

1. Make the same change in `prior_specification.m`, if it affects the results,
   and run `make test`, which compares the two implementations with MATLAB. The
   server also compares them before publishing, but with Octave and on eight
   times fewer cases.
2. Run `make web/priors.json`, and commit `priors.json` with `priors.py`.
3. Push. The server then publishes the application, unless a test fails.
4. Update the submodule in the repository of the website, otherwise the notes
   keep the previous version.

`priors.json` is written by `priors.py`. It describes the sliders and contains
the curves displayed before Python is loaded in the browser: if it is not
updated, the page first shows the results of the previous version. It is under
version control because the website uses it without building it. The server does
not rebuild it either: this would modify a tracked file in its working tree, and
git would then refuse the next pushes.

## License

Everything in this repository is in the public domain
([CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/), see `LICENSE`).
Pyodide, which `make` downloads and which is not part of the repository, has its
own license (MPL 2.0).
