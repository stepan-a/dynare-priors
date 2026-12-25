# Prior distributions for Dynare

Define a prior distribution by any two of its characteristics (mean, standard
deviation, mode, quantiles), and get the values to declare in the
`estimated_params` block of [Dynare](https://www.dynare.org).

- `web/prior_specification.m`: a function for MATLAB and Octave, without any
  toolbox. See `help prior_specification`.
- `web/`: a web application doing the same with sliders. The computations are
  done in the browser by `priors.py`, with [Pyodide](https://pyodide.org).
  `make serve` runs it locally, `make deploy` publishes it.
- `tests/`: `make test` compares the MATLAB and Python implementations, and
  checks the Python one against the known existence and uniqueness results.
  A correction in one implementation must be made in the other.

`web/priors.js`, `web/priors.css` and `web/priors.json` are also used, as a
submodule, by the notes published on https://stephane-adjemian.fr.

## License

Everything in this repository is in the public domain
([CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/), see `LICENSE`).
Pyodide, which `make` downloads and which is not part of the repository, has its
own license (MPL 2.0).
