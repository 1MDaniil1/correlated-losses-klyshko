# Reproducibility code

Calculation scripts and figure sources for the study:

> Correlated losses in a collinear Klyshko scheme: an element-wise probabilistic model and applicability criteria

The package contains the English calculation scripts, reference outputs, a
full-run script, and PDF figures. The manuscript and the MDPI LaTeX template
are intentionally not included in this code-only repository.

## Requirements

- Python 3.13.17 was used to generate the supplied reference outputs.
- Python 3.14.4 with the same pinned scientific-library versions was used to
  verify the deterministic checks in this repository.
- NumPy 2.5.3, SciPy 1.18.1, and Matplotlib 3.11.2 (see `requirements.txt`).
- The reference outputs of the scripts added in the revision (`typeII_full.py`,
  `mc_budget.py`, `fit_sim.py`, `pump_shape.py`, `defocus.py`) were generated
  with Python 3.13.18 and the same library versions.
- FreeSerif is needed to reproduce the figures with the intended typography.
  On Debian/Ubuntu, install it with `sudo apt install fonts-freefont-ttf`.

## Set up an environment

From the repository root:

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

On Debian/Ubuntu, install the figure font separately:

```sh
sudo apt install fonts-freefont-ttf
```

## Quick reference checks

From the repository root, run:

```sh
./verify_reference.sh
```

The script checks the deterministic outputs of `bbo.py`, `splitter.py`,
`filters.py`, `pert.py`, and `budget.py` against the files in
`calc_en/reference_output/`. It does not rerun the long Monte Carlo
calculations. Expected output is one `PASS` line per script. A nonzero exit
status or a `diff` indicates a mismatch that should be investigated.

## Full reproduction

Run the complete calculation and figure workflow with:

```sh
sh calc_en/run_all.sh
```

The script creates intermediate `calc_en/*.json`, `calc_en/out_*.txt`, and
figure files in `fig_en/`. It takes approximately 100 minutes on a single CPU
core; runtime depends on hardware. Re-running it overwrites those generated
files and figures.

To compare the generated text and JSON outputs with the supplied reference
outputs after the full run:

```sh
for ref in calc_en/reference_output/*.txt calc_en/reference_output/*.json; do
    out="calc_en/${ref#calc_en/reference_output/}"
    if [ ! -f "$out" ]; then
        printf 'MISSING %s\n' "$out"
    elif cmp -s "$ref" "$out"; then
        printf 'OK %s\n' "$out"
    else
        printf 'DIFF %s\n' "$out"
    fi
done
```

Some outputs involve Monte Carlo or floating-point calculations. Consult
[`calc_en/README.md`](calc_en/README.md) and the reference outputs when
interpreting small numerical differences; byte-for-byte comparison is not
appropriate for every stochastic result.

## Changes in the revised version

Added in response to the reviewers (see `calc_en/README.md` for the
correspondence with the manuscript):

- `typeII_full.py`: full model for type-II phase matching;
- `mc_budget.py`: Monte Carlo error budget;
- `fit_sim.py`: attainable accuracy of a/w from fits of the coincidence rate;
- `pump_shape.py`: non-Gaussian virtual pump beam;
- `defocus.py`: axial displacement of the detector active areas.

`fig7_budget.py` and `fig_en/fig7_budget.pdf` were updated (filter-center bar
for shifts of ±1–5 nm), and `run_all.sh` runs the new scripts.
