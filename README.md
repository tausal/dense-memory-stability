# Strict fixed points in odd-degree dense associative memory: sharp thresholds and magnetized patterns

Manuscript, simulation code, data and a Lean check for a study of strict
one-spin stability of stored patterns in the dense associative memory
E(s) = −Σ_μ (s·ξ^μ)^p, p odd, under the exact energy-flip rule.

**Read the paper:** [paper/Salihu-equal-covariance.pdf](paper/Salihu-equal-covariance.pdf).
It is a preprint and has not been peer reviewed. The date on its first
page is the date of the build; the PDF is rebuilt from `paper/main.tex`
whenever the manuscript changes.

## Quick start

With Python 3.12 or newer, from the repository root:

    python3 -m venv .venv
    .venv/bin/pip install -r requirements.txt
    .venv/bin/python -m pytest formal

On Windows, use `.venv\Scripts\pip` and `.venv\Scripts\python`. The
tests take a few seconds. To rerun an experiment, for example Figure 1
at small sizes:

    cd formal
    ../.venv/bin/python simulate_threshold_reversal.py --moment 2 --sizes 64 128 --trials 50 --output ../reproduction/figure1

Editors that use Pyright or Pylance, such as VS Code, pick up `.venv`
and the `formal/` imports from `pyrightconfig.json`.

## Contents

| Path | What it is |
|---|---|
| `paper/Salihu-equal-covariance.pdf` | The manuscript, built from the source below. |
| `paper/main.tex`, `paper/references.bib` | The manuscript source (amsart). |
| `paper/simulation-supplement.zip` | The archive cited in the paper: scripts, CSV data and reproduction commands. |
| `paper/build_supplement.py`, `paper/supplement-README.txt` | Build the archive from the repository, or check that it is current. |
| `formal/dense_memory.py` | Shared code: pattern samplers, overlap moments, Wilson bounds, the Gaussian approximation and the exact integer flip kernel for any odd degree. |
| `formal/test_dense_memory.py` | Checks the kernel and each script against a brute-force energy calculation. |
| `formal/simulate_threshold_reversal.py` | Exact integer one-spin costs for the iid, shuffled-block and moment-matched mixture laws (Figure 1). |
| `formal/simulate_noisy_cue.py` | One synchronous pass from a corrupted cue (Figure 2). |
| `formal/simulate_curie_weiss.py` | Exact sampling and stability of critical Curie–Weiss codebooks (Figure 3). |
| `formal/gaussian_heuristic.py` | Gaussian approximation of the 50% crossings with the per-trial variance. |
| `formal/simulate_stability.py` | An earlier iid/shuffled-block comparison with a Gaussian prediction. |
| `requirements.txt` | The package versions with which the recorded CSVs reproduce exactly. |
| `pyrightconfig.json` | Points editors at `.venv` and the `formal/` modules. |
| `formal/figures/` | Figures and the raw counts behind them. |
| `formal/ShuffleVariance.lean`, `formal/lean-toolchain` | Lean 4 check of the orbit-variance identity behind the tensor projection lemma. |
| `formal/FlipCost.lean` | Lean 4 check of the flip identities the simulation kernel evaluates. |
| `formal/README.md` | Overview of the simulation scripts and the Lean check. |

## Building the paper

From `paper/`, with any LaTeX distribution that has amsart, for example

    latexmk -pdf main.tex

or, with Tectonic,

    tectonic -X compile main.tex

The figures are read from `../formal/figures/`.

## Reproducing the simulations

Install the pinned versions with `pip install -r requirements.txt`. NumPy
does not promise the same random numbers across releases, so other
versions may give slightly different counts. Run from `formal/`, adding
`--jobs K` to any command to use K processes:

    python simulate_threshold_reversal.py --moment 2 --seed 20261207 --trials 200 --output figures/covariance_reversal
    python simulate_threshold_reversal.py --moment 4 --seed 20261207 --trials 200 --output figures/threshold_reversal
    python simulate_noisy_cue.py --seed 20261208 --trials 200 --output figures/noisy_cue
    python simulate_curie_weiss.py --seed 20261210 --trials 400 --output figures/curie_weiss
    python gaussian_heuristic.py figures/covariance_reversal.csv
    python gaussian_heuristic.py figures/noisy_cue.csv

With these versions the commands rewrite every CSV file in `figures/`
unchanged, except that the Gaussian column of `curie_weiss_summary.csv`
can change in its last floating-point digits across platforms. Every
task seeds its own generator, so `--jobs` does not change the output.
All five commands take about five minutes on one core at the default
sizes (N ≤ 512). Memory grows like N³/log N: N = 2048 needs about
0.5 GB per process and N = 4096 about 3.3 GB.

After changing anything that goes into the archive, rebuild it with

    python paper/build_supplement.py

## Tests

From the repository root:

    python -m pytest formal

The tests compare the closed-form flip costs, and the counts each
simulation script reports, against the energy E(s) evaluated directly on
small codebooks, for degrees 3 and 5. They also check that the samplers
draw the same random numbers as when the recorded data was produced,
that parallel runs match serial ones, and that the threshold constants
drawn in the figures follow from the paper's formulas. They take about
a second. GitHub Actions runs them on every push, together with a
small-size run of each script, a check that the supplement archive is
current, the Lean checks and a build of the manuscript.

## Lean check

From `formal/`, with the Lean version in `lean-toolchain`:

    lean ShuffleVariance.lean
    lean FlipCost.lean

## License

Code (`*.py`, `*.lean`) is released under the MIT License (`LICENSE`).
The manuscript, figures and data are released under the Creative Commons
Attribution 4.0 International License (`LICENSE-CC-BY-4.0`).
