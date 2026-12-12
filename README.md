# Strict fixed points in odd-degree dense associative memory: sharp thresholds and magnetized patterns

Manuscript, simulation code, data and a Lean check for a study of strict
one-spin stability of stored patterns in the dense associative memory
E(s) = −Σ_μ (s·ξ^μ)^p, p odd, under the exact energy-flip rule.

**Read the paper:** [paper/Salihu-strict-fixed.pdf](paper/Salihu-strict-fixed.pdf).
It is a preprint and has not been peer reviewed. The date on its first
page is the date of the build; the PDF is rebuilt from `paper/main.tex`
whenever the manuscript changes.

## Contents

| Path | What it is |
|---|---|
| `paper/Salihu-strict-fixed.pdf` | The manuscript, built from the source below. |
| `paper/main.tex`, `paper/references.bib` | The manuscript source (amsart). |
| `paper/sn-mathphys-num.bst` | The Springer Nature reference style used for the bibliography, unmodified from Springer's journal template (LaTeX Project Public License). |
| `paper/simulation-supplement.zip` | The archive cited in the paper: scripts, CSV data and reproduction commands. |
| `formal/simulate_threshold_reversal.py` | Exact integer one-spin costs for the iid, shuffled-block and moment-matched mixture laws (data for Figure 1). |
| `formal/simulate_noisy_cue.py` | One synchronous pass from a corrupted cue (data for Figure 2). |
| `formal/simulate_curie_weiss.py` | Exact sampling and stability of critical Curie–Weiss codebooks (data for Figure 3). |
| `formal/replot_figures.py` | Draws Figures 1–3 of the paper from the recorded CSV files at N ≤ 512 and N = 1024; runs no simulation. |
| `formal/gaussian_heuristic.py` | Gaussian approximation of the 50% crossings with the per-trial variance. |
| `formal/simulate_stability.py` | Snapshot sampler and an earlier iid/shuffled-block comparison. |
| `formal/N1024_preregistration.md`, `formal/predict_n1024.py` | The N = 1024 runs: predictions and pass/fail rules frozen in commit `caa4833` before the runs, and their scoring. |
| `formal/figures/` | Figures and the raw counts behind them. |
| `formal/ShuffleVariance.lean`, `formal/lean-toolchain` | Lean 4 check of the orbit-variance identity behind the tensor projection lemma. |
| `formal/README.md` | Overview of the simulation scripts and the Lean check. |

## Building the paper

From `paper/`, with any LaTeX distribution that has amsart, for example

    latexmk -pdf main.tex

or, with Tectonic,

    tectonic -X compile main.tex

The figures are read from `../formal/figures/`.

## Reproducing the simulations

Python 3 with NumPy and Matplotlib. Run from `formal/`:

    python simulate_threshold_reversal.py --moment 2 --seed 20261207 --trials 200 --output figures/covariance_reversal
    python simulate_threshold_reversal.py --moment 4 --seed 20261207 --trials 200 --output figures/threshold_reversal
    python simulate_noisy_cue.py --seed 20261208 --trials 200 --output figures/noisy_cue
    python simulate_curie_weiss.py --seed 20261210 --trials 400 --output figures/curie_weiss
    python gaussian_heuristic.py figures/covariance_reversal.csv
    python gaussian_heuristic.py figures/noisy_cue.csv

Each run uses one core and finishes in minutes at the default sizes
(N ≤ 512).

The N = 1024 runs, preregistered in commit `caa4833`
(`formal/N1024_preregistration.md`), and their scoring:

    python simulate_threshold_reversal.py --moment 2 --sizes 1024 --trials 200 --seed 20261207 --output figures/covariance_reversal_1024
    python simulate_noisy_cue.py --sizes 1024 --seed 20261208 --trials 200 --output figures/noisy_cue_1024
    python simulate_curie_weiss.py --sizes 1024 --seed 20261210 --trials 400 --output figures/curie_weiss_1024
    python predict_n1024.py score

On one core they took about 7, 15 and 5 minutes.

The figures in the paper, drawn from the recorded CSV files of both sets of runs:

    python replot_figures.py

## Lean check

From `formal/`, with the Lean version in `lean-toolchain`:

    lean ShuffleVariance.lean

## License

Code (`*.py`, `*.lean`) is released under the MIT License (`LICENSE`).
The manuscript, figures and data are released under the Creative Commons
Attribution 4.0 International License (`LICENSE-CC-BY-4.0`).
