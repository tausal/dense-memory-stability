# Strict fixed points in odd-degree dense associative memory: sharp thresholds and magnetized patterns

The [manuscript](../paper/main.tex) contains the theorem statements, proofs, and open problems. For every odd degree $p\ge 3$ and loads $P\sim N^{p-1}/(c\log N)$, it proves the sharp threshold $c=2(2p-3)!!$ for typical strict one-spin stability of iid patterns under the exact energy-flip rule, with a matching converse, and the limiting stability probability for sign-symmetric patterns with total spin of order $N^{3/4}$: randomly placed blocks, product mixtures and critical Curie–Weiss patterns. It also gives coordinate-exchangeable laws with identical covariance matrices whose ordering in typical stability reverses, results on simultaneous stability of the codebook, and exact recovery in one synchronous pass from a randomly corrupted cue.

## Reproducing the figures and tables

The [simulation supplement](../paper/simulation-supplement.zip) includes the scripts, recorded CSV data, and a README.txt with the commands, seeds, trial counts, and dependency versions used for each experiment. The [figures directory](figures/) contains the plots and data in the checkout.

| Experiment | Entry point |
| --- | --- |
| Covariance- and fourth-moment-matched block laws | [simulate_threshold_reversal.py](simulate_threshold_reversal.py) |
| One-pass recovery from a corrupted cue | [simulate_noisy_cue.py](simulate_noisy_cue.py) |
| Critical Curie–Weiss codebooks | [simulate_curie_weiss.py](simulate_curie_weiss.py) |
| Gaussian approximation and observed median crossings for the block laws | [gaussian_heuristic.py](gaussian_heuristic.py) |
| Figures 1-3 of the manuscript, drawn from the recorded CSV files at N <= 512 and N = 1024 | [replot_figures.py](replot_figures.py) |
| Preregistered N = 1024 runs: frozen predictions, pass/fail rules and scoring | [N1024_preregistration.md](N1024_preregistration.md), [predict_n1024.py](predict_n1024.py) |

## Lean algebra checks

[ShuffleVariance.lean](ShuffleVariance.lean) checks two integer identities. `orbitVariance` gives the loss in squared norm when entries on a permutation orbit are averaged; it is the denominator-cleared orbit decomposition behind the tensor-projection lemma of the manuscript. `cubicWeightPolynomial` sums squared cubic flip weights over the two possible site signs; the current manuscript does not use it. The probabilistic proofs are in the manuscript.

From this directory, with the [pinned Lean toolchain](lean-toolchain) installed, run:

```sh
lean ShuffleVariance.lean
```
