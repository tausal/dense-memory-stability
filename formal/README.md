# Equal covariance, different fixed-point stability in odd-degree dense associative memory

The [manuscript](../paper/main.tex) contains the theorem statements, proofs, and open problems. For cubic energy, two coordinate-exchangeable pattern laws with identical covariance matrices reverse their ordering in typical strict one-spin stability between the loads $P\sim N^2/(30\log N)$ and $P\sim N^2/(10\log N)$. The paper also treats fixed odd degrees $p\ge 3$, critical Curie–Weiss patterns, simultaneous stability of the codebook, and exact recovery in one synchronous pass from a randomly corrupted cue.

## Reproducing the figures and tables

The [simulation supplement](../paper/simulation-supplement.zip) includes the scripts, recorded CSV data, and a README.txt with the commands, seeds, trial counts, and dependency versions used for each experiment. The [figures directory](figures/) contains the plots and data in the checkout.

| Experiment | Entry point |
| --- | --- |
| Covariance- and fourth-moment-matched block laws | [simulate_threshold_reversal.py](simulate_threshold_reversal.py) |
| One-pass recovery from a corrupted cue | [simulate_noisy_cue.py](simulate_noisy_cue.py) |
| Critical Curie–Weiss codebooks | [simulate_curie_weiss.py](simulate_curie_weiss.py) |
| Gaussian approximation and observed median crossings for the block laws | [gaussian_heuristic.py](gaussian_heuristic.py) |

## Lean algebra checks

[ShuffleVariance.lean](ShuffleVariance.lean) checks two integer identities. `orbitVariance` gives the loss in squared norm when entries on a permutation orbit are averaged; it is the denominator-cleared orbit decomposition behind the tensor-projection lemma of the manuscript. `cubicWeightPolynomial` sums squared cubic flip weights over the two possible site signs; the current manuscript does not use it. The probabilistic proofs are in the manuscript.

From this directory, with the [pinned Lean toolchain](lean-toolchain) installed, run:

```sh
lean ShuffleVariance.lean
```
