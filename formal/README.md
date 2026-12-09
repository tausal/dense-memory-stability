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

The supplement is built from this directory by [build_supplement.py](../paper/build_supplement.py). The scripts were refactored after the paper's data was produced to share [dense_memory.py](dense_memory.py); on the same machine and versions they write the same CSV files as the original scripts, byte for byte, and with the versions in [requirements.txt](../requirements.txt) they reproduce every recorded count. Every script accepts `--jobs K` to run its independent tasks in K processes with the same output.

## Shared code and tests

[dense_memory.py](dense_memory.py) holds everything the experiments share. Its kernel, `fields_by_load`, computes the exact integer one-spin fields for any odd degree p from the expansion

$$q^p-(q-2x)^p=\mathrm{odd}_p(q)\,x-\mathrm{even}_p(q),\qquad x=\pm1,$$

which for p = 3 gives the weights 6q² + 8 and 12q. The threshold lines in the figures come from `threshold_constant`, which evaluates the paper's $2C_p(z)=2\,\mathbb E[(zB+G)^{2(p-1)}]$ with exact Gaussian moments. [test_dense_memory.py](test_dense_memory.py) checks the kernel, and the counts each script reports, against the energy evaluated directly on small codebooks. Run `python -m pytest formal` from the repository root.

## Lean algebra checks

[ShuffleVariance.lean](ShuffleVariance.lean) checks two integer identities. `orbitVariance` gives the loss in squared norm when entries on a permutation orbit are averaged; it is the denominator-cleared orbit decomposition behind the tensor-projection lemma of the manuscript. `cubicWeightPolynomial` sums squared cubic flip weights over the two possible site signs; the manuscript does not use it, but `predicted_stability` in [simulate_stability.py](simulate_stability.py) does.

[FlipCost.lean](FlipCost.lean) proves the identities the simulation kernel evaluates: the change of a cubic or quintic overlap term when one spin flips, and the form of the target's term in the corrupted-cue field. The probabilistic proofs are in the manuscript.

From this directory, with the [pinned Lean toolchain](lean-toolchain) installed, run:

```sh
lean ShuffleVariance.lean
lean FlipCost.lean
```
