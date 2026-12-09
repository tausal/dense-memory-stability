Simulation code and data for "Strict fixed points in odd-degree dense
associative memory: sharp thresholds and magnetized patterns"

Extract the archive and install the pinned versions from its root:

  pip install -r requirements.txt

Then run, from the formal/ directory:

  python simulate_threshold_reversal.py --moment 2 --seed 20261207 --trials 200 --output ../reproduction/covariance_reversal
  python simulate_threshold_reversal.py --moment 4 --seed 20261207 --trials 200 --output ../reproduction/threshold_reversal
  python simulate_noisy_cue.py --seed 20261208 --trials 200 --output ../reproduction/noisy_cue
  python simulate_curie_weiss.py --seed 20261210 --trials 400 --output ../reproduction/curie_weiss
  python gaussian_heuristic.py figures/covariance_reversal.csv
  python gaussian_heuristic.py figures/noisy_cue.csv

Add --jobs K to any of these to use K processes; the output does not
depend on K. With the pinned versions every count in formal/figures/
reproduces exactly; the Gaussian column of curie_weiss_summary.csv can
differ in its last floating-point digits across platforms.

covariance_reversal.csv (--moment 2) and threshold_reversal.csv
(--moment 4) give requested and realized c values, integer codebook
loads P, the matched large-block weight large_block_mass, and raw
stable-target counts for the iid law, the single block and both mixture
target strata. The final column is the mixture estimate obtained by
weighting those two strata.

noisy_cue.csv gives, for each size N, noise level rho, number of flipped
spins and load, the exact-recovery count, the total number of corrupted
bits corrected and the total number of wrong output bits, for the same
four strata. One synchronous pass is made from a cue with floor(rho N)
flipped spins.

gaussian_heuristic.py prints the 50% crossings of the observed counts and
of a Gaussian approximation with the per-trial variance (seed 20261209,
2000 sampled trials per stratum and load).

curie_weiss.csv has one row per trial (size, target magnetization and
stability at each requested c); curie_weiss_summary.csv gives the stable
counts per load and the same kind of Gaussian approximation.

All scripts share formal/dense_memory.py. Its flip kernel is checked
against a direct evaluation of the energy by

  python -m pytest formal

run from the archive root.
