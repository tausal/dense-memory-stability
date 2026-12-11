# N = 1024 runs: preregistration

**Status: FROZEN on 2026-12-11.** The freeze is the commit of the public repository github.com/tausal/dense-memory-stability that adds these files, pushed before any N = 1024 simulation ran:

- this file;
- [predict_n1024.py](predict_n1024.py);
- [figures/n1024_predictions.csv](figures/n1024_predictions.csv), [figures/n1024_cue_predictions.csv](figures/n1024_cue_predictions.csv) and [figures/n1024_cw_predictions.csv](figures/n1024_cw_predictions.csv).

Its hash is in that repository's history and is cited in the simulation supplement after the runs. Nothing at N = 1024 had been simulated at the freeze, and no N = 1024 output, pilot or partial run was looked at before it. Any later change to these files is a new commit, visible against the freeze.

## Scope

Three experiments are repeated at N = 1024, each with the code, grid, seed and trial count of its published N ≤ 512 run. The manuscript makes finite-size statements about each, and the runs test them on a size not yet seen.

1. **Covariance-matched block laws** (Figure 1, Section 4.1 table): the reversal and plateau, and the two Gaussian approximations of the crossings.
2. **One pass from a corrupted cue** (Figure 2): the ordering of the crossings, which orderings the figure resolves, the wrong-bit comparison, and one open item. At N ≤ 512 the lower ordering at ρ = 0.3 is never resolved.
3. **Critical Curie–Weiss codebooks** (Figure 3): agreement with the per-trial-variance approximation and the sign of the finite-size shift.

None of the runs tests a limiting constant. The finite-size factor $\chi_N^2/(2\log N)$ is only 0.741 at N = 1024 (0.844 at $N=2^{20}$), and the boundary remark puts the window's relative width at order $\log\log N/\log N$.

## Environment and code

- **Environment:** NumPy 2.4.6, Matplotlib 3.11.0, Python 3.11.0, for all three runs; the predictions were computed in the same environment. The published cue and Curie–Weiss runs recorded NumPy 2.4.6 and Matplotlib 3.11.0, the published block run NumPy 2.5.4 and Matplotlib 3.11.2.
- **Code:** the simulation scripts as of the freeze commit. `simulate_threshold_reversal.py`, `simulate_stability.py`, `simulate_noisy_cue.py` and `gaussian_heuristic.py` are unchanged since bedb496. `simulate_curie_weiss.py` was last changed in e5d0e88 and 66a4179, which touched only a docstring and the figure's labels and layout.

## Common definitions

- **Observed crossing:** the first upward crossing of 0.5 by the observed fraction, interpolated linearly in $c$ between grid loads, as in the manuscript.
- **Observed 95% interval:** from the pointwise 95% Wilson bounds at each grid load, interpolated in the same way. The upper bound's crossing gives the left end and the lower bound's crossing the right end. This is a descriptive band, not a confidence interval with exact coverage: the bands are pointwise, and the loads share nested competitor prefixes within a trial.
- **Scoring:** `python formal/predict_n1024.py score` prints every quantity below from the simulated CSV files, next to the frozen predictions, and gives PASS or FAIL for each rule. Every rule is reported with its numbers, whatever the outcome.
- **Dry run:** each scorer was run on the published N = 512 data against recomputed N = 512 predictions; the results are given per experiment. This only checks the code, since the rules were written with that data in view.
- **Calibration:** `python formal/predict_n1024.py forecast` estimates, for every rule that compares the data with an approximation, the probability of passing if that approximation were exact. It draws 200 or 400 trials from the frozen curves, 4000 times. The simulations share competitor prefixes across loads within a trial, so the true joint law of the counts lies between independent loads and the comonotone extreme (each trial succeeds at every load whose probability exceeds one uniform variable); both are computed, and the ranges below span them. At N = 1024 the agreement rules pass with these probabilities: P1 0.983–0.988, P2 0.970–0.992, each half of Q5 0.977–0.991, W1 0.955–0.980 and W2 0.973–0.986. R1 passes with probability 0.93–0.95. The failure probabilities sum to 0.13–0.23, so a single failed agreement rule is weak evidence on its own, and the outcome sections below are read with this in mind.

## 1. Covariance-matched block laws

```sh
python formal/simulate_threshold_reversal.py --moment 2 --sizes 1024 --trials 200 --seed 20261207 --output formal/figures/covariance_reversal_1024
```

- **Seed:** 20261207, as for N ≤ 512. Each stratum draws from `SeedSequence([20261207, 1024, stratum])`, a stream not used before.
- **Trials:** 200 per target stratum.
- **Grid:** requested $c$ = 2.5, 3.5, 5, 6, 8, 10, 12.5, 15, 20, 25, 30, 40, 55, 75, 105.3, 140, 180, 182, 220, 260. The loads are $P=\operatorname{round}(N^2/(c\log N))$, so $P$ = 60,511 at $c=2.5$.
- **Cost:** the work per trial is proportional to $NP\propto N^3/\log N$, about 7.2 times that at N = 512. Peak memory is estimated, not measured, at roughly 1.5 GB.

### Data already seen

Observed / trial-variance crossings, from the manuscript's Section 4.1 table:

| stratum | N = 64 | 128 | 256 | 512 |
| --- | ---: | ---: | ---: | ---: |
| iid | 3.6 / 3.9 | 4.1 / 4.1 | 4.5 / 4.3 | 4.4 / 4.4 |
| single block | 8.1 / 9.7 | 11.2 / 11.8 | 11.8 / 13.0 | 13.4 / 13.6 |
| large-block target | 51 / 73 | 76 / 97 | 99 / 112 | 109 / 121 |

Fair-target and large-block-target stable counts out of 200:

| N | 64 | 128 | 256 | 512 |
| --- | --- | --- | --- | --- |
| c = 10 | 195 / 1 | 199 / 0 | 198 / 0 | 200 / 0 |
| c = 30 | 200 / 21 | 200 / 5 | 200 / 0 | 200 / 0 |

### Predictions

The trial-variance curves use seed 20261209 and 2000 sampled trials per stratum and load, the scheme of `gaussian_heuristic.py`. Recomputing N = 512 gives 4.4, 13.6 and 121.3, against the published 4.4, 13.6 and 121.

| stratum | limiting-variance crossing | trial-variance crossing | trial-variance stability at c = 10 | at c = 30 |
| --- | ---: | ---: | ---: | ---: |
| iid | 4.4 | 4.5 | 0.999 | 1.000 |
| single block | 14.8 | 14.2 | 0.143 | 0.984 |
| mixture, fair target | 4.4 | 4.5 | 0.998 | 1.000 |
| mixture, large-block target | 134.8 | 129.8 | 0.000 | 0.000 |

The large-block weight is $\theta_{1024,2}$ = 0.2493, so the mixture plateau is $1-\theta_{1024,2}$ = 0.7507.

### Rules

Primary:

- **P1 (iid).** The trial-variance crossing lies in the observed 95% interval.
- **P2 (single block).** The trial-variance crossing lies in the observed 95% interval.
- **P3 (large-block target).** The trial-variance crossing lies above the observed 95% interval, so the discrepancy keeps its sign.
- **P4 (reversal and plateau).**
  - (a) At c = 10 the single-block estimate is below the mixture estimate, and at c = 30 above it.
  - (b) At both loads at least 196 of the 200 fair-target trials are stable and at most 4 of the 200 large-block-target trials are, so the mixture estimate is within 0.03 of $1-\theta_{1024,2}$.

Secondary, extrapolated from N ≤ 512:

- **S1.** The observed large-block crossing is at least 0.895 times the trial-variance crossing. That is the unrounded N = 512 ratio, 108.6/121.3, so the rule says the discrepancy does not grow.
- **S2.** For the single-block and large-block strata the observed crossing lies below the limiting-variance crossing, as at every N ≤ 512.

**Dry run at N = 512:** every rule passes.
- iid: observed 4.4, interval [4.2, 4.5], trial-variance 4.4.
- Single block: observed 13.4, interval [12.4, 14.4], trial-variance 13.6.
- Large-block target: observed 108.6, interval [100.7, 117.4], against a trial-variance crossing of 121.3.

### What an outcome would mean

- **P1 or P2 fails:** Section 4.1's statements that the iid crossings agree with both approximations, and that the trial-variance approximation removes most of the single-block gap, need revising.
- **P3 fails:** the large-block discrepancy is not visible at N = 1024, and Section 4.1 reports that it closes.
- **P4 fails:** Figure 1's qualitative pattern does not survive at N = 1024. This contradicts no theorem, but it undercuts the simulations as an illustration of them.
- **S1 fails:** the large-block gap grows with N, against the trend at N ≤ 512, and the finite-size account in Section 4.1 is in doubt.

## 2. One pass from a corrupted cue

```sh
python formal/simulate_noisy_cue.py --sizes 1024 --seed 20261208 --trials 200 --output formal/figures/noisy_cue_1024
```

- **Seed:** 20261208, as for N ≤ 512. Each stratum draws from `SeedSequence([20261208, 1024, stratum])`, a stream not used before.
- **Trials:** 200 per target stratum, at each of ρ = 0, 0.1, 0.2, 0.3.
- **Grid:** requested $c$ = 2.5, 3.5, 5, 7, 10, 14, 20, 28, 40, 57, 80, 113, 160, 226, 320, 453, 640, 905, so $P$ = 60,511 at $c=2.5$.
- **Cost:** the work per trial is proportional to $NP$, about 7.2 times that of the N = 512 run of this script, which covers four noise levels per trial. Peak memory has not been measured.

### Data already seen

Observed exact-recovery crossings, with 95% intervals at N = 512, from `figures/noisy_cue.csv`:

| ρ | stratum | N = 128 | 256 | 512 | 512, trial-variance |
| --- | --- | ---: | ---: | ---: | ---: |
| 0.1 | iid | 8.7 | 9.7 | 10.7 [10.1, 11.2] | 10.8 |
| 0.1 | single block | 18.6 | 22.7 | 23.2 [21.5, 24.9] | 24.2 |
| 0.1 | large-block target | 91.9 | 113.4 | 133.2 [124.9, 141.4] | 141.8 |
| 0.2 | iid | 27.6 | 32.5 | 34.1 [32.6, 35.7] | 34.1 |
| 0.2 | single block | 38.2 | 51.5 | 55.6 [52.4, 59.8] | 54.9 |
| 0.2 | large-block target | 119.6 | 168.0 | 181.8 [165.0, 198.2] | 197.3 |
| 0.3 | iid | 105.6 | 134.7 | 157.6 [150.5, 168.5] | 167.4 |
| 0.3 | single block | 124.0 | 165.7 | 198.0 [185.9, 210.3] | 209.7 |
| 0.3 | large-block target | 209.5 | 282.6 | 377.6 [348.2, 406.6] | 422.6 |

Figure 2's bands (single block: pointwise 95% Wilson; mixture: the $\theta$-weighted combination of the two stratum 97.5% Wilson intervals) resolve the lower ordering (mixture above single block) and the upper ordering (single block above mixture) at both ρ = 0.1 and 0.2 for every N ≤ 512. At ρ = 0.3 the lower ordering is resolved at no N ≤ 512, and the upper ordering only at N = 512. The wrong-bit statement of Section 4.1 holds at N = 256 and 512 and fails at one load at N = 128 (ρ = 0.1, c = 5).

### Predictions

Trial-variance crossings, from `gaussian_heuristic.py`'s scheme (seed 20261209, 2000 sampled trials per stratum and load). Recomputing N = 512 reproduces the published ρ = 0.1 values 10.8, 24.2 and 142 (141.8). The asymptotic constants of Corollary 3.10 do not depend on N.

| ρ | iid | single block | mixture, fair target | large-block target | asymptotic (fair, single, large) |
| --- | ---: | ---: | ---: | ---: | --- |
| 0.1 | 11.2 | 25.4 | 11.1 | 152.9 | 14.6, 35.4, 217.6 |
| 0.2 | 34.8 | 58.0 | 34.7 | 213.4 | 46.3, 81.6, 307.6 |
| 0.3 | 179.3 | 220.9 | 176.5 | 448.4 | 234.4, 311.4, 662.4 |

### Rules

Primary:

- **Q1 (crossing order).** At each ρ = 0.1, 0.2, 0.3 the observed crossings are ordered iid < single block < large-block target.
- **Q2 (both orderings at moderate noise).** At ρ = 0.1 and at ρ = 0.2 the bands resolve both the lower and the upper ordering at some grid load.
- **Q3 (upper ordering at ρ = 0.3).** The bands resolve the upper ordering at some grid load.
- **Q4 (no reversal in wrong bits).** At every load with ρ > 0 where some single-block or mixture-stratum trial fails, and the single block or the mixture recovers exactly in at least 5% of trials, the mixture's weighted wrong-bit total exceeds the single block's. This is Section 4.1's statement for N = 256 and 512. Failure is decided on integer counts.
- **Q5 (trial-variance agreement).** At ρ = 0.1 the iid and single-block trial-variance crossings lie in the observed 95% intervals.

New at N = 1024:

- **R1 (lower ordering at ρ = 0.3).** The bands resolve the lower ordering at ρ = 0.3. This has not happened at any N ≤ 512. If the trial-variance curves were exact it would happen with probability 0.93–0.95 at N = 1024, against 0.50–0.53 at N = 512.

Not scored, reported: the large-block observed / trial-variance ratio at each ρ. At N = 512 the trial-variance crossing lay above the observed interval at ρ = 0.1 (barely) and 0.3, but inside it at ρ = 0.2, so no direction is predicted.

**Dry run at N = 512:** Q1–Q5 pass and R1 fails, as the N = 512 data and the forecast there suggest.

### What an outcome would mean

- **Q1, Q2 or Q3 fails:** Section 4.1's description of the orderings does not carry to N = 1024 and is restricted to the sizes simulated.
- **Q4 fails:** the sentence that the bit error rate does not reverse is restricted to N ≤ 512, or withdrawn.
- **Q5 fails:** Section 4.1's comparison with the trial-variance values at ρ = 0.1 is weakened.
- **R1 passes:** at ρ = 0.3 the overlap of the fair and single-block transitions is a finite-size effect that has closed by N = 1024. **R1 fails:** the trial-variance approximation misjudges the separation of those transitions at ρ = 0.3. At N = 512 the observed crossings of both strata were already about 6% below it.

## 3. Critical Curie–Weiss codebooks

```sh
python formal/simulate_curie_weiss.py --sizes 1024 --seed 20261210 --trials 400 --output formal/figures/curie_weiss_1024
```

- **Seed:** 20261210, as for N ≤ 512. The trials draw from `SeedSequence([20261210, 1024])`, a stream not used before. The script's own Gaussian approximation draws from `SeedSequence([20261210, 1024, 1])` with 2000 sampled trials. That is the stream used for the frozen curve, so the run must reproduce `figures/n1024_cw_predictions.csv` exactly, and the scorer checks this.
- **Trials:** 400.
- **Grid:** requested $c$ = 3, 4, 5, 6.5, 8, 10, 13, 16, 20, 25, 32, 40, 50, 64, 80, 100, 130, 160, 200, 260, 330, so $P$ = 50,426 at $c=3$.
- **Cost:** about 7.2 times the N = 512 run of this script.

### Data already seen

From `figures/curie_weiss_summary.csv`:

| N | observed crossing [95% interval] | trial-variance crossing | max \|observed − approximation\| | observed − limit, requested 6.5 ≤ c ≤ 130 |
| --- | --- | ---: | ---: | --- |
| 128 | 9.3 [8.1, 10.7] | 10.9 | 0.059 | 0.065 to 0.263 |
| 256 | 11.7 [9.7, 13.8] | 11.7 | 0.027 | 0.047 to 0.206 |
| 512 | 11.0 [9.4, 12.9] | 12.3 | 0.036 | 0.052 to 0.185 |

### Predictions

At N = 1024 the trial-variance crossing is 13.5, and the approximation lies 0.037–0.163 above the limit for requested 6.5 ≤ c ≤ 130. Recomputing N = 512 reproduces the published curve bit for bit.

### Rules

- **W1.** The trial-variance crossing, 13.5, lies in the observed 95% interval.
- **W2.** The largest absolute difference between the observed stable fraction and the approximation over the 21 grid loads is at most 0.07.
- **W3.** The observed stable fraction exceeds the limit at every requested 6.5 ≤ c ≤ 130, so the finite-size shift keeps its sign.

Section 5 states that at N = 512 the observed fraction is within 0.04 of the approximation at every grid load. That is reported at N = 1024 but not scored. With 400 trials it would fail by chance in 32–61% of runs even if the approximation were exact, so a value above 0.04 is no evidence against the approximation. W2's bound of 0.07 passes with probability 0.97–0.99 in that case.

**Dry run at N = 512:** W1, W2 and W3 pass: trial-variance crossing 12.3 in the observed interval [9.4, 12.9], largest deviation 0.036, gap to the limit 0.052 to 0.185.

### What an outcome would mean

- **W1 or W2 fails:** Section 5's statement of agreement with the trial-variance approximation is restricted to N ≤ 512.
- **W3 fails:** the observed fraction is at or below the limit at some load of the window, and the direction of the finite-size shift does not hold at N = 1024.

## After the runs

- Run the three commands above, in that order, in the stated environment, then `python formal/predict_n1024.py score`.
- Add N = 1024 to the Section 4.1 table and to the text on Figures 2 and 3, with the scored outcomes.
- Add the CSV files and this file to the simulation supplement, and cite the freeze commit in its README.
- Report every rule, failed ones included.
