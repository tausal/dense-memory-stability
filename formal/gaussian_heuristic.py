"""Gaussian heuristic for the 50% crossings, with the trial variance kept random.

For each trial the heuristic draws the target's plus count, the cue flips,
and every competitor's overlap with the (unsigned) cue: a hypergeometric
block part plus a fair binomial part. It computes the exact site average
of the squared integer weight for each competitor,
    (6q^2+8)^2 - 24 q^2 (6q^2+8)/N + 144 q^2,
sums over competitors, and treats the N sites as independent Gaussians
with this common variance. It therefore keeps finite-N moments, the spread
of the target and cue magnetizations, and the fluctuation of the variance
within a trial, and it drops dependence between sites and the
non-Gaussian tails of the signed sums. The crossings are compared with
the simulated ones in the supplied CSV files; both are interpolated
linearly in c between grid loads.
"""

import argparse
import csv
import math
from pathlib import Path

import numpy as np

from dense_memory import add_jobs_argument, gaussian_stability, matched_mass, run_jobs

STRATA = ("iid", "single_block", "mixture_fair_target", "mixture_large_target")


def heuristic_stability(rng, sites, rho, target_block, competitor_block, mass, loads, trials):
    flipped = math.floor(rho * sites)
    signal = 6.0 * (sites - 2 * flipped - 1) ** 2 + 2
    competitors = max(loads) - 1
    total = np.zeros(len(loads))
    for _ in range(trials):
        plus = target_block + rng.binomial(sites - target_block, 0.5)
        lost = rng.hypergeometric(plus, sites - plus, flipped) if flipped else 0
        cue_plus = plus - lost + (flipped - lost)
        blocked = rng.random(competitors) < mass
        sizes = np.where(blocked, competitor_block, 0)
        shared = np.zeros(competitors, dtype=np.int64)
        if competitor_block and blocked.any():
            shared[blocked] = rng.hypergeometric(cue_plus, sites - cue_plus, competitor_block, size=blocked.sum())
        q = (2 * shared - sizes + 2 * rng.binomial(sites - sizes, 0.5) - (sites - sizes)).astype(float)
        total += gaussian_stability(q, signal, sites, loads)
    return total / trials


def stratum_prediction(seed, sites, rho, stratum, setting, loads, trials):
    rng = np.random.default_rng(np.random.SeedSequence([seed, sites, round(1000 * rho), stratum]))
    target_block, competitor_block, mass = setting
    return heuristic_stability(rng, sites, rho, target_block, competitor_block, mass, loads, trials)


def crossing(cs, rates):
    order = np.argsort(cs)
    cs, rates = np.asarray(cs)[order], np.asarray(rates)[order]
    for j in range(1, len(cs)):
        if rates[j - 1] < 0.5 <= rates[j]:
            return cs[j - 1] + (0.5 - rates[j - 1]) / (rates[j] - rates[j - 1]) * (cs[j] - cs[j - 1])
    return float("nan")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="covariance_reversal.csv or noisy_cue.csv")
    parser.add_argument("--trials", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261209)
    add_jobs_argument(parser)
    args = parser.parse_args()
    rows = list(csv.DictReader(args.csv.open()))
    noisy = "rho" in rows[0]
    suffix = "_exact" if noisy else "_stable"
    lines, tasks = [], []
    for sites in sorted({int(row["N"]) for row in rows}):
        single = math.isqrt(math.isqrt(sites**3))
        large = math.isqrt(math.isqrt(16 * sites**3))
        mass = matched_mass(sites, single, large, 2)
        settings = ((0, 0, 0.0), (single, single, 1.0), (0, large, mass), (large, large, mass))
        for rho in sorted({float(row["rho"]) for row in rows} if noisy else {0.0}):
            subset = [row for row in rows if int(row["N"]) == sites and (not noisy or float(row["rho"]) == rho)]
            cs = [float(row["c"]) for row in subset]
            loads = [int(row["P"]) for row in subset]
            for stratum, (name, setting) in enumerate(zip(STRATA, settings)):
                observed = [int(row[name + suffix]) / int(row["trials_per_stratum"]) for row in subset]
                lines.append((sites, rho, name, cs, observed))
                tasks.append((args.seed, sites, rho, stratum, setting, loads, args.trials))
    print("N, rho, stratum, observed crossing, heuristic crossing")
    for (sites, rho, name, cs, observed), predicted in zip(lines, run_jobs(stratum_prediction, tasks, args.jobs)):
        print(f"{sites}, {rho}, {name}, {crossing(cs, observed):.1f}, {crossing(cs, predicted):.1f}", flush=True)


if __name__ == "__main__":
    main()
