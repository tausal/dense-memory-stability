"""Compare strict typical-target stability in the iid and shuffled-block laws.

Each simulated row is followed by a heuristic Gaussian prediction that uses
the exact finite-size overlap moments, averaged over the target's
magnetization.
"""

import argparse
import math

import numpy as np


LOAD_MULTIPLIERS = (0.75, 1.0, 1.5, 2.0, 3.0, 4.0)


def snapshots(rng, count, sites, block_size):
    spins = 2 * rng.integers(0, 2, size=(count, sites), dtype=np.int8) - 1
    if block_size:
        order = rng.random((count, sites)).argpartition(block_size - 1, axis=1)
        spins[np.arange(count)[:, None], order[:, :block_size]] = 1
    return spins


def stored_loads(sites, moment_constant):
    threshold = sites**2 / (2 * moment_constant * math.log(sites))
    return [max(2, round(multiplier * threshold)) for multiplier in LOAD_MULTIPLIERS]


def log_binomial(n, r):
    return math.lgamma(n + 1) - math.lgamma(r + 1) - math.lgamma(n - r + 1)


def predicted_stability(sites, moment_constant, block_size):
    """Heuristic stability fraction from independent Gaussian sites.

    For a target with magnetization M, a competitor's overlap is X + R,
    where X sums the target over a uniform block of block_size sites and R
    is a fair sum over the other sites. The exact conditional moments of
    the overlap give the site-averaged sign variance per competitor through
    the cubic weight polynomial. Each site is then treated as an independent
    Gaussian with that variance, and the probability that all costs are
    positive is averaged over the target's magnetization.
    """
    free = sites - block_size
    signal = sites**3 - (sites - 2)**3
    loads = stored_loads(sites, moment_constant)
    stable = [0.0] * len(loads)
    for plus_free in range(free + 1):
        weight = math.exp(log_binomial(free, plus_free) - free * math.log(2))
        if weight < 1e-15:
            continue
        plus = block_size + plus_free
        second = fourth = 0.0
        for drawn_plus in range(max(0, block_size - (sites - plus)), min(block_size, plus) + 1):
            probability = math.exp(
                log_binomial(plus, drawn_plus)
                + log_binomial(sites - plus, block_size - drawn_plus)
                - log_binomial(sites, block_size)
            )
            block_sum = 2 * drawn_plus - block_size
            second += probability * block_sum**2
            fourth += probability * block_sum**4
        overlap_fourth = fourth + 6 * second * free + 3 * free**2 - 2 * free
        overlap_second = second + free
        per_competitor = (
            36 * (sites - 4) * overlap_fourth + (240 * sites - 192) * overlap_second + 64 * sites
        ) / (sites * signal**2)
        for index, load in enumerate(loads):
            deviation = math.sqrt((load - 1) * per_competitor)
            site_failure = 0.5 * math.erfc(1 / (math.sqrt(2) * deviation))
            stable[index] += weight * (1 - site_failure) ** sites
    return stable


def run(rng, sites, trials, moment_constant, block_size):
    loads = stored_loads(sites, moment_constant)
    stable = np.zeros(len(loads), dtype=int)
    signal = sites**3 - (sites - 2)**3
    for _ in range(trials):
        target = snapshots(rng, 1, sites, block_size)[0]
        competitors = snapshots(rng, loads[-1] - 1, sites, block_size)
        products = (competitors * target).astype(np.int64)
        overlaps = products.sum(axis=1)
        signs = 2 * rng.integers(0, 2, size=len(overlaps), dtype=np.int64) - 1
        weights = signs * (6 * overlaps**2 + 8)
        offsets = 12 * signs * overlaps
        interference = np.zeros(sites, dtype=np.int64)
        start = 0
        for index, load in enumerate(loads):
            stop = load - 1
            window = slice(start, stop)
            interference += weights[window] @ products[window] - offsets[window].sum()
            stable[index] += (signal + interference).min() > 0
            start = stop
    return stable


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", nargs="+", type=int, default=[64, 128, 256])
    parser.add_argument("--trials", type=int, default=100)
    parser.add_argument("--seed", type=int, default=215)
    args = parser.parse_args()
    if min(args.sizes) < 2 or args.trials < 1:
        parser.error("sizes must be at least two and trials must be positive")

    rng = np.random.default_rng(args.seed)
    print(f"Seed {args.seed}, {args.trials} trials per size and law")
    print("N     law            " + " ".join(f"{x:>6g}x" for x in LOAD_MULTIPLIERS))
    for sites in args.sizes:
        experiments = (("iid", 3, 0), ("shuffled block", 10, math.isqrt(math.isqrt(sites**3))))
        for label, constant, block_size in experiments:
            counts = run(rng, sites, args.trials, constant, block_size)
            rates = " ".join(f"{count / args.trials:>7.2f}" for count in counts)
            print(f"{sites:<5} {label:<14} {rates}", flush=True)
            predicted = predicted_stability(sites, constant, block_size)
            rates = " ".join(f"{rate:>7.2f}" for rate in predicted)
            print(f"{sites:<5} {'  predicted':<14} {rates}", flush=True)


if __name__ == "__main__":
    main()
