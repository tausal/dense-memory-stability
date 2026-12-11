"""Exact strict fixed-point stability for critical Curie--Weiss codebooks (p = 3).

Snapshots are drawn exactly from the critical Curie--Weiss law
P(u) proportional to exp((sum_i u_i)^2 / (2N)): the number of plus spins is
sampled from its exact probability mass function, proportional to
binom(N, k) exp((2k - N)^2 / (2N)), and the plus sites are then a uniform
random set of that size. Each pattern carries an independent fair global
sign. For every trial all exact integer one-spin costs of the target are
evaluated at a grid of loads, with nested competitor prefixes, as in
simulate_threshold_reversal.py.

The per-trial output records the target's magnetization and its stability
at every load. A Gaussian approximation with the per-trial variance, in the
style of gaussian_heuristic.py, is computed for comparison.
"""

import argparse
import csv
import math
from pathlib import Path
from statistics import NormalDist

import matplotlib
import numpy as np

matplotlib.use("Agg")
from matplotlib import pyplot as plt


DENOMINATORS = [3, 4, 5, 6.5, 8, 10, 13, 16, 20, 25, 32, 40, 50, 64, 80, 100, 130, 160, 200, 260, 330]
COLORS = ("#7aa6d6", "#235c99", "#0b2e59")


def plus_count_law(sites):
    """Exact law of the number of plus spins under the critical Curie--Weiss weight."""
    k = np.arange(sites + 1)
    log_weight = np.array([math.lgamma(sites + 1) - math.lgamma(j + 1) - math.lgamma(sites - j + 1) for j in k])
    log_weight += (2 * k - sites) ** 2 / (2 * sites)
    weight = np.exp(log_weight - log_weight.max())
    return weight / weight.sum()


def curie_weiss_snapshots(rng, count, sites, law):
    plus = rng.choice(sites + 1, size=count, p=law)
    keys = rng.random((count, sites))
    ordered = np.sort(keys, axis=1)
    threshold = np.where(plus > 0, ordered[np.arange(count), np.maximum(plus - 1, 0)], -1.0)
    return np.where(keys <= threshold[:, None], 1, -1).astype(np.int8)


def trial_stability(rng, sites, loads, law):
    signal = sites**3 - (sites - 2)**3
    target = curie_weiss_snapshots(rng, 1, sites, law)[0]
    competitors = curie_weiss_snapshots(rng, loads[-1] - 1, sites, law)
    products = competitors * target
    overlaps = products.sum(axis=1, dtype=np.int64)
    signs = 2 * rng.integers(0, 2, size=len(overlaps), dtype=np.int64) - 1
    weights = signs * (6 * overlaps**2 + 8)
    offsets = 12 * signs * overlaps
    cost = np.full(sites, signal, dtype=np.int64)
    stable = np.zeros(len(loads), dtype=np.int8)
    start = 0
    for index, load in enumerate(loads):
        stop = load - 1
        window = slice(start, stop)
        cost += np.einsum("j,ji->i", weights[window], products[window], dtype=np.int64)
        cost -= offsets[window].sum()
        stable[index] = cost.min() > 0
        start = stop
    return int(target.sum()), stable


def heuristic_stability(rng, sites, loads, law, trials):
    """Independent-Gaussian-site approximation with the per-trial variance."""
    signal = 6.0 * (sites - 1) ** 2 + 2
    total = np.zeros(len(loads))
    for _ in range(trials):
        target_plus = rng.choice(sites + 1, p=law)
        plus = rng.choice(sites + 1, size=loads[-1] - 1, p=law)
        shared = rng.hypergeometric(target_plus, sites - target_plus, plus)
        q = (4 * shared - 2 * target_plus - 2 * plus + sites).astype(float)
        weight = 6 * q**2 + 8
        cumulative = np.cumsum(weight**2 - 24 * q**2 * weight / sites + 144 * q**2)
        for index, load in enumerate(loads):
            deviation = math.sqrt(cumulative[load - 2]) / signal
            total[index] += NormalDist().cdf(1 / deviation) ** sites
    return total / trials


def limit_curve(cs):
    """Limit for critical Curie--Weiss patterns: lambda-mass of {z : 6 + 12 m2 z^2 + 6 z^4 < c}."""
    z = np.linspace(-8, 8, 160001)
    density = np.exp(-z**4 / 12)
    density /= density.sum()
    m2 = (z**2 * density).sum()
    constant = 6 + 12 * m2 * z**2 + 6 * z**4
    return np.array([density[constant < c].sum() for c in cs]), m2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[128, 256, 512])
    parser.add_argument("--trials", type=int, default=400)
    parser.add_argument("--heuristic-trials", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261210)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("figures") / "curie_weiss")
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    denominators = np.array(DENOMINATORS, dtype=float)
    results = {}
    with args.output.with_suffix(".csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["N", "trial", "target_sum", *[f"stable_c{c:g}" for c in denominators]])
        for sites in args.sizes:
            loads = np.maximum(2, np.rint(sites**2 / (denominators[::-1] * math.log(sites))).astype(int))
            actual_c = (sites**2 / (loads * math.log(sites)))[::-1]
            law = plus_count_law(sites)
            rng = np.random.default_rng(np.random.SeedSequence([args.seed, sites]))
            sums, flags = [], []
            for trial in range(args.trials):
                total, stable = trial_stability(rng, sites, loads, law)
                stable = stable[::-1]
                sums.append(total)
                flags.append(stable)
                writer.writerow([sites, trial, total, *stable.tolist()])
            heuristic_rng = np.random.default_rng(np.random.SeedSequence([args.seed, sites, 1]))
            heuristic = heuristic_stability(heuristic_rng, sites, loads, law, args.heuristic_trials)[::-1]
            results[sites] = (actual_c, np.array(sums), np.array(flags), heuristic)
            print(f"N={sites} complete", flush=True)
    with args.output.with_name(args.output.name + "_summary").with_suffix(".csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["N", "c_requested", "c", "trials", "stable", "heuristic_stable"])
        for sites, (actual_c, _, flags, heuristic) in results.items():
            for index, c in enumerate(actual_c):
                writer.writerow([sites, denominators[index], c, len(flags), int(flags[:, index].sum()), heuristic[index]])
    plot(results, args.output)


def plot(results, output):
    largest = max(results)
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.2, 3.7))
    grid = np.geomspace(3, 400, 300)
    limit, m2 = limit_curve(grid)
    left.plot(grid, limit, color="#444", linewidth=1.4, label="asymptotic limit")
    z = NormalDist().inv_cdf((1 + 0.95) / 2)
    for color, (sites, (actual_c, _, flags, heuristic)) in zip(COLORS, sorted(results.items())):
        trials = len(flags)
        rate = flags.mean(axis=0)
        center = (rate + z**2 / (2 * trials)) / (1 + z**2 / trials)
        radius = z * np.sqrt(rate * (1 - rate) / trials + z**2 / (4 * trials**2)) / (1 + z**2 / trials)
        left.fill_between(actual_c, center - radius, center + radius, color=color, alpha=0.15, linewidth=0)
        left.plot(actual_c, rate, color=color, marker="o", markersize=2.6, linewidth=1.3, label=f"$N={sites}$")
        if sites == largest:
            left.plot(actual_c, heuristic, color=color, linestyle="--", linewidth=1.1,
                      label=f"trial-variance approx., $N={sites}$")
    left.set_xscale("log")
    left.set_xlabel(r"$c=N^2/(P\,\log N)$")
    left.set_ylabel("strict typical-target stability")
    left.set_ylim(-0.03, 1.03)
    left.legend(frameon=False, fontsize=7.5, loc="lower right")
    left.spines[["top", "right"]].set_visible(False)

    actual_c, sums, flags, _ = results[largest]
    rescaled = np.abs(sums) / largest**0.75
    # Smallest grid c from which the target stays stable at every larger c.
    always = np.flip(np.cumprod(np.flip(flags, axis=1), axis=1), axis=1).astype(bool)
    first = np.where(always.any(axis=1), always.argmax(axis=1), len(actual_c) - 1)
    critical = actual_c[first]
    right.scatter(rescaled, critical, s=6, color=COLORS[-1], alpha=0.45, linewidth=0)
    zs = np.linspace(0, rescaled.max() * 1.05, 200)
    constant = 6 + 12 * m2 * zs**2 + 6 * zs**4
    factor = NormalDist().inv_cdf(0.5 ** (1 / largest)) ** 2 / (2 * math.log(largest))
    right.plot(zs, constant, color="#444", linewidth=1.3, label=r"$2C_3^{\mathrm{CW}}(z)$")
    right.plot(zs, factor * constant, color="#444", linestyle=":", linewidth=1.2,
               label=rf"$\times\,\chi_N^2/(2\log N)={factor:.2f}$")
    right.set_yscale("log")
    right.set_xlabel(r"target $|N^{-3/4}\,\sum{}_i\, t_i|$", labelpad=6)
    right.set_ylabel(r"smallest stable $c$ on the grid")
    right.set_title(f"$N={largest}$", loc="left", fontsize=10)
    right.legend(frameon=False, fontsize=7.5, loc="upper left")
    right.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.subplots_adjust(wspace=0.32)
    fig.savefig(output.with_suffix(".png"), dpi=220)
    fig.savefig(output.with_suffix(".pdf"))
    plt.close(fig)


if __name__ == "__main__":
    main()
