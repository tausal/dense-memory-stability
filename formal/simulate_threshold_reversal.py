"""Plot exact finite-size fixed-point stability for the Corollary 5 comparison."""

import argparse
import csv
from fractions import Fraction
import math
from pathlib import Path
from statistics import NormalDist

import matplotlib
import numpy as np

from simulate_stability import snapshots

matplotlib.use("Agg")
from matplotlib import pyplot as plt


BASE_DENOMINATORS = [2.5, 3.5, 5, 6, 8, 10, 12.5, 15, 20, 25, 30, 40, 55, 75, 105.3, 140, 180]
COLORS = ("#235c99", "#bc4b28", "#087d6d")
LIMIT_MASSES = {2: 0.25, 4: math.sqrt(7 / 352), 6: math.sqrt(61 / 8656)}
MIXTURE_LABELS = {2: "covariance-matched mixture", 4: "fourth-moment match", 6: "sixth-moment match"}


def overlap_moment(sites, block_size, order):
    """Return an exact even moment of the unnormalized overlap."""
    total = 0
    for shared in range(max(0, 2 * block_size - sites), block_size + 1):
        free = sites - shared
        fair_moments = (1, free, 3 * free**2 - 2 * free, 15 * free**3 - 30 * free**2 + 16 * free)
        moment = sum(math.comb(order, 2*r) * shared**(order-2*r) * fair_moments[r]
                     for r in range(order//2 + 1))
        total += math.comb(block_size, shared) * math.comb(sites - block_size, block_size - shared) * moment
    return Fraction(total, math.comb(sites, block_size))


def matched_mass(sites, single_size, large_size, order):
    fair = overlap_moment(sites, 0, order)
    single = overlap_moment(sites, single_size, order)
    large = overlap_moment(sites, large_size, order)
    return math.sqrt((single - fair) / (large - fair))


def draw_competitors(rng, count, sites, block_size, block_mass):
    if block_mass == 1.0:
        return snapshots(rng, count, sites, block_size)
    spins = snapshots(rng, count, sites, 0)
    if block_mass:
        rows = np.flatnonzero(rng.random(count) < block_mass)
        if rows.size:
            spots = rng.random((rows.size, sites)).argpartition(block_size - 1, axis=1)
            spins[rows[:, None], spots[:, :block_size]] = 1
    return spins


def stability_counts(rng, sites, trials, loads, target_block, competitor_block, block_mass):
    signal = sites**3 - (sites - 2)**3
    counts = np.zeros(len(loads), dtype=int)
    for _ in range(trials):
        target = snapshots(rng, 1, sites, target_block)[0]
        competitors = draw_competitors(rng, loads[-1] - 1, sites, competitor_block, block_mass)
        products = competitors * target
        overlaps = products.sum(axis=1, dtype=np.int64)
        signs = 2 * rng.integers(0, 2, size=len(overlaps), dtype=np.int64) - 1
        weights = signs * (6 * overlaps**2 + 8)
        offsets = 12 * signs * overlaps
        cost = np.full(sites, signal, dtype=np.int64)
        start = 0
        for index, load in enumerate(loads):
            stop = load - 1
            window = slice(start, stop)
            cost += np.einsum("j,ji->i", weights[window], products[window], dtype=np.int64)
            cost -= offsets[window].sum()
            counts[index] += cost.min() > 0
            start = stop
    return counts


def wilson(counts, trials, confidence):
    z = NormalDist().inv_cdf((1 + confidence) / 2)
    rate = counts / trials
    center = (rate + z**2 / (2 * trials)) / (1 + z**2 / trials)
    radius = z * np.sqrt(rate * (1 - rate) / trials + z**2 / (4 * trials**2)) / (1 + z**2 / trials)
    return np.stack((rate, np.maximum(0, center - radius), np.minimum(1, center + radius)))


def simulate(sizes, trials, seed, order, denominators):
    results = {}
    for sites in sizes:
        # Adjacent c values share competitor prefixes, with increasing P.
        loads = np.maximum(2, np.rint(sites**2 / (denominators[::-1] * math.log(sites))).astype(int))
        actual_c = (sites**2 / (loads * math.log(sites)))[::-1]
        single_size = math.isqrt(math.isqrt(sites**3))
        large_size = math.isqrt(math.isqrt(16 * sites**3))
        mass = matched_mass(sites, single_size, large_size, order)
        settings = ((0, 0, 0.0), (single_size, single_size, 1.0), (0, large_size, mass), (large_size, large_size, mass))
        estimates = []
        counts_by_type = []
        for stratum, (target, competitor, probability) in enumerate(settings):
            rng = np.random.default_rng(np.random.SeedSequence([seed, sites, stratum]))
            counts = stability_counts(rng, sites, trials, loads, target, competitor, probability)[::-1]
            counts_by_type.append(counts)
            # Bonferroni allocation for the two mixture strata.
            estimates.append(wilson(counts, trials, 0.95 if stratum < 2 else 0.975))
            print(f"N={sites}, stratum={stratum + 1}/4 complete", flush=True)
        iid, block, fair_target, large_target = estimates
        mixture = (1 - mass) * fair_target + mass * large_target
        results[sites] = (actual_c, loads[::-1], mass, (iid, block, mixture), counts_by_type)
    return results


def save_data(results, trials, path, denominators):
    with path.open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("N", "c_requested", "c", "P", "large_block_mass", "trials_per_stratum", "iid_stable", "single_block_stable",
                         "mixture_fair_target_stable", "mixture_large_target_stable", "mixture_stability"))
        for sites, (actual_c, loads, mass, estimates, counts) in results.items():
            for index, c in enumerate(actual_c):
                writer.writerow((sites, denominators[index], c, loads[index], mass, trials,
                                 *(values[index] for values in counts), estimates[2][0, index]))


def plot(results, output, order, max_c):
    limit_mass = LIMIT_MASSES[order]
    large_threshold = 2 * (3 + 352 * limit_mass)
    labels_by_law = ("iid fair spins", "single shuffled block", MIXTURE_LABELS[order])
    rows = math.ceil(len(results) / 2)
    fig, axes = plt.subplots(rows, 2, figsize=(9, 3.15 * rows + 0.85), sharex=True, sharey=True, squeeze=False)
    for ax, (sites, (actual_c, _, _, estimates, _)) in zip(axes.flat, results.items()):
        for threshold in (6, 20, large_threshold):
            ax.axvline(threshold, color="#8b939a", linestyle=":", linewidth=0.9, zorder=0)
        ax.hlines(1 - limit_mass, 6, large_threshold, color=COLORS[2], linestyle="--", linewidth=1, alpha=0.55)
        for label, color, (rate, low, high) in zip(labels_by_law, COLORS, estimates):
            ax.fill_between(actual_c, low, high, color=color, alpha=0.12, linewidth=0)
            ax.plot(actual_c, rate, color=color, marker="o", markersize=2.8, linewidth=1.4, label=label)
        ax.set_title(f"$N = {sites}$", loc="left", fontsize=11)
        ax.set_xscale("log")
        ax.set_xlim(2.3, max_c * 1.06)
        ax.set_ylim(-0.035, 1.035)
        ticks = [3, 6, 10, 20, 30, 60, 105, 182 if order == 2 else 180]
        ax.set_xticks(ticks, [str(tick) for tick in ticks])
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
        ax.grid(axis="y", color="#d9dfe3", linewidth=0.7)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in list(axes.flat)[len(results):]:
        ax.set_visible(False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncols=3, frameon=False, bbox_to_anchor=(0.52, 0.965))
    fig.supxlabel(r"$c=N^2/(P\,\log N)$  (larger $c$ means fewer patterns)", y=0.065)
    fig.supylabel("Strict typical-target stability", x=0.025)
    fig.text(0.51, 0.02, "Dotted lines: asymptotic thresholds. Dashed line: asymptotic mixture plateau. Shading: pointwise Wilson bands.",
             ha="center", fontsize=8, color="#444")
    fig.subplots_adjust(left=0.105, right=0.98, top=0.88, bottom=0.13, hspace=0.19, wspace=0.15)
    fig.savefig(output.with_suffix(".png"), dpi=220)
    fig.savefig(output.with_suffix(".pdf"))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[64, 128, 256, 512])
    parser.add_argument("--trials", type=int, default=200, help="trials in each of the four target strata")
    parser.add_argument("--seed", type=int, default=20261207)
    parser.add_argument("--moment", type=int, choices=(2, 4, 6), default=4)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("figures") / "threshold_reversal")
    args = parser.parse_args()
    if min(args.sizes) < 32 or args.trials < 1 or len(set(args.sizes)) != len(args.sizes):
        parser.error("supply distinct sizes of at least 32 and a positive number of trials")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    denominators = np.array(BASE_DENOMINATORS + ([182, 220, 260] if args.moment == 2 else []))
    results = simulate(args.sizes, args.trials, args.seed, args.moment, denominators)
    save_data(results, args.trials, args.output.with_suffix(".csv"), denominators)
    plot(results, args.output, args.moment, denominators[-1])


if __name__ == "__main__":
    main()
