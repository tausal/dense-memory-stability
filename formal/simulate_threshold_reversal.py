"""Plot exact finite-size fixed-point stability for the equal-moment block laws."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib
import numpy as np

from dense_memory import (add_jobs_argument, draw_competitors, fields_by_load, matched_limit_mass, matched_mass,
                          run_jobs, snapshots, threshold_constant, wilson)

matplotlib.use("Agg")
from matplotlib import pyplot as plt


BASE_DENOMINATORS = [2.5, 3.5, 5, 6, 8, 10, 12.5, 15, 20, 25, 30, 40, 55, 75, 105.3, 140, 180]
COLORS = ("#235c99", "#bc4b28", "#087d6d")
MIXTURE_LABELS = {2: "covariance-matched mixture", 4: "fourth-moment match", 6: "sixth-moment match"}


def stability_counts(rng, sites, trials, loads, target_block, competitor_block, block_mass):
    counts = np.zeros(len(loads), dtype=int)
    for _ in range(trials):
        target = snapshots(rng, 1, sites, target_block)[0]
        products = draw_competitors(rng, loads[-1] - 1, sites, competitor_block, block_mass)
        products *= target
        # A fair global sign per competitor makes the stored law sign-symmetric.
        signs = 2 * rng.integers(0, 2, size=len(products), dtype=np.int64) - 1
        for index, cost in enumerate(fields_by_load(products, signs, loads)):
            counts[index] += cost.min() > 0
    return counts


def stratum_counts(seed, sites, stratum, trials, loads, setting):
    rng = np.random.default_rng(np.random.SeedSequence([seed, sites, stratum]))
    counts = stability_counts(rng, sites, trials, loads, *setting)[::-1]
    print(f"N={sites}, stratum={stratum + 1}/4 complete", flush=True)
    return counts


def simulate(sizes, trials, seed, order, denominators, jobs=1):
    plans, tasks = {}, []
    for sites in sizes:
        # Adjacent c values share competitor prefixes, with increasing P.
        loads = np.maximum(2, np.rint(sites**2 / (denominators[::-1] * math.log(sites))).astype(int))
        actual_c = (sites**2 / (loads * math.log(sites)))[::-1]
        single_size = math.isqrt(math.isqrt(sites**3))
        large_size = math.isqrt(math.isqrt(16 * sites**3))
        mass = matched_mass(sites, single_size, large_size, order)
        settings = ((0, 0, 0.0), (single_size, single_size, 1.0), (0, large_size, mass), (large_size, large_size, mass))
        plans[sites] = (actual_c, loads, mass)
        tasks += [(seed, sites, stratum, trials, loads, setting) for stratum, setting in enumerate(settings)]
    finished = iter(run_jobs(stratum_counts, tasks, jobs))
    results = {}
    for sites, (actual_c, loads, mass) in plans.items():
        counts_by_type = [next(finished) for _ in range(4)]
        # Bonferroni allocation for the two mixture strata.
        estimates = [wilson(counts, trials, 0.95 if stratum < 2 else 0.975)
                     for stratum, counts in enumerate(counts_by_type)]
        iid, block, fair_target, large_target = estimates
        mixture = (1 - mass) * fair_target + mass * large_target
        results[sites] = (actual_c, loads[::-1], mass, (iid, block, mixture), counts_by_type)
    return results


def save_data(results, trials, path, denominators):
    with path.open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(("N", "c_requested", "c", "P", "large_block_mass", "trials_per_stratum", "iid_stable", "single_block_stable",
                         "mixture_fair_target_stable", "mixture_large_target_stable", "mixture_stability"))
        for sites, (actual_c, loads, mass, estimates, counts) in results.items():
            for index, c in enumerate(actual_c):
                writer.writerow((sites, denominators[index], c, loads[index], mass, trials,
                                 *(values[index] for values in counts), estimates[2][0, index]))


def plot(results, output, order, max_c):
    limit_mass = matched_limit_mass(order)
    thresholds = (threshold_constant(0, {0: 1}), threshold_constant(1, {1: 1}),
                  threshold_constant(2, {0: 1 - limit_mass, 2: limit_mass}))
    labels_by_law = ("iid fair spins", "single shuffled block", MIXTURE_LABELS[order])
    rows = math.ceil(len(results) / 2)
    fig, axes = plt.subplots(rows, 2, figsize=(9, 3.15 * rows + 0.85), sharex=True, sharey=True, squeeze=False)
    for ax, (sites, (actual_c, _, _, estimates, _)) in zip(axes.flat, results.items()):
        for threshold in thresholds:
            ax.axvline(threshold, color="#8b939a", linestyle=":", linewidth=0.9, zorder=0)
        ax.hlines(1 - limit_mass, thresholds[0], thresholds[2], color=COLORS[2], linestyle="--", linewidth=1, alpha=0.55)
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
    add_jobs_argument(parser)
    args = parser.parse_args()
    if min(args.sizes) < 32 or args.trials < 1 or len(set(args.sizes)) != len(args.sizes):
        parser.error("supply distinct sizes of at least 32 and a positive number of trials")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    denominators = np.array(BASE_DENOMINATORS + ([182, 220, 260] if args.moment == 2 else []))
    results = simulate(args.sizes, args.trials, args.seed, args.moment, denominators, args.jobs)
    save_data(results, args.trials, args.output.with_suffix(".csv"), denominators)
    plot(results, args.output, args.moment, denominators[-1])


if __name__ == "__main__":
    main()
