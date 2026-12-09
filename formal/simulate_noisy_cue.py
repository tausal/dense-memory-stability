"""One synchronous pass of the exact cubic rule from a corrupted cue.

The cue is the target with a uniformly random set of floor(rho N) sites
flipped. Every site is updated once by s_i <- sgn(E(s^{i,-}) - E(s^{i,+})),
evaluated exactly in integers. Exact recovery (the output equals the target;
ties count as errors) is recorded separately from the number of corrupted
bits corrected and the number of bits wrong after the pass.

For a competitor j with sign s_j, x_ji = t_i u^j_i, cue flips eps_i = -1 on
the corrupted set and q_j = (t * eps) . u^j, the competitor term of
xi^0_i h_i is s_j [(6 q_j^2 + 8) x_ji - 12 q_j eps_i]. The target term is
6 (N - 2|D| - eps_i)^2 + 2. Both are computed by dense_memory.fields_by_load.
"""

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


DENOMINATORS = [2.5, 3.5, 5, 7, 10, 14, 20, 28, 40, 57, 80, 113, 160, 226, 320, 453, 640, 905]
NOISE = [0.0, 0.1, 0.2, 0.3]
COLORS = ("#235c99", "#bc4b28", "#087d6d")
LABELS = ("iid fair spins", "single shuffled block", "covariance-matched mixture")


def recovery_counts(rng, sites, trials, loads, noise, target_block, competitor_block, block_mass):
    """Return exact-recovery, corrected-bit and wrong-bit totals per noise level and load."""
    exact = np.zeros((len(noise), len(loads)), dtype=np.int64)
    corrected = np.zeros_like(exact)
    wrong = np.zeros_like(exact)
    for _ in range(trials):
        target = snapshots(rng, 1, sites, target_block)[0]
        products = draw_competitors(rng, loads[-1] - 1, sites, competitor_block, block_mass)
        products *= target
        signs = 2 * rng.integers(0, 2, size=len(products), dtype=np.int64) - 1
        for level, rho in enumerate(noise):
            flipped = math.floor(rho * sites)
            eps = np.ones(sites, dtype=np.int64)
            if flipped:
                eps[rng.choice(sites, size=flipped, replace=False)] = -1
            corrupted = eps < 0
            for index, field in enumerate(fields_by_load(products, signs, loads, cue=eps)):
                correct = field > 0
                exact[level, index] += correct.all()
                corrected[level, index] += np.count_nonzero(correct & corrupted)
                wrong[level, index] += sites - np.count_nonzero(correct)
    return exact, corrected, wrong


def stratum_counts(seed, sites, stratum, trials, loads, noise, setting):
    rng = np.random.default_rng(np.random.SeedSequence([seed, sites, stratum]))
    counts = recovery_counts(rng, sites, trials, loads, noise, *setting)
    print(f"N={sites}, stratum={stratum + 1}/4 complete", flush=True)
    return tuple(values[:, ::-1] for values in counts)


def simulate(sizes, trials, seed, noise, denominators, jobs=1):
    plans, tasks = {}, []
    for sites in sizes:
        loads = np.maximum(2, np.rint(sites**2 / (denominators[::-1] * math.log(sites))).astype(int))
        actual_c = (sites**2 / (loads * math.log(sites)))[::-1]
        single_size = math.isqrt(math.isqrt(sites**3))
        large_size = math.isqrt(math.isqrt(16 * sites**3))
        mass = matched_mass(sites, single_size, large_size, 2)
        settings = ((0, 0, 0.0), (single_size, single_size, 1.0), (0, large_size, mass), (large_size, large_size, mass))
        plans[sites] = (actual_c, loads[::-1], mass)
        tasks += [(seed, sites, stratum, trials, loads, noise, setting) for stratum, setting in enumerate(settings)]
    finished = iter(run_jobs(stratum_counts, tasks, jobs))
    return {sites: (*plan, [next(finished) for _ in range(4)]) for sites, plan in plans.items()}


def save_data(results, trials, noise, path, denominators):
    names = ("iid", "single_block", "mixture_fair_target", "mixture_large_target")
    with path.open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        header = ["N", "rho", "flipped", "c_requested", "c", "P", "large_block_mass", "trials_per_stratum"]
        for name in names:
            header += [f"{name}_exact", f"{name}_corrected_bits", f"{name}_wrong_bits"]
        writer.writerow(header)
        for sites, (actual_c, loads, mass, strata) in results.items():
            for level, rho in enumerate(noise):
                for index, c in enumerate(actual_c):
                    row = [sites, rho, math.floor(rho * sites), denominators[index], c, loads[index], mass, trials]
                    for exact, corrected, wrong in strata:
                        row += [exact[level, index], corrected[level, index], wrong[level, index]]
                    writer.writerow(row)


def asymptotic_thresholds(rho):
    """Thresholds for the iid law, the single block and large-block targets of the covariance-matched mixture."""
    mass, scale = matched_limit_mass(2), 1 - 2 * rho
    return (threshold_constant(0, {0: 1}, scale=scale), threshold_constant(1, {1: 1}, scale=scale),
            threshold_constant(2, {0: 1 - mass, 2: mass}, scale=scale))


def plot(results, trials, noise, output):
    sites = max(results)
    actual_c, _, mass, strata = results[sites]
    levels = [level for level, rho in enumerate(noise) if rho > 0]
    fig, axes = plt.subplots(2, len(levels), figsize=(3.3 * len(levels), 5.6), sharex="col", squeeze=False)
    for column, level in enumerate(levels):
        rho = noise[level]
        flipped = math.floor(rho * sites)
        rates = []
        for stratum, (exact, corrected, wrong) in enumerate(strata):
            rates.append((wilson(exact[level], trials, 0.95 if stratum < 2 else 0.975),
                          wrong[level] / (trials * sites)))
        exact_curves = (rates[0][0], rates[1][0], (1 - mass) * rates[2][0] + mass * rates[3][0])
        wrong_curves = (rates[0][1], rates[1][1], (1 - mass) * rates[2][1] + mass * rates[3][1])
        top, bottom = axes[0, column], axes[1, column]
        for ax in (top, bottom):
            for threshold in asymptotic_thresholds(rho):
                ax.axvline(threshold, color="#8b939a", linestyle=":", linewidth=0.9, zorder=0)
            ax.set_xscale("log")
            ax.spines[["top", "right"]].set_visible(False)
        for label, color, (rate, low, high) in zip(LABELS, COLORS, exact_curves):
            top.fill_between(actual_c, low, high, color=color, alpha=0.12, linewidth=0)
            top.plot(actual_c, rate, color=color, marker="o", markersize=2.6, linewidth=1.3, label=label)
        for label, color, values in zip(LABELS, COLORS, wrong_curves):
            bottom.plot(actual_c, values, color=color, marker="o", markersize=2.6, linewidth=1.3)
        bottom.axhline(flipped / sites, color="#444", linestyle="--", linewidth=0.8)
        top.set_title(rf"$\rho={rho}$, $N={sites}$", loc="left", fontsize=10)
        top.set_ylim(-0.035, 1.035)
        top.grid(axis="y", color="#d9dfe3", linewidth=0.7)
        bottom.set_yscale("symlog", linthresh=1e-4)
        bottom.set_ylim(0, 1)
    axes[0, 0].set_ylabel("exact one-pass recovery")
    axes[1, 0].set_ylabel("fraction of bits wrong after pass")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncols=3, frameon=False, bbox_to_anchor=(0.5, 0.995))
    fig.supxlabel(r"$c=N^2/(P\,\log N)$", y=0.02)
    fig.subplots_adjust(left=0.09, right=0.985, top=0.88, bottom=0.1, hspace=0.12, wspace=0.22)
    fig.savefig(output.with_suffix(".png"), dpi=220)
    fig.savefig(output.with_suffix(".pdf"))
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sizes", type=int, nargs="+", default=[128, 256, 512])
    parser.add_argument("--trials", type=int, default=200, help="trials in each of the four target strata")
    parser.add_argument("--seed", type=int, default=20261208)
    parser.add_argument("--noise", type=float, nargs="+", default=NOISE)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("figures") / "noisy_cue")
    add_jobs_argument(parser)
    args = parser.parse_args()
    if min(args.sizes) < 32 or args.trials < 1 or not all(0 <= rho < 0.5 for rho in args.noise):
        parser.error("supply sizes of at least 32, positive trials and noise levels in [0, 1/2)")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    denominators = np.array(DENOMINATORS)
    results = simulate(args.sizes, args.trials, args.seed, args.noise, denominators, args.jobs)
    save_data(results, args.trials, args.noise, args.output.with_suffix(".csv"), denominators)
    plot(results, args.trials, args.noise, args.output)


if __name__ == "__main__":
    main()
