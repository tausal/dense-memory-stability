"""Redraw the three simulation figures of the paper from the saved CSV files.

No simulation is run. The block and Curie--Weiss figures combine the N <= 512
runs with the preregistered N = 1024 runs; the corrupted-cue figure shows the
largest size, N = 1024. The simulation scripts, which produced every CSV file
read here, are not modified. Outputs go to figures/paper_reversal,
figures/paper_noisy_cue and figures/paper_curie_weiss (.pdf and .png).

    python formal/replot_figures.py
"""

import csv
import math
from pathlib import Path

import numpy as np

import simulate_curie_weiss as cw
import simulate_noisy_cue as cue
import simulate_threshold_reversal as reversal
from matplotlib import pyplot as plt

FIGURES = Path(__file__).with_name("figures")
CW_COLORS = ("#9ec2e6", "#5b8fc7", "#235c99", "#0b2e59")


def read_rows(*names):
    rows = []
    for name in names:
        with (FIGURES / name).open(newline="") as handle:
            rows += list(csv.DictReader(handle))
    return rows


def by_size(rows):
    sizes = {}
    for row in rows:
        sizes.setdefault(int(row["N"]), []).append(row)
    return dict(sorted(sizes.items()))


def reversal_results():
    """Rebuild simulate_threshold_reversal's results from its CSV files (moment 2)."""
    results = {}
    for sites, rows in by_size(read_rows("covariance_reversal.csv", "covariance_reversal_1024.csv")).items():
        trials = int(rows[0]["trials_per_stratum"])
        mass = float(rows[0]["large_block_mass"])
        actual_c = np.array([float(row["c"]) for row in rows])
        loads = np.array([int(row["P"]) for row in rows])
        names = ("iid_stable", "single_block_stable", "mixture_fair_target_stable", "mixture_large_target_stable")
        counts = [np.array([int(row[name]) for row in rows]) for name in names]
        # Bonferroni allocation for the two mixture strata, as in the simulation script.
        estimates = [reversal.wilson(count, trials, 0.95 if stratum < 2 else 0.975)
                     for stratum, count in enumerate(counts)]
        iid, block, fair_target, large_target = estimates
        mixture = (1 - mass) * fair_target + mass * large_target
        results[sites] = (actual_c, loads, mass, (iid, block, mixture), counts)
    return results


def plot_reversal(results, output, columns=3):
    """Figure 1: the layout of simulate_threshold_reversal.plot, in three columns.

    The figure is wider than the two-column original, so its fonts are one point
    larger to keep the printed size at the text width about the same.
    """
    with plt.rc_context({"font.size": 11}):
        _plot_reversal(results, output, columns)


def _plot_reversal(results, output, columns):
    order = 2
    limit_mass = reversal.LIMIT_MASSES[order]
    large_threshold = 2 * (3 + 352 * limit_mass)
    max_c = max(actual_c.max() for actual_c, *_ in results.values())
    labels_by_law = ("iid fair spins", "single shuffled block", reversal.MIXTURE_LABELS[order])
    rows = math.ceil(len(results) / columns)
    fig, axes = plt.subplots(rows, columns, figsize=(10, 2.75 * rows + 0.75), sharex=True, sharey=True, squeeze=False)
    for ax, (sites, (actual_c, _, _, estimates, _)) in zip(axes.flat, results.items()):
        for threshold in (6, 20, large_threshold):
            ax.axvline(threshold, color="#8b939a", linestyle=":", linewidth=0.9, zorder=0)
        ax.hlines(1 - limit_mass, 6, large_threshold, color=reversal.COLORS[2], linestyle="--", linewidth=1, alpha=0.55)
        for label, color, (rate, low, high) in zip(labels_by_law, reversal.COLORS, estimates):
            ax.fill_between(actual_c, low, high, color=color, alpha=0.12, linewidth=0)
            ax.plot(actual_c, rate, color=color, marker="o", markersize=2.6, linewidth=1.3, label=label)
        ax.set_title(f"$N = {sites}$", loc="left", fontsize=12)
        ax.set_xscale("log")
        ax.set_xlim(2.3, max_c * 1.06)
        ax.set_ylim(-0.035, 1.035)
        ticks = [3, 6, 10, 20, 30, 60, 182]
        ax.set_xticks(ticks, [str(tick) for tick in ticks])
        ax.tick_params(axis="x", labelsize=10)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
        ax.grid(axis="y", color="#d9dfe3", linewidth=0.7)
        ax.spines[["top", "right"]].set_visible(False)
    fig.supxlabel(r"$c=N^2/(P\,\log N)$  (larger $c$ means fewer patterns)", y=0.025)
    fig.supylabel("Strict typical-target stability", x=0.008)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.95, bottom=0.11, hspace=0.24, wspace=0.12)
    spare = list(axes.flat)[len(results):]
    for ax in spare:
        ax.set_visible(False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    if spare:
        # The legend and the key take the place of the empty panel.
        box = spare[0].get_position()
        centre = box.x0 + box.width / 2
        fig.legend(handles, labels, loc="center", frameon=False, fontsize=11,
                   bbox_to_anchor=(centre, box.y0 + box.height * 0.65))
        fig.text(centre, box.y0 + box.height * 0.2,
                 "Dotted lines: asymptotic thresholds.\nDashed line: asymptotic mixture plateau.\n"
                 "Shading: pointwise Wilson bands.", ha="center", va="center", fontsize=9, color="#444")
    else:
        fig.legend(handles, labels, loc="upper center", ncols=3, frameon=False)
    fig.savefig(output.with_suffix(".png"), dpi=220)
    fig.savefig(output.with_suffix(".pdf"))
    plt.close(fig)


def cue_results():
    """Rebuild simulate_noisy_cue's results for N = 1024 from its CSV file."""
    rows = read_rows("noisy_cue_1024.csv")
    noise = sorted({float(row["rho"]) for row in rows})
    results = {}
    for sites, size_rows in by_size(rows).items():
        first = [row for row in size_rows if float(row["rho"]) == noise[0]]
        actual_c = np.array([float(row["c"]) for row in first])
        loads = np.array([int(row["P"]) for row in first])
        mass = float(first[0]["large_block_mass"])
        trials = int(first[0]["trials_per_stratum"])
        strata = []
        for name in ("iid", "single_block", "mixture_fair_target", "mixture_large_target"):
            arrays = []
            for field in ("exact", "corrected_bits", "wrong_bits"):
                values = np.zeros((len(noise), len(actual_c)), dtype=np.int64)
                for row in size_rows:
                    level = noise.index(float(row["rho"]))
                    index = int(np.argmin(np.abs(actual_c - float(row["c"]))))
                    values[level, index] = int(row[f"{name}_{field}"])
                arrays.append(values)
            strata.append(tuple(arrays))
        results[sites] = (actual_c, loads, mass, strata)
    return results, trials, noise


def cw_results():
    """Rebuild simulate_curie_weiss's results from its CSV files."""
    trial_rows = by_size(read_rows("curie_weiss.csv", "curie_weiss_1024.csv"))
    summary_rows = by_size(read_rows("curie_weiss_summary.csv", "curie_weiss_1024_summary.csv"))
    columns = [f"stable_c{c:g}" for c in cw.DENOMINATORS]
    results = {}
    for sites, rows in trial_rows.items():
        summary = summary_rows[sites]
        actual_c = np.array([float(row["c"]) for row in summary])
        heuristic = np.array([float(row["heuristic_stable"]) for row in summary])
        sums = np.array([int(row["target_sum"]) for row in rows])
        flags = np.array([[int(row[name]) for name in columns] for row in rows])
        results[sites] = (actual_c, sums, flags, heuristic)
    return results


def main():
    plot_reversal(reversal_results(), FIGURES / "paper_reversal")
    results, trials, noise = cue_results()
    cue.plot(results, trials, noise, FIGURES / "paper_noisy_cue")
    cw.COLORS = CW_COLORS  # one more size than the simulation script plots
    cw.plot(cw_results(), FIGURES / "paper_curie_weiss")


if __name__ == "__main__":
    main()
