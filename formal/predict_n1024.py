"""Frozen predictions for the N = 1024 runs, and their scoring.

Three experiments, each with the code, grid, seeds and trial counts of its
published N <= 512 run:

* block: simulate_threshold_reversal.py --moment 2 (covariance-matched block laws);
* cue: simulate_noisy_cue.py (one synchronous pass from a corrupted cue);
* cw: simulate_curie_weiss.py (critical Curie--Weiss codebooks).

Stage "predict" (run before any N = 1024 simulation) computes the Gaussian
approximations of the manuscript with independent draws:

* block: the limiting-variance crossing 2 C_3(z) chi_N^2 / (2 log N), with
  chi_N the median of the maximum of N standard normals, and the
  trial-variance curve of gaussian_heuristic.py with its seed scheme;
* cue: the trial-variance curve of gaussian_heuristic.py at rho = 0.1, 0.2, 0.3;
* cw: the per-trial-variance curve of simulate_curie_weiss.py with the seed
  that script itself uses, and the limit curve of the manuscript.

Each experiment is first recomputed at N = 512 and checked against the
published values. Stage "forecast" estimates the probability of passing each
agreement rule if the frozen approximation were exact. Stage "score" reads the simulated N = 1024 CSV files and
the frozen predictions and prints PASS or FAIL for every rule of
N1024_preregistration.md. Rules are evaluated only for the CSV files that exist.
"""

import argparse
import csv
import math
from pathlib import Path
from statistics import NormalDist

import numpy as np

from gaussian_heuristic import STRATA, crossing, heuristic_stability
from simulate_curie_weiss import DENOMINATORS as CW_DENOMINATORS
from simulate_curie_weiss import heuristic_stability as cw_heuristic_stability
from simulate_curie_weiss import limit_curve, plus_count_law
from simulate_noisy_cue import DENOMINATORS as CUE_DENOMINATORS
from simulate_noisy_cue import asymptotic_thresholds
from simulate_threshold_reversal import BASE_DENOMINATORS, matched_mass, wilson

HERE = Path(__file__).parent
FIGURES = HERE / "figures"
BLOCK_DENOMINATORS = np.array(BASE_DENOMINATORS + [182, 220, 260])
LIMIT_CONSTANTS = {"iid": 6.0, "single_block": 20.0, "mixture_fair_target": 6.0, "mixture_large_target": 182.0}
CUE_NOISE = (0.1, 0.2, 0.3)
R1_FORECAST = True  # forecast stage: resolved with probability 0.93-0.95 at N = 1024 if the approximation were exact
HEURISTIC_SEED = 20261209
CW_SEED = 20261210
FROZEN = {
    "block": FIGURES / "n1024_predictions.csv",
    "cue": FIGURES / "n1024_cue_predictions.csv",
    "cw": FIGURES / "n1024_cw_predictions.csv",
}
SIMULATED = {
    "block": FIGURES / "covariance_reversal_1024.csv",
    "cue": FIGURES / "noisy_cue_1024.csv",
    "cw": FIGURES / "curie_weiss_1024_summary.csv",
}


def grid(sites, denominators):
    loads = np.maximum(2, np.rint(sites**2 / (np.asarray(denominators, dtype=float)[::-1] * math.log(sites))).astype(int))
    actual_c = (sites**2 / (loads * math.log(sites)))[::-1]
    return actual_c, loads[::-1]


def chi_factor(sites):
    chi = NormalDist().inv_cdf(0.5 ** (1 / sites))
    return chi**2 / (2 * math.log(sites))


def bracket(sites):
    """Remark on the boundary: the window factor at the median, y = -log log 2."""
    y = -math.log(math.log(2))
    return 1 - (math.log(math.log(sites)) + math.log(4 * math.pi) - 2 * y) / (2 * math.log(sites))


def block_settings(sites):
    single = math.isqrt(math.isqrt(sites**3))
    large = math.isqrt(math.isqrt(16 * sites**3))
    mass = matched_mass(sites, single, large, 2)
    return mass, ((0, 0, 0.0), (single, single, 1.0), (0, large, mass), (large, large, mass))


def predict_block(sizes, trials):
    rows = []
    for sites in sizes:
        actual_c, loads = grid(sites, BLOCK_DENOMINATORS)
        mass, settings = block_settings(sites)
        for stratum, (name, setting) in enumerate(zip(STRATA, settings)):
            rng = np.random.default_rng(np.random.SeedSequence([HEURISTIC_SEED, sites, 0, stratum]))
            curve = heuristic_stability(rng, sites, 0.0, *setting, list(loads), trials)
            limiting = LIMIT_CONSTANTS[name] * chi_factor(sites)
            trial = crossing(actual_c, curve)
            print(f"block N={sites} {name}: limiting-variance {limiting:.1f}, trial-variance {trial:.1f}", flush=True)
            for c_requested, c, load, rate in zip(BLOCK_DENOMINATORS, actual_c, loads, curve):
                rows.append((sites, name, mass, c_requested, c, load, rate, limiting, trial))
    with FROZEN["block"].open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("N", "stratum", "large_block_mass", "c_requested", "c", "P", "trial_variance_stability",
                         "limiting_variance_crossing", "trial_variance_crossing"))
        writer.writerows(rows)


def predict_cue(sizes, trials, noise):
    rows = []
    for sites in sizes:
        actual_c, loads = grid(sites, CUE_DENOMINATORS)
        mass, settings = block_settings(sites)
        for rho in noise:
            for stratum, (name, setting) in enumerate(zip(STRATA, settings)):
                rng = np.random.default_rng(np.random.SeedSequence([HEURISTIC_SEED, sites, round(1000 * rho), stratum]))
                curve = heuristic_stability(rng, sites, rho, *setting, list(loads), trials)
                trial = crossing(actual_c, curve)
                print(f"cue N={sites} rho={rho} {name}: trial-variance {trial:.1f}", flush=True)
                for c_requested, c, load, rate in zip(CUE_DENOMINATORS, actual_c, loads, curve):
                    rows.append((sites, rho, name, mass, c_requested, c, load, rate, trial))
    with FROZEN["cue"].open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("N", "rho", "stratum", "large_block_mass", "c_requested", "c", "P",
                         "trial_variance_exact", "trial_variance_crossing"))
        writer.writerows(rows)


def predict_cw(sizes, trials):
    rows = []
    for sites in sizes:
        actual_c, loads = grid(sites, CW_DENOMINATORS)
        law = plus_count_law(sites)
        rng = np.random.default_rng(np.random.SeedSequence([CW_SEED, sites, 1]))
        # simulate_curie_weiss.py passes the loads in decreasing c order and reverses the result.
        curve = cw_heuristic_stability(rng, sites, loads[::-1], law, trials)[::-1]
        limit, _ = limit_curve(actual_c)
        trial = crossing(actual_c, curve)
        print(f"cw N={sites}: trial-variance crossing {trial:.1f}", flush=True)
        for c_requested, c, load, rate, lim in zip(CW_DENOMINATORS, actual_c, loads, curve, limit):
            rows.append((sites, c_requested, c, load, rate, lim, trial))
    with FROZEN["cw"].open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("N", "c_requested", "c", "P", "heuristic_stable", "limit", "trial_variance_crossing"))
        writer.writerows(rows)


COUPLINGS = ("independent", "comonotone")


def draw_counts(rng, curve, trials, coupling):
    """Stable counts per load if the frozen curve were the true success probability.

    The simulations share competitor prefixes across loads within a trial, so the true joint law
    lies between independent loads and the comonotone extreme, in which each trial succeeds at
    every load whose probability exceeds one uniform variable.
    """
    curve = np.clip(curve, 0, 1)
    if coupling == "independent":
        return rng.binomial(trials, curve)
    return (rng.random(trials)[:, None] <= curve[None, :]).sum(axis=0)


def contains(cs, counts, trials, value):
    _, (left, right), *_ = observed_crossing(cs, counts, trials)
    return left <= value <= right


def forecast(sites, replicates=4000):
    """Probability of passing each statistical rule if the frozen approximation were exact.

    A calibration aid printed before the freeze; it is not itself part of any rule.
    """
    rng = np.random.default_rng(np.random.SeedSequence([HEURISTIC_SEED, sites, 99]))
    block = [row for row in csv.DictReader(FROZEN["block"].open()) if int(row["N"]) == sites]
    cue = [row for row in csv.DictReader(FROZEN["cue"].open()) if int(row["N"]) == sites]
    cw = [row for row in csv.DictReader(FROZEN["cw"].open()) if int(row["N"]) == sites]
    mass = float(cue[0]["large_block_mass"])

    def curve(rows, column, **match):
        chosen = [row for row in rows if all(str(row[key]) == str(value) for key, value in match.items())]
        return np.array([float(row["c"]) for row in chosen]), np.array([float(row[column]) for row in chosen])

    for coupling in COUPLINGS:
        hits = {}

        def tally(label, passed):
            hits[label] = hits.get(label, 0) + bool(passed)

        for _ in range(replicates):
            for name, label in (("iid", "P1"), ("single_block", "P2")):
                cs, p = curve(block, "trial_variance_stability", stratum=name)
                tally(label, contains(cs, draw_counts(rng, p, 200, coupling), 200, crossing(cs, p)))
            for name in ("iid", "single_block"):
                cs, p = curve(cue, "trial_variance_exact", rho=0.1, stratum=name)
                tally(f"Q5 {name}", contains(cs, draw_counts(rng, p, 200, coupling), 200, crossing(cs, p)))
            for rho in CUE_NOISE:
                cs, single_p = curve(cue, "trial_variance_exact", rho=rho, stratum="single_block")
                _, fair_p = curve(cue, "trial_variance_exact", rho=rho, stratum="mixture_fair_target")
                _, large_p = curve(cue, "trial_variance_exact", rho=rho, stratum="mixture_large_target")
                single = wilson(draw_counts(rng, single_p, 200, coupling), 200, 0.95)
                mixture = ((1 - mass) * wilson(draw_counts(rng, fair_p, 200, coupling), 200, 0.975)
                           + mass * wilson(draw_counts(rng, large_p, 200, coupling), 200, 0.975))
                tally(f"lower ordering resolved, rho={rho}", np.any(mixture[1] > single[2]))
                tally(f"upper ordering resolved, rho={rho}", np.any(single[1] > mixture[2]))
            cs, p = curve(cw, "heuristic_stable")
            requested = np.array([float(row["c_requested"]) for row in cw])
            limit = np.array([float(row["limit"]) for row in cw])
            counts = draw_counts(rng, p, 400, coupling)
            rate = counts / 400
            tally("W1", contains(cs, counts, 400, crossing(cs, p)))
            tally("W2 max deviation <= 0.07", np.abs(rate - p).max() <= 0.07)
            tally("max deviation <= 0.04 (not a rule)", np.abs(rate - p).max() <= 0.04)
            window = (requested >= 6.5) & (requested <= 130)
            tally("W3", np.all(rate[window] > limit[window]))
        print(f"forecast N={sites}, {coupling} loads: "
              + "; ".join(f"{label} {count / replicates:.3f}" for label, count in hits.items()), flush=True)


def observed_crossing(cs, counts, trials):
    rate, low, high = wilson(np.asarray(counts), trials, 0.95)
    return crossing(cs, rate), (crossing(cs, high), crossing(cs, low)), rate, low, high


def report(verdicts):
    for label, passed in verdicts.items():
        print(("PASS " if passed else "FAIL ") + label)


def score_block(simulated, frozen, sites):
    observed = [row for row in csv.DictReader(simulated.open()) if int(row["N"]) == sites]
    predicted = [row for row in csv.DictReader(frozen.open()) if int(row["N"]) == sites]
    cs = np.array([float(row["c"]) for row in observed])
    trials = int(observed[0]["trials_per_stratum"])
    results = {}
    for name in STRATA:
        counts = np.array([int(row[name + "_stable"]) for row in observed])
        point, interval, *_ = observed_crossing(cs, counts, trials)
        frozen_rows = [row for row in predicted if row["stratum"] == name]
        trial = float(frozen_rows[0]["trial_variance_crossing"])
        limiting = float(frozen_rows[0]["limiting_variance_crossing"])
        results[name] = (point, interval, trial, limiting, counts)
        print(f"block {name}: observed {point:.1f}, 95% interval [{interval[0]:.1f}, {interval[1]:.1f}], "
              f"trial-variance {trial:.1f}, limiting-variance {limiting:.1f}")
    requested = [float(row["c_requested"]) for row in observed]
    single = results["single_block"][4] / trials
    mixture = np.array([float(row["mixture_stability"]) for row in observed])
    fair, large_counts = results["mixture_fair_target"][4], results["mixture_large_target"][4]
    at = {c: requested.index(c) for c in (10.0, 30.0)}

    def inside(name):
        _, (left, right), trial, _, _ = results[name]
        return left <= trial <= right

    large_point, large_interval, large_trial, large_limiting, _ = results["mixture_large_target"]
    for c in (10.0, 30.0):
        j = at[c]
        print(f"block c={c:g}: single block {single[j]:.3f}, mixture {mixture[j]:.4f}, "
              f"fair-target {fair[j]}/{trials}, large-block-target {large_counts[j]}/{trials}")
    report({
        "P1 iid: trial-variance crossing in the observed interval": inside("iid"),
        "P2 single block: trial-variance crossing in the observed interval": inside("single_block"),
        "P3 large-block target: trial-variance crossing above the observed interval": large_trial > large_interval[1],
        "P4a single block below the mixture at c=10, above at c=30":
            single[at[10.0]] < mixture[at[10.0]] and single[at[30.0]] > mixture[at[30.0]],
        "P4b fair targets >= 196/200 and large-block targets <= 4/200 at c=10 and c=30":
            all(fair[at[c]] >= 196 and large_counts[at[c]] <= 4 for c in (10.0, 30.0)),
        "S1 large-block observed / trial-variance >= 0.895": large_point >= 0.895 * large_trial,
        "S2 observed below limiting-variance for single block and large-block target":
            results["single_block"][0] < results["single_block"][3] and large_point < large_limiting,
    })


def score_cue(simulated, frozen, sites):
    observed = [row for row in csv.DictReader(simulated.open()) if int(row["N"]) == sites]
    predicted = [row for row in csv.DictReader(frozen.open()) if int(row["N"]) == sites]
    trials = int(observed[0]["trials_per_stratum"])
    order = ("iid", "single_block", "mixture_large_target")
    found = {}
    for rho in CUE_NOISE:
        subset = [row for row in observed if float(row["rho"]) == rho]
        cs = np.array([float(row["c"]) for row in subset])
        for name in STRATA:
            counts = [int(row[name + "_exact"]) for row in subset]
            point, interval, *_ = observed_crossing(cs, counts, trials)
            trial = float(next(row["trial_variance_crossing"] for row in predicted
                                if float(row["rho"]) == rho and row["stratum"] == name))
            found[rho, name] = (point, interval, trial)
            print(f"cue rho={rho} {name}: observed {point:.1f}, 95% interval [{interval[0]:.1f}, {interval[1]:.1f}], "
                  f"trial-variance {trial:.1f}")
    mass = float(observed[0]["large_block_mass"])
    wrong_ok = True
    for row in observed:
        if float(row["rho"]) == 0.0:
            continue
        single_exact = int(row["single_block_exact"]) / trials
        mixture_exact = ((1 - mass) * int(row["mixture_fair_target_exact"]) + mass * int(row["mixture_large_target_exact"])) / trials
        # Decided on integer counts: the weighted mixture rate need not equal 1 exactly in floating point.
        some_fail = min(int(row[name + "_exact"]) for name in STRATA[1:]) < trials
        if some_fail and max(single_exact, mixture_exact) >= 0.05:
            single_wrong = int(row["single_block_wrong_bits"])
            mixture_wrong = (1 - mass) * int(row["mixture_fair_target_wrong_bits"]) + mass * int(row["mixture_large_target_wrong_bits"])
            if not mixture_wrong > single_wrong:
                wrong_ok = False
                print(f"cue wrong bits: no excess at rho={row['rho']}, c={row['c_requested']}")

    def ordered(rho):
        points = [found[rho, name][0] for name in order]
        return points[0] < points[1] < points[2]

    resolved = {}
    for rho in CUE_NOISE:
        subset = [row for row in observed if float(row["rho"]) == rho]
        lower, upper = band_orderings(subset, trials, mass)
        resolved[rho] = (lower, upper)
        print(f"cue rho={rho}: lower ordering resolved at c = {lower}, upper ordering at c = {upper}")

    def inside(rho, name):
        point, (left, right), trial = found[rho, name]
        return left <= trial <= right

    report({
        "Q1 crossings ordered iid < single block < large-block target at rho = 0.1, 0.2, 0.3":
            all(ordered(rho) for rho in CUE_NOISE),
        "Q2 both orderings resolved at rho = 0.1 and 0.2": all(all(resolved[rho]) for rho in (0.1, 0.2)),
        "Q3 upper ordering resolved at rho = 0.3": bool(resolved[0.3][1]),
        "Q4 mixture has more wrong bits wherever some trial fails and either law recovers in >= 5% (rho > 0)": wrong_ok,
        "Q5 iid and single-block trial-variance crossings in the observed intervals at rho = 0.1":
            inside(0.1, "iid") and inside(0.1, "single_block"),
        f"R1 lower ordering at rho = 0.3 {'resolved' if R1_FORECAST else 'not resolved'}, as forecast":
            bool(resolved[0.3][0]) == R1_FORECAST,
    })


def band_orderings(subset, trials, mass):
    """Grid loads at which Figure 2's bands separate the mixture from the single block.

    The single-block band is the pointwise 95% Wilson interval; the mixture band is the
    convex combination of the two stratum 97.5% Wilson intervals, as in the figure. The
    lower ordering (mixture above single block) is resolved at a load where the mixture's
    lower bound exceeds the single block's upper bound; the upper ordering the reverse.
    """
    def band(name, confidence):
        return wilson(np.array([int(row[name + "_exact"]) for row in subset]), trials, confidence)

    single = band("single_block", 0.95)
    mixture = (1 - mass) * band("mixture_fair_target", 0.975) + mass * band("mixture_large_target", 0.975)
    cs = [float(row["c_requested"]) for row in subset]
    lower = [cs[j] for j in np.flatnonzero(mixture[1] > single[2])]
    upper = [cs[j] for j in np.flatnonzero(single[1] > mixture[2])]
    return lower, upper


def score_cw(simulated, frozen, sites):
    observed = [row for row in csv.DictReader(simulated.open()) if int(row["N"]) == sites]
    predicted = [row for row in csv.DictReader(frozen.open()) if int(row["N"]) == sites]
    cs = np.array([float(row["c"]) for row in observed])
    trials = int(observed[0]["trials"])
    counts = np.array([int(row["stable"]) for row in observed])
    point, interval, rate, low, high = observed_crossing(cs, counts, trials)
    heuristic = np.array([float(row["heuristic_stable"]) for row in predicted])
    limit = np.array([float(row["limit"]) for row in predicted])
    trial = float(predicted[0]["trial_variance_crossing"])
    outside = int(np.sum((heuristic < low) | (heuristic > high)))
    requested = np.array([float(row["c_requested"]) for row in observed])
    window = (requested >= 6.5) & (requested <= 130)
    gap = rate[window] - limit[window]
    deviation = np.abs(rate - heuristic).max()
    print(f"cw: observed crossing {point:.1f}, 95% interval [{interval[0]:.1f}, {interval[1]:.1f}], "
          f"trial-variance {trial:.1f}; max |observed - heuristic| {deviation:.3f}; "
          f"heuristic outside the pointwise band at {outside} of {len(cs)} loads (reported, not a rule); "
          f"observed minus limit on requested 6.5 <= c <= 130 from {gap.min():.3f} to {gap.max():.3f}")
    run_heuristic = np.array([float(row["heuristic_stable"]) for row in observed])
    print(f"cw: run's own heuristic identical to the frozen one: {np.array_equal(run_heuristic, heuristic)} "
          f"(max difference {np.abs(run_heuristic - heuristic).max():.2e})")
    report({
        "W1 trial-variance crossing in the observed interval": interval[0] <= trial <= interval[1],
        "W2 max |observed - heuristic| over the grid <= 0.07": deviation <= 0.07,
        "W3 observed stability above the limit at every requested 6.5 <= c <= 130": bool(np.all(gap > 0)),
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("predict", "forecast", "score"))
    parser.add_argument("--experiments", nargs="+", choices=("block", "cue", "cw"), default=["block", "cue", "cw"])
    parser.add_argument("--sizes", type=int, nargs="+", default=[512, 1024])
    parser.add_argument("--trials", type=int, default=2000, help="sampled trials of the Gaussian approximations")
    parser.add_argument("--replicates", type=int, default=4000, help="simulated outcomes per coupling in the forecast")
    args = parser.parse_args()
    if args.stage == "predict":
        FIGURES.mkdir(parents=True, exist_ok=True)
        if "block" in args.experiments:
            predict_block(args.sizes, args.trials)
        if "cue" in args.experiments:
            predict_cue(args.sizes, args.trials, CUE_NOISE)
        if "cw" in args.experiments:
            predict_cw(args.sizes, args.trials)
        for sites in args.sizes:
            print(f"N={sites}: chi factor {chi_factor(sites):.3f}, window bracket {bracket(sites):.3f}")
            for rho in CUE_NOISE:
                print(f"  rho={rho}: asymptotic cue thresholds " + ", ".join(f"{t:.1f}" for t in asymptotic_thresholds(rho)))
    elif args.stage == "forecast":
        for sites in args.sizes:
            forecast(sites, args.replicates)
    else:
        scorers = {"block": score_block, "cue": score_cue, "cw": score_cw}
        for name in args.experiments:
            if SIMULATED[name].exists():
                scorers[name](SIMULATED[name], FROZEN[name], 1024)
            else:
                print(f"{name}: {SIMULATED[name].name} not found, not scored")


if __name__ == "__main__":
    main()
