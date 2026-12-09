"""Brute-force checks of the flip kernel and of the scripts that use it.

Every check compares the closed-form fields against the energy
E(s) = -sum_mu (s . u^mu)^p evaluated directly on small codebooks.
Run from the repository root with `python -m pytest formal`.
"""

import math

import numpy as np
import pytest

from dense_memory import (draw_competitors, fields_by_load, flip_polynomials, gaussian_stability, matched_limit_mass,
                          matched_mass, row_chunks, snapshots, threshold_constant)
from simulate_curie_weiss import curie_weiss_snapshots, plus_count_law, trial_stability
from simulate_noisy_cue import asymptotic_thresholds, recovery_counts
from simulate_threshold_reversal import stability_counts

# (target block, competitor block, block mass): iid, single block, and both mixture strata.
LAWS = [(0, 0, 0.0), (5, 5, 1.0), (0, 9, 0.4), (9, 9, 0.4)]


def energy(state, book, degree):
    return -sum(int(q) ** degree for q in book.astype(np.int64) @ state.astype(np.int64))


def brute_flip_costs(target, book, degree):
    base = energy(target, book, degree)
    costs = []
    for i in range(len(target)):
        flipped = target.copy()
        flipped[i] = -flipped[i]
        costs.append(energy(flipped, book, degree) - base)
    return np.array(costs)


def brute_update_fields(target, cue, book, degree):
    """t_i (E(s with s_i = -1) - E(s with s_i = +1)) at every site of the cue state s."""
    fields = []
    for i in range(len(target)):
        up, down = cue.copy(), cue.copy()
        up[i], down[i] = 1, -1
        fields.append(int(target[i]) * (energy(down, book, degree) - energy(up, book, degree)))
    return np.array(fields)


def random_codebook(rng, sites, count, law):
    target_block, competitor_block, mass = law
    target = snapshots(rng, 1, sites, target_block)[0]
    competitors = draw_competitors(rng, count, sites, competitor_block, mass)
    signs = 2 * rng.integers(0, 2, size=count, dtype=np.int64) - 1
    return target, competitors, signs


def stored(target, competitors, signs, count):
    """The target followed by the first count signed competitors."""
    return np.vstack([target, competitors[:count] * signs[:count, None]])


# The samplers as they were when the paper's data was produced, drawing
# every random number in one call. The chunked samplers must match them.

def original_snapshots(rng, count, sites, block_size):
    spins = 2 * rng.integers(0, 2, size=(count, sites), dtype=np.int8) - 1
    if block_size:
        order = rng.random((count, sites)).argpartition(block_size - 1, axis=1)
        spins[np.arange(count)[:, None], order[:, :block_size]] = 1
    return spins


def original_draw_competitors(rng, count, sites, block_size, block_mass):
    if block_mass == 1.0:
        return original_snapshots(rng, count, sites, block_size)
    spins = original_snapshots(rng, count, sites, 0)
    if block_mass:
        rows = np.flatnonzero(rng.random(count) < block_mass)
        if rows.size:
            spots = rng.random((rows.size, sites)).argpartition(block_size - 1, axis=1)
            spins[rows[:, None], spots[:, :block_size]] = 1
    return spins


def original_curie_weiss_snapshots(rng, count, sites, law):
    plus = rng.choice(sites + 1, size=count, p=law)
    keys = rng.random((count, sites))
    ordered = np.sort(keys, axis=1)
    threshold = np.where(plus > 0, ordered[np.arange(count), np.maximum(plus - 1, 0)], -1.0)
    return np.where(keys <= threshold[:, None], 1, -1).astype(np.int8)


@pytest.mark.parametrize("chunk_rows", [1, 3, 50, None])
@pytest.mark.parametrize("law", LAWS)
def test_chunked_samplers_reproduce_original_streams(chunk_rows, law):
    sites, count = 32, 50
    _, block, mass = law
    new, old = np.random.default_rng(5), np.random.default_rng(5)
    assert np.array_equal(snapshots(new, count, sites, block, chunk_rows), original_snapshots(old, count, sites, block))
    assert np.array_equal(draw_competitors(new, count, sites, block, mass, chunk_rows),
                          original_draw_competitors(old, count, sites, block, mass))
    law_cw = plus_count_law(sites)
    assert np.array_equal(curie_weiss_snapshots(new, count, sites, law_cw, chunk_rows),
                          original_curie_weiss_snapshots(old, count, sites, law_cw))
    assert new.random() == old.random()


def test_default_chunks_split_large_codebooks():
    assert len(row_chunks(100_000, 512)) > 1
    assert row_chunks(5, 512) == [slice(0, 5)]


@pytest.mark.parametrize("degree", [1, 3, 5, 7])
def test_flip_polynomials_expand_the_flip(degree):
    q = np.arange(-30, 31, dtype=np.int64)
    odd, even = flip_polynomials(q, degree)
    for x in (1, -1):
        assert np.array_equal(q**degree - (q - 2 * x) ** degree, odd * x - even)
    assert flip_polynomials(7, degree) == tuple(int(v) for v in flip_polynomials(np.int64(7), degree))


def test_flip_polynomials_cubic_case():
    q = np.arange(-30, 31, dtype=np.int64)
    odd, even = flip_polynomials(q, 3)
    assert np.array_equal(odd, 6 * q**2 + 8)
    assert np.array_equal(even, 12 * q)


@pytest.mark.parametrize("degree", [1, 3, 5])
@pytest.mark.parametrize("law", LAWS)
def test_strict_costs_match_brute_force(degree, law):
    rng = np.random.default_rng([degree, *law[:2]])
    sites, loads = 24, [2, 7, 7, 20, 41]
    for _ in range(10):
        target, competitors, signs = random_codebook(rng, sites, loads[-1] - 1, law)
        fields = fields_by_load(competitors * target, signs, loads, degree=degree)
        for load, cost in zip(loads, fields):
            expected = brute_flip_costs(target, stored(target, competitors, signs, load - 1), degree)
            assert np.array_equal(cost, expected)


@pytest.mark.parametrize("degree", [1, 3, 5])
@pytest.mark.parametrize("flipped", [0, 1, 6, 11])
def test_cue_fields_match_brute_force(degree, flipped):
    rng = np.random.default_rng([degree, flipped])
    sites, loads = 24, [2, 9, 30]
    for law in LAWS:
        target, competitors, signs = random_codebook(rng, sites, loads[-1] - 1, law)
        eps = np.ones(sites, dtype=np.int64)
        eps[rng.choice(sites, size=flipped, replace=False)] = -1
        fields = fields_by_load(competitors * target, signs, loads, cue=eps, degree=degree)
        for load, field in zip(loads, fields):
            book = stored(target, competitors, signs, load - 1)
            assert np.array_equal(field, brute_update_fields(target, target * eps, book, degree))


def test_overflow_is_refused_not_wrapped():
    # At p = 7 and N = 1024, aligned patterns give terms near 1.4e19 > 2**63.
    sites = 1024
    target = np.ones(sites, dtype=np.int8)
    competitors = np.ones((3, sites), dtype=np.int8)
    with pytest.raises(OverflowError):
        next(fields_by_load(competitors * target, np.ones(3, dtype=np.int64), [4], degree=7))
    # The default experiments stay far from the limit.
    next(fields_by_load(competitors * target, np.ones(3, dtype=np.int64), [4], degree=3))


def test_gaussian_variance_is_site_average_of_squared_terms():
    rng = np.random.default_rng(1)
    sites = 40
    target, competitors, _ = random_codebook(rng, sites, 30, (0, 0, 0.0))
    products = (competitors * target).astype(np.int64)
    q = products.sum(axis=1)
    odd, even = flip_polynomials(q, 3)
    exact = ((odd[:, None] * products - even[:, None]) ** 2).mean(axis=1)
    weight = 6 * q.astype(float) ** 2 + 8
    formula = weight**2 - 24 * q**2 * weight / sites + 144 * q**2
    assert np.allclose(exact, formula, rtol=1e-12, atol=0)
    signal = 6.0 * (sites - 1) ** 2 + 2
    stable = gaussian_stability(q.astype(float), signal, sites, [2, 10, 31])
    assert np.all((0 <= stable) & (stable <= 1)) and np.all(np.diff(stable) <= 0)


# The scripts draw their own codebooks; these tests replay the same random
# draws and check the scripts' counts against the brute-force energy.

def replay(seed, sites, count, law):
    rng = np.random.default_rng(seed)
    return rng, *random_codebook(rng, sites, count, law)


@pytest.mark.parametrize("law", LAWS)
def test_stability_counts_script(law):
    sites, load = 24, 40
    for seed in range(15):
        got = stability_counts(np.random.default_rng(seed), sites, 1, [load], *law)[0]
        _, target, competitors, signs = replay(seed, sites, load - 1, law)
        costs = brute_flip_costs(target, stored(target, competitors, signs, load - 1), 3)
        assert got == (costs.min() > 0)


@pytest.mark.parametrize("law", LAWS)
def test_recovery_counts_script(law):
    sites, load, flipped = 24, 40, 6
    for seed in range(15):
        exact, corrected, wrong = recovery_counts(np.random.default_rng(seed), sites, 1, [load], [0.25], *law)
        rng, target, competitors, signs = replay(seed, sites, load - 1, law)
        eps = np.ones(sites, dtype=np.int64)
        eps[rng.choice(sites, size=flipped, replace=False)] = -1
        correct = brute_update_fields(target, target * eps, stored(target, competitors, signs, load - 1), 3) > 0
        assert wrong[0, 0] == sites - correct.sum()
        assert corrected[0, 0] == (correct & (eps < 0)).sum()
        assert exact[0, 0] == correct.all()


def test_curie_weiss_script():
    sites, loads = 24, [5, 40]
    law = plus_count_law(sites)
    for seed in range(15):
        total, stable = trial_stability(np.random.default_rng(seed), sites, loads, law)
        rng = np.random.default_rng(seed)
        target = curie_weiss_snapshots(rng, 1, sites, law)[0]
        competitors = curie_weiss_snapshots(rng, loads[-1] - 1, sites, law)
        signs = 2 * rng.integers(0, 2, size=loads[-1] - 1, dtype=np.int64) - 1
        assert total == target.sum()
        for load, flag in zip(loads, stable):
            costs = brute_flip_costs(target, stored(target, competitors, signs, load - 1), 3)
            assert flag == (costs.min() > 0)


def test_curie_weiss_plus_count_law():
    sites = 12
    law = plus_count_law(sites)
    k = np.arange(sites + 1)
    weight = np.array([math.comb(sites, j) for j in k]) * np.exp((2 * k - sites) ** 2 / (2 * sites))
    assert np.allclose(law, weight / weight.sum(), rtol=1e-12, atol=0)


def test_parallel_runs_match_serial_runs():
    import simulate_noisy_cue
    import simulate_threshold_reversal
    denominators = np.array([3.0, 10.0, 40.0])
    serial = simulate_threshold_reversal.simulate([32, 40], 2, 9, 2, denominators, jobs=1)
    parallel = simulate_threshold_reversal.simulate([32, 40], 2, 9, 2, denominators, jobs=3)
    for sites in serial:
        assert np.array_equal(np.array(serial[sites][4]), np.array(parallel[sites][4]))
        assert all(np.array_equal(a, b) for a, b in zip(serial[sites][3], parallel[sites][3]))
    serial = simulate_noisy_cue.simulate([32, 40], 2, 9, [0.0, 0.2], denominators, jobs=1)
    parallel = simulate_noisy_cue.simulate([32, 40], 2, 9, [0.0, 0.2], denominators, jobs=3)
    for sites in serial:
        for a, b in zip(serial[sites][3], parallel[sites][3]):
            assert all(np.array_equal(x, y) for x, y in zip(a, b))


@pytest.mark.parametrize("degree", [3, 5, 7])
def test_iid_threshold_is_twice_the_double_factorial(degree):
    assert threshold_constant(0, {0: 1}, degree) == 2 * math.prod(range(2 * degree - 3, 0, -2))


def test_plot_constants_match_the_hand_derived_values():
    assert threshold_constant(1, {1: 1}) == 20
    for order, mass in ((2, 0.25), (4, math.sqrt(7 / 352)), (6, math.sqrt(61 / 8656))):
        assert matched_limit_mass(order) == pytest.approx(mass, rel=1e-15)
        assert threshold_constant(2, {0: 1 - mass, 2: mass}) == pytest.approx(2 * (3 + 352 * mass), rel=1e-14)
    for rho in (0.0, 0.1, 0.2, 0.3):
        a2 = (1 - 2 * rho) ** 2
        a4 = a2 * a2
        expected = 6 / a4, 2 * (3 + 6 * a2 + a4) / a4, 2 * (3 + 24 * a2 + 64 * a4) / a4
        assert asymptotic_thresholds(rho) == pytest.approx(expected, rel=1e-14)


@pytest.mark.parametrize("order", [2, 4, 6])
def test_finite_size_matched_mass_approaches_its_limit(order):
    errors = []
    for sites in (256, 1024, 4096):
        single = math.isqrt(math.isqrt(sites**3))
        large = math.isqrt(math.isqrt(16 * sites**3))
        errors.append(abs(matched_mass(sites, single, large, order) - matched_limit_mass(order)))
    assert errors[0] > errors[1] > errors[2]
