"""Shared samplers, overlap moments and the exact one-spin flip kernel.

The energy is E(s) = -sum_mu (s . u^mu)^p with p odd. Flipping site i
changes every overlap q = s . u^mu by -2x, where x = s_i u^mu_i = +-1, and

    q^p - (q - 2x)^p = odd_p(q) x - even_p(q),

with odd_p collecting the odd terms of the binomial expansion and even_p
the even ones. For p = 3, odd_3(q) = 6q^2 + 8 and even_3(q) = 12q. All
flip costs are computed exactly in int64.

The experiment scripts import from this module only; none of them imports
another script.
"""

from concurrent.futures import ProcessPoolExecutor
import math
from fractions import Fraction
from statistics import NormalDist

import numpy as np


CHUNK_ENTRIES = 1 << 22


def add_jobs_argument(parser):
    parser.add_argument("--jobs", type=int, default=1,
                        help="worker processes (default 1); each holds one codebook in memory")


def run_jobs(function, tasks, jobs=1):
    """Return [function(*task) for task in tasks], spread over up to jobs processes.

    Every task seeds its own generator, so the results do not depend on jobs.
    """
    if jobs <= 1 or len(tasks) <= 1:
        return [function(*task) for task in tasks]
    with ProcessPoolExecutor(max_workers=min(jobs, len(tasks))) as pool:
        return list(pool.map(function, *zip(*tasks)))


def row_chunks(count, sites, chunk_rows=None):
    """Consecutive row slices of at most chunk_rows rows (default: about CHUNK_ENTRIES entries).

    Drawing rng.random row chunk by row chunk consumes the same stream as
    one call for all rows, so chunking changes memory use, not results.
    """
    step = chunk_rows or max(1, CHUNK_ENTRIES // max(sites, 1))
    return [slice(start, min(start + step, count)) for start in range(0, count, step)]


def set_blocks(rng, spins, rows, block_size, chunk_rows=None):
    """Set block_size uniformly placed sites to +1 in each of the given rows."""
    for chunk in row_chunks(len(rows), spins.shape[1], chunk_rows):
        spots = rng.random((chunk.stop - chunk.start, spins.shape[1])).argpartition(block_size - 1, axis=1)
        spins[rows[chunk, None], spots[:, :block_size]] = 1


def snapshots(rng, count, sites, block_size, chunk_rows=None):
    """Fair +-1 patterns, each with block_size uniformly placed sites set to +1."""
    spins = rng.integers(0, 2, size=(count, sites), dtype=np.int8)
    spins *= 2
    spins -= 1
    if block_size:
        set_blocks(rng, spins, np.arange(count), block_size, chunk_rows)
    return spins


def draw_competitors(rng, count, sites, block_size, block_mass, chunk_rows=None):
    """Fair patterns, a block_mass fraction of which carry a +1 block of block_size sites."""
    if block_mass == 1.0:
        return snapshots(rng, count, sites, block_size, chunk_rows)
    spins = snapshots(rng, count, sites, 0)
    if block_mass:
        rows = np.flatnonzero(rng.random(count) < block_mass)
        if rows.size:
            set_blocks(rng, spins, rows, block_size, chunk_rows)
    return spins


def overlap_moment(sites, block_size, order):
    """Return an exact even moment of the unnormalized overlap of two block patterns."""
    total = 0
    for shared in range(max(0, 2 * block_size - sites), block_size + 1):
        free = sites - shared
        fair_moments = (1, free, 3 * free**2 - 2 * free, 15 * free**3 - 30 * free**2 + 16 * free)
        moment = sum(math.comb(order, 2*r) * shared**(order-2*r) * fair_moments[r]
                     for r in range(order//2 + 1))
        total += math.comb(block_size, shared) * math.comb(sites - block_size, block_size - shared) * moment
    return Fraction(total, math.comb(sites, block_size))


def matched_mass(sites, single_size, large_size, order):
    """Large-block weight of the mixture whose overlap moment of this order matches the single block."""
    fair = overlap_moment(sites, 0, order)
    single = overlap_moment(sites, single_size, order)
    large = overlap_moment(sites, large_size, order)
    return math.sqrt((single - fair) / (large - fair))


def gaussian_moment(k):
    """E[G^k] for a standard normal G."""
    return 0 if k % 2 else math.prod(range(k - 1, 0, -2))


def shifted_moment(shift, k):
    """E[(shift + G)^k] for a standard normal G."""
    return sum(math.comb(k, j) * shift ** (k - j) * gaussian_moment(j) for j in range(k + 1))


def threshold_constant(target, competitor_law, degree=3, scale=1):
    """Limiting c = N^(p-1) / (P log N) below which a target of this block amplitude fails.

    competitor_law maps competitor block amplitudes to probabilities. The
    value is 2 E[(scale target B + G)^(2(p-1))] / scale^(2(p-1)), the
    paper's 2 C_p(target) when scale = 1; a cue with a fraction rho of its
    sites flipped has scale = 1 - 2 rho.
    """
    k = 2 * (degree - 1)
    return 2 * sum(weight * shifted_moment(scale * target * b, k) for b, weight in competitor_law.items()) / scale**k


def matched_limit_mass(order, large=2):
    """Limiting weight m of the mixture {0: 1 - m, large: m} that matches the single block's moment.

    The matched quantity is E[(zB + G)^order] for independent amplitudes z
    and B drawn from the same law, which is sum_i C(order, i) E[B^i]^2
    E[G^(order-i)]; the single block has E[B^i] = 1 and the mixture
    E[B^i] = m large^i for i >= 1.
    """
    single = sum(math.comb(order, i) * gaussian_moment(order - i) for i in range(1, order + 1))
    mixture = sum(math.comb(order, i) * large ** (2 * i) * gaussian_moment(order - i) for i in range(1, order + 1))
    return math.sqrt(single / mixture)


def wilson(counts, trials, confidence):
    """Rate with lower and upper Wilson score bounds, stacked as three rows."""
    z = NormalDist().inv_cdf((1 + confidence) / 2)
    rate = counts / trials
    center = (rate + z**2 / (2 * trials)) / (1 + z**2 / trials)
    radius = z * np.sqrt(rate * (1 - rate) / trials + z**2 / (4 * trials**2)) / (1 + z**2 / trials)
    return np.stack((rate, np.maximum(0, center - radius), np.minimum(1, center + radius)))


def flip_polynomials(q, degree=3):
    """Return (odd, even) with q**degree - (q - 2*x)**degree == odd*x - even for x = +-1.

    q may be a Python int or an integer NumPy array.
    """
    if degree < 1 or degree % 2 == 0:
        raise ValueError("degree must be odd and positive")
    odd = even = q * 0
    for k in range(1, degree + 1):
        term = math.comb(degree, k) * 2**k * q**(degree - k)
        if k % 2:
            odd = odd + term
        else:
            even = even + term
    return odd, even


def check_int64_range(overlaps, target_overlap, degree):
    """Raise OverflowError unless every field and partial sum fits in int64.

    Bounds |field| by the target's terms plus the sum of |odd| and |even|
    over all competitors, evaluated in floating point so that the bound
    itself cannot wrap; 2**62 leaves room for its rounding.
    """
    odd, even = flip_polynomials(np.abs(overlaps).astype(float), degree)
    target_odd, target_even = flip_polynomials(abs(target_overlap), degree)
    bound = float(target_odd + target_even) + odd.sum() + even.sum()
    if bound >= 2.0**62:
        raise OverflowError(f"flip fields may exceed int64 (bound {bound:.3g}) for degree {degree}")


def fields_by_load(products, signs, loads, cue=None, degree=3):
    """Yield the exact per-site fields of a target after each load in turn.

    products[j, i] = t_i u^j_i for the target t and the unsigned competitor
    u^j, and signs[j] = +-1 is the global sign that competitor is stored
    with. cue holds eps_i = t_i s_i for the current state s; it defaults to
    s = t. For each P in loads (non-decreasing, each at least 2), after
    adding the first P - 1 competitors, the yielded array holds

        t_i (E(s with s_i = -1) - E(s with s_i = +1))

    at site i, so a positive entry means a one-site update sends s_i to t_i.
    With the default cue this is the strict cost E(t with i flipped) - E(t),
    and t is a strict fixed point exactly when its minimum is positive. The
    same array is updated in place and yielded at every load. Raises
    OverflowError if any partial sum could leave the int64 range.
    """
    sites = products.shape[1]
    if cue is None:
        eps = 1
        target_overlap = sites
        overlaps = products.sum(axis=1, dtype=np.int64)
    else:
        eps = cue
        target_overlap = int(cue.sum())
        overlaps = np.einsum("ji,i->j", products, cue, dtype=np.int64)
    check_int64_range(overlaps, target_overlap, degree)
    odd, even = flip_polynomials(overlaps, degree)
    weights = signs * odd
    offsets = signs * even
    target_odd, target_even = flip_polynomials(target_overlap, degree)
    field = np.full(sites, target_odd, dtype=np.int64) - target_even * eps
    start = 0
    for load in loads:
        stop = load - 1
        window = slice(start, stop)
        field += np.einsum("j,ji->i", weights[window], products[window], dtype=np.int64)
        field -= eps * offsets[window].sum()
        yield field
        start = stop


def gaussian_stability(overlaps, signal, sites, loads):
    """Independent-Gaussian-site stability for one trial at p = 3.

    overlaps (floats) are the competitors' overlaps with the state, in the
    order they are stored, and signal is the target's own field. Each site
    is treated as an independent Gaussian whose variance is the exact site
    average of the squared integer competitor terms,
        (6q^2+8)^2 - 24 q^2 (6q^2+8)/N + 144 q^2,
    summed over the first P - 1 competitors. Returns the probability that
    all N sites are positive, for each P in loads.
    """
    weight = 6 * overlaps**2 + 8
    cumulative = np.cumsum(weight**2 - 24 * overlaps**2 * weight / sites + 144 * overlaps**2)
    stable = np.zeros(len(loads))
    for index, load in enumerate(loads):
        deviation = math.sqrt(cumulative[load - 2]) / signal
        stable[index] = NormalDist().cdf(1 / deviation) ** sites
    return stable
