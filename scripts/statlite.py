#!/usr/bin/env python3
"""
Small dependency-free statistics used by the evaluation scripts.

scipy is not a dependency of this project (see scripts/mmcif.py for the same
reasoning), and everything needed here is a few dozen lines: ranks with tie
correction, Spearman, the exact Wilcoxon signed-rank test, AUROC with its
Mann-Whitney U, and a permutation test.

Exact rather than asymptotic p-values throughout, because every test in this
project runs on 6 to 12 constructs per TF or 10 TFs, where the normal
approximation is not appropriate. Where n is too large for enumeration the
function says so rather than silently switching method.
"""
from itertools import product
import math


def rankdata(xs):
    """Ranks, 1-based, ties averaged."""
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    ranks = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    sxx = sum((a - mx) ** 2 for a in xs)
    syy = sum((b - my) ** 2 for b in ys)
    if sxx <= 0 or syy <= 0:
        return None
    return sxy / math.sqrt(sxx * syy)


def spearman(xs, ys):
    """Spearman rho, or None if undefined (n < 3 or a constant input)."""
    pairs = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]
    if len(pairs) < 3:
        return None
    xr = rankdata([p[0] for p in pairs])
    yr = rankdata([p[1] for p in pairs])
    return pearson(xr, yr)


def spearman_perm_p(xs, ys, n_perm=20000, seed=0):
    """Two-sided permutation p for Spearman rho.

    Enumerates all permutations when n! is small enough to be exact, and
    samples otherwise. Returns (rho, p, exact).
    """
    import random
    from itertools import permutations
    pairs = [(x, y) for x, y in zip(xs, ys) if x is not None and y is not None]
    if len(pairs) < 3:
        return None, None, False
    xs2 = [p[0] for p in pairs]
    ys2 = [p[1] for p in pairs]
    rho = spearman(xs2, ys2)
    if rho is None:
        return None, None, False
    n = len(xs2)
    hit = tot = 0
    if math.factorial(n) <= 40320:                    # n <= 8: exact
        for perm in permutations(ys2):
            r = spearman(xs2, list(perm))
            if r is not None and abs(r) >= abs(rho) - 1e-12:
                hit += 1
            tot += 1
        return rho, hit / tot, True
    rng = random.Random(seed)
    sh = list(ys2)
    for _ in range(n_perm):
        rng.shuffle(sh)
        r = spearman(xs2, sh)
        if r is not None and abs(r) >= abs(rho) - 1e-12:
            hit += 1
        tot += 1
    return rho, (hit + 1) / (tot + 1), False


def wilcoxon_signed_rank(deltas, zero_method="wilcox"):
    """Exact two-sided Wilcoxon signed-rank test.

    Returns (W, p, n_used). Zero differences are dropped (the 'wilcox'
    convention). Exact by enumerating all 2^n sign assignments, which is
    fine to n = 20 and raises beyond it rather than approximating.
    """
    d = [x for x in deltas if x is not None and x != 0] if zero_method == "wilcox" \
        else [x for x in deltas if x is not None]
    n = len(d)
    if n == 0:
        return None, None, 0
    if n > 20:
        raise ValueError(f"n={n} too large for the exact test implemented here")
    ranks = rankdata([abs(x) for x in d])
    w_plus = sum(r for x, r in zip(d, ranks) if x > 0)
    w_minus = sum(r for x, r in zip(d, ranks) if x < 0)
    stat = min(w_plus, w_minus)
    count = 0
    for signs in product((0, 1), repeat=n):
        wp = sum(r for s, r in zip(signs, ranks) if s)
        if min(wp, sum(ranks) - wp) <= stat + 1e-12:
            count += 1
    return stat, min(1.0, count / 2 ** n), n


def auroc(pos, neg):
    """AUROC via Mann-Whitney U, ties counted as half. Returns (auc, u, n_pos, n_neg)."""
    if not pos or not neg:
        return None, None, len(pos), len(neg)
    u = 0.0
    for a in pos:
        for b in neg:
            u += 1.0 if a > b else (0.5 if a == b else 0.0)
    return u / (len(pos) * len(neg)), u, len(pos), len(neg)


def auroc_perm_p(pos, neg, n_perm=20000, seed=0):
    """Two-sided permutation p that AUROC differs from 0.5."""
    import random
    a, _, np_, nn = auroc(pos, neg)
    if a is None:
        return None, None
    pool = list(pos) + list(neg)
    rng = random.Random(seed)
    hit = 0
    for _ in range(n_perm):
        rng.shuffle(pool)
        b, _, _, _ = auroc(pool[:np_], pool[np_:])
        if abs(b - 0.5) >= abs(a - 0.5) - 1e-12:
            hit += 1
    return a, (hit + 1) / (n_perm + 1)


def mean(xs):
    xs = [x for x in xs if x is not None]
    return sum(xs) / len(xs) if xs else None


def sd(xs):
    """Sample standard deviation (n-1)."""
    xs = [x for x in xs if x is not None]
    if len(xs) < 2:
        return None
    m = sum(xs) / len(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def median(xs):
    xs = sorted(x for x in xs if x is not None)
    if not xs:
        return None
    n = len(xs)
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2.0


def iqr(xs):
    xs = sorted(x for x in xs if x is not None)
    if len(xs) < 4:
        return None

    def q(p):
        k = (len(xs) - 1) * p
        lo, hi = math.floor(k), math.ceil(k)
        return xs[lo] if lo == hi else xs[lo] * (hi - k) + xs[hi] * (k - lo)
    return q(0.75) - q(0.25)


def fisher_z_mean(rhos):
    """Average correlations on the Fisher z scale, which is the defensible way
    to combine per-TF rho values. Returns (mean_rho, n)."""
    vs = [r for r in rhos if r is not None and abs(r) < 1.0]
    edge = [r for r in rhos if r is not None and abs(r) >= 1.0]
    # |rho| == 1 has infinite z; clamp just inside the boundary instead of
    # dropping the TF, and note it by counting it in n.
    zs = [math.atanh(r) for r in vs] + [math.atanh(math.copysign(0.999, r)) for r in edge]
    if not zs:
        return None, 0
    return math.tanh(sum(zs) / len(zs)), len(zs)
