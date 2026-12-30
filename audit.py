"""Cross-check the dynamics directly with integers. Test a separate endpoint formula and n=2,...,10 frequencies."""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial, sqrt
from pathlib import Path
import json
import numpy as np


def failures(u):
    # Raise the total force only in stable states, until the final avalanche.
    active = list(u)
    load = 0
    while active:
        if min(active) * len(active) > load:
            load = len(active) * min(active)
        active = [a for a in active if a * len(active) > load]
    v = list(u)
    track = [len(v)]
    while v:
        v = [a for a in v if len(v) * a > load]
        if len(v) == track[-1]:
            raise AssertionError
        track.append(len(v))
    return load, track


def ranked(u):
    v = sorted(u, reverse=True)
    load = max(i * a for i, a in enumerate(v, 1))
    k = len(v)
    track = [k]
    while k:
        lo, hi = 0, k
        while hi - lo > 1:
            i = (lo + hi) // 2
            if v[i - 1] * k > load:
                lo = i
            else:
                hi = i
        k = lo
        track.append(k)
    return load, track


trials = ties = 0
for n in range(1, 10):
    for u in combinations_with_replacement(range(1, 10), n):
        trials += 1
        a = failures(u)
        b = ranked(u)
        assert a == b
        ties += sum(i * x == a[0] for i, x in enumerate(reversed(u), 1)) > 1
print("integer samples", trials, "including multiple maximizers", ties)
assert failures([1, 2]) == (2, [2, 1, 0])
assert sum(x * 2 >= 2 for x in [1, 2]) == 2
pmf = json.loads(Path("pmf.json").read_text())
rng = np.random.default_rng(249081)
N = 200000
for n in range(2, 11):
    extreme = F(n + 1, 2 * factorial(n)) + F(n * (n + 1) - 4, factorial(n)) * (
        F(2 ** (n - 1) - 1, n - 1) - F(2**n - 1, 2 * n)
    )
    assert F(pmf[str(n)][-1]) == extreme
    # Normalize the largest threshold to one. Remaining unsorted entries are uniform.
    u = rng.integers(1, 2**48, (N, n), dtype=np.int64)
    u[:, 0] = 2**48
    c = np.max(np.sort(u) * np.arange(n, 0, -1), axis=1)
    k = np.full(N, n)
    times = np.zeros(N, dtype=int)
    for j in range(n):
        times += k > 0
        k = (u * k[:, None] > c[:, None]).sum(axis=1)
    assert not k.any()
    freq = np.bincount(times, minlength=n + 1)[1:]
    z = 0
    for f, p in zip(freq, map(F, pmf[str(n)])):
        if p == 0 or p == 1:
            assert f == N * p
        else:
            z = max(z, abs(float(f - N * p)) / sqrt(float(N * p * (1 - p))))
    print(n, "max absolute bin residual in binomial std units", round(z, 3))
    assert z < 6
