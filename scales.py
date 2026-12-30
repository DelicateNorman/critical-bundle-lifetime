"""Finite-size diagnostics. Strict and weak survivor counts use integer products."""

import numpy as np

rng = np.random.default_rng(29012006)
for r, N in [(4, 65536), (8, 16384), (16, 8192), (32, 2048), (64, 512)]:
    n = r**3
    data = []
    for _ in range(N // 64):
        a = np.sort(rng.integers(1, 2**43, (64, n), dtype=np.int64), axis=1)
        prod = a * np.arange(n, 0, -1)
        cap = prod.max(axis=1)
        for v, c in zip(a, cap):
            k = n
            before = None
            t = 0
            while k:
                # searchsorted(right) counts all fibers at or below floor(c/k).
                if v[n - k] * k == c and before is None:
                    before = t
                k = n - int(np.searchsorted(v, c // k, side="right"))
                t += 1
            assert before is not None
            data.append((before / r, t / r))
    values = np.array(data)
    print(
        "n",
        n,
        "draws",
        N,
        "means",
        *(round(float(x), 4) for x in values.mean(axis=0)),
        "standard errors",
        *(round(float(x), 4) for x in values.std(axis=0, ddof=1) / N**0.5),
    )
