"""Exact PMF by slicing at critical force. 'python exact.py pmf.json' checks a submitted table."""

import json, sys
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path


@lru_cache(None)
def integral(n, q, z):
    # c**(n-1-z) * (1-c/(q+1))**z
    return sum(
        (-1) ** i
        * comb(z, i)
        * F((q + 1) ** (n - z + i) - q ** (n - z + i), (q + 1) ** i * (n - z + i))
        for i in range(z + 1)
    )


def table(n):
    pmf = [F(0) for j in range(n + 1)]
    f = [0] * (n + 2)
    f[n + 1] = n

    def visit(j, fac, mark):
        if j == 0:
            k, t = n, 0
            while k:
                k = f[k]
                t += 1
            pmf[t] += fac * mark * integral(n, 0, 0)
            return
        a = j * (j + 1) if j < n else n
        # slab q=j with first j evaluations zero, all unassigned labels above c/(j+1)
        z = f[j + 1]
        if j < n and mark:
            f[1 : j + 1] = [0] * j
            k, t = n, 0
            while k:
                k = f[k]
                t += 1
            pmf[t] += fac * mark * integral(n, j, z) / factorial(z)
        for v in range(min(j - 1, z) + 1):
            d = z - v
            f[j] = v
            visit(
                j - 1,
                fac / (a**d * factorial(d)),
                mark + (d * (a // j) if v == j - 1 else 0),
            )

    visit(n, F(factorial(n)), 0)
    assert sum(pmf) == 1 and min(pmf) >= 0
    return [str(x) for x in pmf[1:]]


def verify(data, expected):
    if data != expected:
        raise ValueError("wrong or incomplete canonical table")


if __name__ == "__main__":
    result = {str(n): table(n) for n in range(1, 11)}
    if len(sys.argv) == 2:
        verify(json.loads(Path(sys.argv[1]).read_text()), result)
        print("PMFs match for n = 1,...,10")
        for n, row in result.items():
            print(
                n,
                "mean",
                sum(i * F(p) for i, p in enumerate(row, 1)),
                "maximum-time probability",
                row[-1],
            )
        for bad in [
            dict(result, **{"2": ["1", "0"]}),
            dict(result, **{"1": ["0"]}),
            {},
            dict(result, **{"3": result["3"][::-1]}),
        ]:
            try:
                verify(bad, result)
            except ValueError:
                continue
            raise AssertionError("bad table accepted")
        print("rejected all four corrupt tables")
    else:
        print(json.dumps(result, indent=2))
