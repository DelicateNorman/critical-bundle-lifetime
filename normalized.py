"""Independent exact check. Condition on the maximum threshold scaled to one."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod
import sys, json


@lru_cache
def weight(n, q, z):
    # c=q+1-w; density c^(n-z-1) (w/(q+1))^(z-1)
    a = n - z - 1
    return sum(
        Q((-1) ** i * comb(a, i), z + i) * Q(q + 1) ** (a - i - z + 1)
        for i in range(a + 1)
    )


def table(n):
    if n == 1:
        return ["1"]
    total = [Q(0)] * n
    a = [j * (j + 1) if j < n else n for j in range(n + 1)]

    def add(f, p):
        k = n
        t = 0
        while k > 0:
            t += 1
            k = f[k]
        total[t - 1] += p

    for q in range(1, n):
        J = range(q + 1, n + 1)

        def visit(f):
            j = len(f)
            if j <= n:
                for r in range(max(1, f[-1]), j):
                    visit(f + [r])
                return
            f = f + [n]
            d = [i - j for i, j in zip(f[1:], f)]
            z = f[q + 1]
            base = Q(
                factorial(n - 1),
                factorial(z - 1) * prod(factorial(d[j]) * a[j] ** d[j] for j in J),
            )
            if q == 1:
                add(f, base)  # atom at c=1, maximizing rank one
            marks = sum(d[j] * a[j] // j for j in J if f[j] == j - 1)
            add(f, base * marks * weight(n, q, z))

        visit([0] * (q + 1))
    assert sum(total) == 1
    return list(map(str, total))


if __name__ == "__main__":
    source = json.load(open(sys.argv[1]))
    for n in range(1, 11):
        t = table(n)
        assert t == source[str(n)]
        print(n, "normalized PMF matched", t[-1])
