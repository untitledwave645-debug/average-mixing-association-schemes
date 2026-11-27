"""Exact verification of paper examples: Remark 6, Theorem 2 (q=27), and Proposition 7.

Uses only the Python standard library (exact integer and rational arithmetic).
Run: `python3 scripts/verify_paper_examples.py`
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import math


def verify_remark6():
    """Verify the moment-sharpness inequality in Remark 6 for 2 <= a <= 500."""
    for a in range(2, 501):
        lhs = Fraction((2 * a - 1) ** 3, 9 * a**3)
        mid = Fraction(1, a) + 2 * Fraction(a - 1, a) ** 3
        rhs = 1 + Fraction(a - 1, a) ** 3
        assert lhs < mid < rhs, (a, lhs, mid, rhs)
    print("[OK] Remark 6 inequality verified for integers a = 2..500")


def verify_odd_moments():
    """Verify the exact odd-moment formula for q in {3, 5, 7, 9}."""
    for q in (3, 5, 7, 9):
        even_words = [v for v in product((0, 1), repeat=q) if sum(v) % 2 == 0]
        for h in range(1, q + 1, 2):
            total = sum(Fraction(sum(1 if bit == 0 else -1 for bit in v), q) ** h for v in even_words)
            expected = Fraction(0) if h < q else Fraction(2 ** (q - 1) * math.factorial(q), q**q)
            assert total == expected, (q, h, total, expected)
    print("[OK] Higher odd-moment formula verified exactly for q = 3, 5, 7, 9")


def verify_q27_affine_scheme():
    """Verify Theorem 2 computations on F_27 = F_3[t]/(t^3 - t - 1)."""
    def mul27(a, b):
        r = [0] * 5
        for i in range(3):
            for j in range(3):
                r[i + j] = (r[i + j] + a[i] * b[j]) % 3
        r[1] = (r[1] + r[3]) % 3
        r[0] = (r[0] + r[3]) % 3
        r[2] = (r[2] + r[4]) % 3
        r[1] = (r[1] + r[4]) % 3
        return (r[0], r[1], r[2])

    def add27(a, b):
        return tuple((x + y) % 3 for x, y in zip(a, b))

    elems = list(product((0, 1, 2), repeat=3))
    idx = {e: i for i, e in enumerate(elems)}
    nonzero = [e for e in elems if e != (0, 0, 0)]
    squares = sorted(set(mul27(e, e) for e in nonzero))
    assert len(squares) == 13
    assert (2, 0, 0) not in squares

    group = []
    for a in squares:
        for b in elems:
            perm = tuple(idx[add27(mul27(a, e), b)] for e in elems)
            group.append(perm)
    assert len(group) == 351

    cycle_counts = Counter()
    burnside_sum = 0
    for perm in group:
        seen = [False] * 27
        lengths = []
        avoid_zero_odd = False
        for i in range(27):
            if not seen[i]:
                cyc = []
                cur = i
                while not seen[cur]:
                    seen[cur] = True
                    cyc.append(cur)
                    cur = perm[cur]
                lengths.append(len(cyc))
                if 0 not in cyc and len(cyc) % 2 == 1:
                    avoid_zero_odd = True
        assert avoid_zero_odd
        lengths.sort()
        cycle_counts[tuple(lengths)] += 1
        burnside_sum += 1 << (len(lengths) - 1)

    assert cycle_counts[(1,) * 27] == 1
    assert cycle_counts[(3,) * 9] == 26
    assert cycle_counts[(1, 13, 13)] == 324
    assert burnside_sum // 351 == 191216

    # Check F_2-span of weight-2 orbit equals all 26 dimensions of V
    v0 = 1 | 2
    orbit = set()
    for perm in group:
        w = 0
        for i in range(27):
            if (v0 >> i) & 1:
                w |= 1 << perm[i]
        orbit.add(w)
    basis = []
    for w in orbit:
        x = w
        for b in basis:
            x = min(x, x ^ b)
        if x:
            basis.append(x)
            basis.sort(reverse=True)
    assert len(basis) == 26
    print("[OK] Theorem 2 (q=27): 351-element group, 191216 orbits, dim(V)=26, delta_0 in ker S")


def verify_johnson_schur_square(N, k):
    """Exact rational verification that E_k o E_k has full rank for J(N, k)."""
    verts = list(combinations(range(N), k))
    n = len(verts)
    km1 = list(combinations(range(N), k - 1))
    m = len(km1)
    W = [[Fraction(1) if set(s).issubset(t) else Fraction(0) for t in verts] for s in km1]
    M = [[sum(W[i][c] * W[j][c] for c in range(n)) for j in range(m)] for i in range(m)]

    aug = [M[i] + [Fraction(1 if i == j else 0) for j in range(m)] for i in range(m)]
    for col in range(m):
        piv = next(r for r in range(col, m) if aug[r][col] != 0)
        aug[col], aug[piv] = aug[piv], aug[col]
        f = aug[col][col]
        aug[col] = [x / f for x in aug[col]]
        for r in range(m):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * m)]
    Minv = [row[m:] for row in aug]

    MW = [[sum(Minv[i][j] * W[j][c] for j in range(m)) for c in range(n)] for i in range(m)]
    E = [
        [Fraction(1 if r == c else 0) - sum(W[j][r] * MW[j][c] for j in range(m)) for c in range(n)]
        for r in range(n)
    ]
    assert E[0][0] == Fraction(N - 2 * k + 1, N - k + 1)

    mat = [[E[r][c] * E[r][c] for c in range(n)] for r in range(n)]
    rk = 0
    for col in range(n):
        piv = next((r for r in range(rk, n) if mat[r][col] != 0), None)
        if piv is None:
            continue
        mat[rk], mat[piv] = mat[piv], mat[rk]
        f = mat[rk][col]
        mat[rk] = [x / f for x in mat[rk]]
        for r in range(rk + 1, n):
            if mat[r][col] != 0:
                fac = mat[r][col]
                mat[r] = [mat[r][c] - fac * mat[rk][c] for c in range(n)]
        rk += 1
    assert rk == n
    print(f"[OK] Proposition 7: J({N},{k}) E_k o E_k has full rank {rk}/{n} (E_TT = {E[0][0]})")


def main():
    verify_remark6()
    verify_odd_moments()
    verify_q27_affine_scheme()
    for N, k in ((5, 2), (6, 2), (7, 3)):
        verify_johnson_schur_square(N, k)


if __name__ == "__main__":
    main()
