"""Exact polynomial-GCD check on sporadic and classical DRG intersection arrays."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly_gcd_test import check_intersection_array  # noqa: E402


def is_primitive_ia(b, c):
    """Check standard primitivity conditions (non-bipartite, non-antipodal, k >= 3)."""
    d = len(b)
    k = b[0]
    if k <= 2:
        return False
    bipartite = (c[d - 1] == k) and all(b[i] + c[i - 1] == k for i in range(1, d))
    if bipartite:
        return False
    antipodal = all(b[i] == c[d - i - 1] for i in range(d) if i != d // 2)
    if antipodal:
        return False
    return True


CANDIDATES = [
    ("Truncated binary Golay coset (d=3, n=2048)", [22, 21, 20], [1, 2, 6]),
    ("Binary Golay coset (d=3, n=2048)", [23, 22, 21], [1, 2, 3]),
    ("Extended ternary Golay coset (d=3, n=729)", [24, 22, 20], [1, 2, 12]),
    ("Ternary Golay coset (d=3, n=729)", [22, 20, 18], [1, 2, 9]),
    ("Truncated ternary Golay (d=2, n=243)", [22, 20], [1, 2]),
    ("Large Witt graph M24 (d=3, n=759)", [30, 28, 24], [1, 3, 15]),
    ("Witt graph M23 (d=3, n=506)", [15, 14, 12], [1, 1, 9]),
    ("Dual Witt M23 (d=2, n=253)", [42, 20], [1, 21]),
    ("Coxeter graph (d=4, n=28)", [3, 2, 2, 1], [1, 1, 1, 2]),
    ("Biggs-Smith graph (d=7, n=102)", [3, 2, 2, 2, 1, 1, 1], [1, 1, 1, 1, 1, 1, 3]),
    ("Perkel graph (d=3, n=57)", [6, 5, 2], [1, 1, 3]),
    ("Sylvester graph (d=3, n=36)", [5, 4, 2], [1, 1, 4]),
    ("Hall-Janko / Livingstone (d=3, n=266)", [11, 10, 6], [1, 1, 5]),
    ("Livingstone variant (d=3)", [11, 10, 4], [1, 1, 5]),
    ("Patterson / Suz (d=4, n=22880)", [280, 243, 144, 10], [1, 8, 90, 280]),
    ("Doro / J2 (d=3, n=315)", [10, 8, 8], [1, 1, 4]),
    ("Near octagon HJ (d=4, n=315)", [10, 8, 8, 2], [1, 1, 4, 5]),
    ("Twisted Grassmann (d=3)", [14, 12, 8], [1, 3, 7]),
    ("Soicher1 (d=4, n=416)", [56, 45, 16, 1], [1, 8, 45, 56]),
    ("Kasami (d=3)", [15, 14, 12], [1, 2, 8]),
    ("Brouwer-Haemers / Hemisystem (d=3)", [30, 28, 24], [1, 3, 15]),
]


def main():
    for name, b, c in CANDIDATES:
        res = check_intersection_array(b, c, name)
        if res is not None:
            prim = is_primitive_ia(b, c)
            print(f"{name}: n={res['n']}, prim={prim}, zero_eig={res['has_zero_eig']}, gcd={res['gcd']}")


if __name__ == "__main__":
    main()
