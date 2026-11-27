"""Exact polynomial-GCD sweep over classical-parameter DRG intersection arrays."""

from fractions import Fraction
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly_gcd_test import check_intersection_array  # noqa: E402
from test_sporadic import is_primitive_ia  # noqa: E402


def gauss_binom(m, q):
    """Return the Gaussian integer [m]_q."""
    if q == 1:
        return Fraction(m)
    return (1 - q**m) / (1 - q)


def test_classical_parameters():
    """Sweep classical-parameter arrays (d, b, alpha, beta) for 3 <= d <= 7."""
    tested = 0
    prim_hits = []
    imprim_hits = []
    for d in range(3, 8):
        for b_val in [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 7, 8, 9]:
            if b_val == -1 and d >= 3:
                continue
            b_frac = Fraction(b_val)
            g2 = gauss_binom(2, b_frac)
            if g2 == 0:
                continue
            for c2 in range(1, 60):
                alpha = Fraction(c2) / g2 - 1
                c = []
                ok_c = True
                for i in range(1, d + 1):
                    ci = gauss_binom(i, b_frac) * (1 + alpha * gauss_binom(i - 1, b_frac))
                    if ci.denominator != 1 or ci < 1 or (c and ci < c[-1]):
                        ok_c = False
                        break
                    c.append(int(ci))
                if not ok_c:
                    continue
                gd = gauss_binom(d, b_frac)
                if gd == 0:
                    continue
                for k in range(max(3, c[-1]), 300):
                    beta = Fraction(k) / gd
                    b_arr = []
                    ok_b = True
                    for i in range(d):
                        bi = (gd - gauss_binom(i, b_frac)) * (beta - alpha * gauss_binom(i, b_frac))
                        if bi.denominator != 1 or bi < 1 or (b_arr and bi > b_arr[-1]):
                            ok_b = False
                            break
                        if i > 0 and bi + c[i - 1] > k:
                            ok_b = False
                            break
                        b_arr.append(int(bi))
                    if not ok_b:
                        continue
                    res = check_intersection_array(
                        b_arr, c, f"Classical(d={d},b={b_val},a={alpha},beta={beta})"
                    )
                    if res is None:
                        continue
                    tested += 1
                    prim = is_primitive_ia(b_arr, c)
                    if res["has_zero_eig"]:
                        if prim:
                            prim_hits.append(res)
                        else:
                            imprim_hits.append(res)
    print(
        f"Tested {tested} classical-parameter integer arrays; "
        f"prim_hits={len(prim_hits)}, imprim_hits={len(imprim_hits)}"
    )
    for h in prim_hits[:10]:
        print("PRIM HIT:", h)
    for h in imprim_hits[:5]:
        print("IMPRIM HIT:", h)


if __name__ == "__main__":
    test_classical_parameters()
