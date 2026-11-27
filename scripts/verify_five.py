"""Reproduce the small-order enumeration for primitive diameter-three graphs.

Run `python3 verify_five.py`. This is a necessary-conditions search over
intersection arrays, so an output row need not be realized by a graph.
It checks the order bound n <= 22 and the strict reciprocal-square-root
inequality from the proof. A distance graph of valency two in a primitive
scheme is a cycle; its adjacency matrix has at most four distinct
eigenvalues, so this case requires n <= 7.

For each surviving array, the script prints the monic rational gcd of
sum(k_i u_i) and sum(u_i), where u_i is the i-th cosine polynomial.
The computation uses only standard-library integer and rational arithmetic.
"""

from fractions import Fraction
from itertools import combinations, zip_longest


def arrays():
    for k in range(2, 18):  # n = 1 + k + k2 + k3 <= 22, and k2,k3 >= 2.
        for b1 in range(1, k):
            for c2 in range(1, b1 + 1):
                k2, remainder = divmod(k * b1, c2)
                if remainder:
                    continue
                for b2 in range(1, min(b1, k - c2) + 1):
                    for c3 in range(c2, k + 1):
                        k3, remainder = divmod(k2 * b2, c3)
                        if remainder:
                            continue
                        sizes = (k, k2, k3)
                        n = 1 + sum(sizes)
                        if min(sizes) < 2 or n > 22 or (2 in sizes and n > 7):
                            continue
                        if (k - b1 - 1, k - b2 - c2, k - c3) == (0, 0, 0):
                            continue  # Bipartite graphs of diameter 3 are imprimitive.
                        # For p,q >= 2, pq-p-q >= 0. Squaring shows that
                        # 1/sqrt(p)+1/sqrt(q)>1 iff (pq-p-q)^2<4pq.
                        if any((p*q - p - q)**2 < 4*p*q
                               for p, q in combinations(sizes, 2)):
                            yield (k, b1, b2), (1, c2, c3), (1,) + sizes


def cosine_polynomials(b, c):
    """Apply b_i u_(i+1) = (x-a_i)u_i - c_i u_(i-1), in ascending powers."""
    k = b[0]
    rows = [[Fraction(1)], [Fraction(0), Fraction(1, k)]]
    for i in (1, 2):
        previous, current = rows[-2:]
        a = k - b[i] - c[i - 1]
        columns = zip_longest([0] + current, current, previous, fillvalue=0)
        rows.append([(s - a*t - c[i - 1]*v) / b[i] for s, t, v in columns])
    return rows


def monic_gcd(f, g):
    while g:
        rem = f.copy()
        while len(rem) >= len(g):
            offset = len(rem) - len(g)
            factor = rem[-1] / g[-1]
            for i, coefficient in enumerate(g):
                rem[offset + i] -= factor * coefficient
            while rem and rem[-1] == 0:
                rem.pop()
        f, g = g, rem
    return [x / f[-1] for x in f]


def main():
    count = 0
    for b, c, sizes in arrays():
        rows = cosine_polynomials(b, c)
        coefficients = list(zip_longest(*rows, fillvalue=0))
        f = [sum(k*u for k, u in zip(sizes, column)) for column in coefficients]
        g = [sum(column) for column in coefficients]
        divisor = monic_gcd(f, g)
        if divisor != [1]:
            raise AssertionError((b, c, divisor))
        print(f"{b}; {c}   n={sum(sizes):2}   gcd=1")
        count += 1
    if count != 5:
        raise AssertionError(f"Expected five arrays; found {count}")


if __name__ == "__main__":
    main()
