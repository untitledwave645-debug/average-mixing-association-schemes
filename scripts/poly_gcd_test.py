"""Exact rational polynomial-GCD test for singular average mixing in DRGs."""

from fractions import Fraction


def check_intersection_array(b, c, name=""):
    """Test whether sum_i u_i(theta_s) = 0 for any nonprincipal eigenvalue theta_s.

    The nonprincipal eigenvalues of a distance-regular graph with intersection
    array {b_0, ..., b_{d-1}; c_1, ..., c_d} are the roots of
        F(x) = sum_{i=0}^d k_i u_i(x) = 0,
    where u_i(x) is the i-th cosine polynomial. Hence a vanishing cosine sum
    exists if and only if gcd(F(x), G(x)) != 1 in Q[x], where G(x) = sum_i u_i(x).
    """
    d = len(b)
    assert len(c) == d
    k = b[0]
    a = []
    for i in range(d):
        ci = 0 if i == 0 else c[i - 1]
        a.append(k - b[i] - ci)
    a.append(k - c[d - 1])

    k_list = [Fraction(1)]
    for i in range(d):
        k_list.append(k_list[-1] * Fraction(b[i], c[i]))
    n = sum(k_list)
    if n.denominator != 1:
        return None

    def poly_add(p, q):
        m = max(len(p), len(q))
        return [
            (p[i] if i < len(p) else Fraction(0)) + (q[i] if i < len(q) else Fraction(0))
            for i in range(m)
        ]

    def poly_scale(p, s):
        return [coef * s for coef in p]

    def poly_mul_x(p):
        return [Fraction(0)] + p

    u = [[Fraction(1)], [Fraction(0), Fraction(1, k)]]
    for i in range(1, d):
        ci = c[i - 1]
        bi = b[i]
        ai = a[i]
        term1 = poly_add(poly_mul_x(u[i]), poly_scale(u[i], Fraction(-ai)))
        term2 = poly_scale(u[i - 1], Fraction(-ci))
        u_next = poly_scale(poly_add(term1, term2), Fraction(1, bi))
        u.append(u_next)

    F = [Fraction(0)]
    for i in range(d + 1):
        F = poly_add(F, poly_scale(u[i], k_list[i]))

    G = [Fraction(0)]
    for i in range(d + 1):
        G = poly_add(G, u[i])

    def poly_strip(p):
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        return p

    def poly_mod(p, q):
        p = list(p)
        q = poly_strip(list(q))
        while len(p) >= len(q) and not (len(p) == 1 and p[0] == 0):
            if p[-1] == 0:
                p.pop()
                continue
            factor = p[-1] / q[-1]
            shift = len(p) - len(q)
            for j in range(len(q)):
                p[shift + j] -= factor * q[j]
            poly_strip(p)
        return p

    def poly_gcd(p, q):
        p = poly_strip(list(p))
        q = poly_strip(list(q))
        while not (len(q) == 1 and q[0] == 0):
            p, q = q, poly_mod(p, q)
        if p[-1] != 0:
            p = [coef / p[-1] for coef in p]
        return p

    g = poly_gcd(F, G)
    return {
        "name": name,
        "b": b,
        "c": c,
        "n": int(n),
        "k_list": [int(x) for x in k_list],
        "gcd": g,
        "has_zero_eig": len(g) > 1,
    }


if __name__ == "__main__":
    print("C_4:", check_intersection_array([2, 1], [1, 2], "C_4"))
    print("Q_3:", check_intersection_array([3, 2, 1], [1, 2, 3], "Q_3"))
    print("Icosahedron:", check_intersection_array([5, 2, 1], [1, 2, 5], "Icosahedron"))
    print("L(Petersen):", check_intersection_array([4, 2, 1], [1, 1, 4], "L(Petersen)"))
    print("Petersen:", check_intersection_array([3, 2], [1, 1], "Petersen"))
    print("Odd graph O_4:", check_intersection_array([4, 3, 3], [1, 1, 2], "O_4"))
    print("Johnson J(7,3):", check_intersection_array([12, 6, 2], [1, 4, 9], "J(7,3)"))
    print("Hamming H(3,3):", check_intersection_array([6, 4, 2], [1, 2, 3], "H(3,3)"))
