from fractions import Fraction
import math

def full_feasibility_and_zero_eig(b, c):
    """
    Given integer arrays b, c of length d:
    1. Exact Q[x] GCD of F(x) = sum k_i u_i(x) and G(x) = sum u_i(x).
    2. Check that ALL eigenvalues of B_1 have POSITIVE INTEGER multiplicities m_r!
    3. Check that ALL Krein parameters q_{ij}^k >= 0!
    4. Check standard BCN feasibility (triangle/handshake k_i * a_i even, etc.)!
    """
    d = len(b)
    k = b[0]
    a = [0] + [k - b[i] - c[i-1] for i in range(1, d)] + [k - c[d-1]]
    if any(x < 0 for x in a):
        return None
    k_list = [1]
    for i in range(d):
        if (k_list[-1] * b[i]) % c[i] != 0:
            return None
        k_list.append((k_list[-1] * b[i]) // c[i])
    n = sum(k_list)
    if (n * k) % 2 != 0:
        return None
    for i in range(d + 1):
        if (n * k_list[i] * a[i]) % 2 != 0:
            return None

    # Build u_i(x) over Fraction
    def padd(p, q):
        m = max(len(p), len(q))
        return [(p[i] if i < len(p) else Fraction(0)) + (q[i] if i < len(q) else Fraction(0)) for i in range(m)]
    def pscale(p, s):
        return [x * s for x in p]
    def pmulx(p):
        return [Fraction(0)] + p
    def pstrip(p):
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        return p
    def pmod(p, q):
        p = list(p); q = pstrip(list(q))
        while len(p) >= len(q) and not (len(p) == 1 and p[0] == 0):
            if p[-1] == 0: p.pop(); continue
            fac = p[-1] / q[-1]
            sh = len(p) - len(q)
            for j in range(len(q)): p[sh + j] -= fac * q[j]
            pstrip(p)
        return p
    def pgcd(p, q):
        p = pstrip(list(p)); q = pstrip(list(q))
        while not (len(q) == 1 and q[0] == 0):
            p, q = q, pmod(p, q)
        return [x / p[-1] for x in p] if p[-1] != 0 else p

    u = [[Fraction(1)], [Fraction(0), Fraction(1, k)]]
    for i in range(1, d):
        t1 = padd(pmulx(u[i]), pscale(u[i], Fraction(-a[i])))
        t2 = pscale(u[i-1], Fraction(-c[i-1]))
        u.append(pscale(padd(t1, t2), Fraction(1, b[i])))

    F = [Fraction(0)]
    G = [Fraction(0)]
    for i in range(d + 1):
        F = padd(F, pscale(u[i], Fraction(k_list[i])))
        G = padd(G, u[i])

    g = pgcd(F, G)
    if len(g) <= 1:
        return None # No common root over Q[x]!

    # Compute numerical eigenvalues of symmetrized tridiagonal matrix for B_1 to check m_r integrality and Krein >= 0!
    # Wait: even better! Since F(x) has degree d, for d=3 or 4 we can factor F(x) OVER Q[x] AND check if m(theta) is an integer!
    # In fact, if multiplicities m_r are integers, algebraic conjugates MUST have EQUAL multiplicities!
    # Let's compute eigenvalues to 15-digit precision via Jacobi on symmetrized tridiagonal matrix D^{1/2} B_1 D^{-1/2}!
    sym = [[0.0]*(d+1) for _ in range(d+1)]
    for i in range(d + 1):
        sym[i][i] = float(a[i])
        if i < d:
            off = math.sqrt(float(b[i] * c[i]))
            sym[i][i+1] = off
            sym[i+1][i] = off

    # Jacobi eigenvalue algorithm for small symmetric matrix (d+1 <= 6)
    V = [[1.0 if i == j else 0.0 for j in range(d+1)] for i in range(d+1)]
    for _ in range(200):
        p, q, mx = 0, 1, 0.0
        for i in range(d+1):
            for j in range(i+1, d+1):
                if abs(sym[i][j]) > mx:
                    mx = abs(sym[i][j]); p, q = i, j
        if mx < 1e-15:
            break
        tau = (sym[q][q] - sym[p][p]) / (2.0 * sym[p][q])
        t = (1.0 / (tau + math.sqrt(1.0 + tau*tau))) if tau >= 0 else (-1.0 / (-tau + math.sqrt(1.0 + tau*tau)))
        cs = 1.0 / math.sqrt(1.0 + t*t)
        sn = t * cs
        app, aqq, apq = sym[p][p], sym[q][q], sym[p][q]
        sym[p][p] = app - t * apq
        sym[q][q] = aqq + t * apq
        sym[p][q] = sym[q][p] = 0.0
        for r in range(d+1):
            if r != p and r != q:
                arp, arq = sym[r][p], sym[r][q]
                sym[r][p] = sym[p][r] = cs * arp - sn * arq
                sym[r][q] = sym[q][r] = sn * arp + cs * arq
        for r in range(d+1):
            vrp, vrq = V[r][p], V[r][q]
            V[r][p] = cs * vrp - sn * vrq
            V[r][q] = sn * vrp + cs * vrq

    eigs = sorted([sym[i][i] for i in range(d+1)], reverse=True)
    # Compute cosine sequences u_r[i] and multiplicities m_r
    mults = []
    U_mat = []
    for th in eigs:
        ui = [sum(float(u[i][j]) * (th**j) for j in range(len(u[i]))) for i in range(d+1)]
        U_mat.append(ui)
        denom = sum(k_list[i] * ui[i] * ui[i] for i in range(d+1))
        mr = n / denom
        if abs(mr - round(mr)) > 1e-5 or round(mr) < 1:
            return None
        mults.append(int(round(mr)))
    if sum(mults) != n:
        return None

    # Check ALL Krein parameters q_{rs}^t >= -1e-7:
    # q_{rs}^t = (m_r * m_s / n) * sum_{i=0}^d k_i * u_r[i] * u_s[i] * u_t[i] !!
    min_krein = 0.0
    for r in range(d+1):
        for s in range(r, d+1):
            for t in range(d+1):
                qrst = (mults[r] * mults[s] / n) * sum(k_list[i] * U_mat[r][i] * U_mat[s][i] * U_mat[t][i] for i in range(d+1))
                if qrst < -1e-6:
                    return None
                if qrst < min_krein:
                    min_krein = qrst

    return {"b": b, "c": c, "n": n, "k_list": k_list, "eigs": [round(e, 6) for e in eigs], "mults": mults, "gcd": g}
