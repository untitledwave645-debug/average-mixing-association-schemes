# Average Mixing in Association Schemes — Verification & Search Code

Exact arithmetic verification scripts and distance-regular graph parameter search utilities for studying the rank of the Cesàro average mixing matrix
$$\widehat M(H) = \lim_{T\to\infty}\frac{1}{T}\int_0^T e^{itH}\circ e^{-itH}\,dt = \sum_\theta P_\theta\circ P_\theta$$
in primitive symmetric association schemes and distance-regular graphs (Coutinho–Guo Open Problem 4.2).

## Main Results

Let $\mathcal A$ be the real Bose–Mesner algebra of a primitive symmetric association scheme with primitive idempotents $E_0, \ldots, E_d$, and let $S = \sum_{r=0}^d E_r \circ E_r$.

1. **Full rank in at most three classes (Diameter $d \le 3$):**
   For every primitive symmetric association scheme with $d \le 3$ classes on $n \ge 3$ vertices, $S$ is positive definite, and consequently $\widehat M(H)$ is positive definite for every real symmetric $H \in \mathcal A$. In particular, every primitive distance-regular graph on $n \ge 3$ vertices of diameter at most $3$ has a full-rank average mixing matrix.
2. **Infinite family of primitive counterexamples in higher rank:**
   For every $q = 3^{2j+1}$ ($j \ge 1$), there exists a primitive symmetric translation scheme on $2^{q-1}$ vertices with $\dim\ker S \ge q$ (and arbitrarily many vanishing initial odd moments), none of which admits a distance ordering. This shows that primitivity of a symmetric association scheme alone does not imply full rank in general.
3. **Four-class sufficiency and degree concentration:**
   In a primitive symmetric four-class scheme with nonidentity valencies $a \le k_i \le b$, if $a \ge 4$ and $b < 2a$, then $S$ is positive definite; this threshold is sharp for the three moment equations alone. More generally, for any number of classes, $D_h = \sum_{i>0}|k_i-h| \le h-1$ ($h > 1$) guarantees full rank with an explicit spectral lower bound when $D_h < h-1$.
4. **Johnson schemes (arbitrary diameter):**
   For $k \ge 1$ and $N > 2k$, the single Schur square $E_k \circ E_k$ of the least eigenspace of $J(N,k)$ is strictly positive definite.

**Open status:** The four-class regime outside $a \ge 4,\ b < 2a$ and general primitive distance-regular graphs of diameter $d \ge 4$ remain open.

## Computational Verification Summary

All scripts use exact integer/rational arithmetic (no floating-point tolerances). No primitive distance-regular graph counterexample was found across the searches below:

| Scope | Tested | Result | Script |
|---|---:|---|---|
| $d=3,\ k \le 250$ modular-GCD sweep | 359,311,169 arrays | 3,622 mod hits → **0 feasible** (exact GCD + integer $m_r$ + Krein $\ge 0$) | `search_drg.c` + `run_verify.py` |
| $d=4,\ k \le 50$ modular-GCD sweep | 59,217,097 arrays | 701 mod hits → **0 feasible** (exact GCD + integer $m_r$ + Krein $\ge 0$) | `search_drg.c` + `run_verify.py` |
| Classical-parameter DRGs ($3 \le d \le 7$) | 2,274 arrays | **0 primitive hits** | `test_all_classical_params.py` |
| Sporadic / named DRGs | 20+ arrays | **0 primitive hits** | `test_sporadic.py` |
| Surviving small-order $d=3$ arrays | 5 arrays | All $\gcd = 1$ | `verify_five.py` |
| Sharpness ($a=2\ldots 500$), $q=27$ ($\mathbb{F}_{27}$), odd moments, $J(5,2), J(6,2), J(7,3)$ | Exact checks | All verified (`191,216` orbits, $\dim V=26$, full Schur-square rank) | `verify_paper_examples.py` |

## Repository Structure

```text
.
├── scripts/
│   ├── verify_five.py               # Exact check of the 5 small-order d=3 arrays
│   ├── verify_paper_examples.py     # Exact checks for moment sharpness, F_27 affine scheme, and Johnson Schur squares
│   ├── poly_gcd_test.py             # Exact Q[x] polynomial-GCD criterion for DRGs
│   ├── verify_candidates.py         # Integrality, Krein, and handshake feasibility checks
│   ├── run_verify.py                # Exact verification of data/candidates.txt
│   ├── test_sporadic.py             # Check sporadic/named DRG intersection arrays
│   ├── test_all_classical_params.py # Sweep classical-parameter DRG families (3 <= d <= 7)
│   └── search_drg.c                 # Fast C modular-GCD enumerator (d=3, k<=250; d=4, k<=50)
├── data/
│   └── candidates.txt               # 4,323 modular-GCD candidate intersection arrays
├── LICENSE
└── README.md
```

## Reproducing the Checks

All Python scripts require only **Python 3.8+** (standard library only, no third-party dependencies).

```bash
# 1. Verify the five surviving small-order d=3 arrays
python3 scripts/verify_five.py

# 2. Verify moment-sharpness, F_27 affine translation scheme (191,216 orbits), odd moments, and J(5,2), J(6,2), J(7,3)
python3 scripts/verify_paper_examples.py

# 3. Verify all 4,323 candidate arrays in data/candidates.txt (exact GCD + integer multiplicities + Krein >= 0)
python3 scripts/run_verify.py

# 4. Check sporadic and classical-parameter DRG families
python3 scripts/test_sporadic.py
python3 scripts/test_all_classical_params.py
```

To compile the C modular-GCD search utility:

```bash
cc -O3 scripts/search_drg.c -o search_drg -lm
```

## License

This project is released under the MIT License; see [LICENSE](LICENSE).
