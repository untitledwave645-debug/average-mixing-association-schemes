# Average Mixing in Association Schemes — Verification & Search Code

Exact arithmetic verification scripts and distance-regular graph parameter search utilities for studying the rank of the Cesàro average mixing matrix
$$\widehat M(H) = \lim_{T\to\infty}\frac{1}{T}\int_0^T e^{itH}\circ e^{-itH}\,dt = \sum_\theta P_\theta\circ P_\theta$$
in primitive symmetric association schemes and distance-regular graphs (Coutinho–Guo Open Problem 4.2).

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
