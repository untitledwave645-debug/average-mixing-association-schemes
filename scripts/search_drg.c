#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

// Exact modular polynomial GCD mod a large prime P to filter in O(d^2) integer ops!
// Any genuine Q[x] common root MUST also produce a nontrivial GCD mod P (for P not dividing denominators).
static const int64_t MOD = 1000000007LL;

static inline int64_t mod_norm(int64_t x) {
    x %= MOD;
    return x < 0 ? x + MOD : x;
}

static inline int64_t mod_pow(int64_t a, int64_t e) {
    int64_t r = 1;
    a = mod_norm(a);
    while (e > 0) {
        if (e & 1) r = (__int128)r * a % MOD;
        a = (__int128)a * a % MOD;
        e >>= 1;
    }
    return r;
}

static inline int64_t mod_inv(int64_t a) {
    return mod_pow(a, MOD - 2);
}

// Check if F(x) = sum_{i=0}^d k_i u_i(x) and G(x) = sum_{i=0}^d u_i(x) share a root mod MOD
int has_common_root_mod(int d, const int64_t *b, const int64_t *c, const int64_t *k_list) {
    int64_t u[6][6] = {{0}};
    int64_t a[6] = {0};
    int64_t k = b[0];
    a[0] = 0;
    for (int i = 1; i < d; i++) a[i] = k - b[i] - c[i - 1];
    a[d] = k - c[d - 1];

    u[0][0] = 1;
    int64_t inv_k = mod_inv(k);
    u[1][1] = inv_k;
    for (int i = 1; i < d; i++) {
        int64_t inv_bi = mod_inv(b[i]);
        int64_t neg_ai = mod_norm(-a[i]);
        int64_t neg_ci = mod_norm(-c[i - 1]);
        for (int j = 0; j <= i; j++) {
            u[i + 1][j + 1] = (u[i + 1][j + 1] + u[i][j]) % MOD;
            u[i + 1][j] = (u[i + 1][j] + (__int128)neg_ai * u[i][j]) % MOD;
        }
        for (int j = 0; j <= i - 1; j++) {
            u[i + 1][j] = (u[i + 1][j] + (__int128)neg_ci * u[i - 1][j]) % MOD;
        }
        for (int j = 0; j <= i + 1; j++) {
            u[i + 1][j] = (__int128)u[i + 1][j] * inv_bi % MOD;
        }
    }

    int64_t F[6] = {0}, G[6] = {0};
    for (int i = 0; i <= d; i++) {
        int64_t ki_mod = k_list[i] % MOD;
        for (int j = 0; j <= i; j++) {
            F[j] = (F[j] + (__int128)ki_mod * u[i][j]) % MOD;
            G[j] = (G[j] + u[i][j]) % MOD;
        }
    }

    int degF = d, degG = d;
    while (degF > 0 && F[degF] == 0) degF--;
    while (degG > 0 && G[degG] == 0) degG--;
    while (degG > 0 || G[0] != 0) {
        while (degF >= degG && (degF > 0 || F[0] != 0)) {
            if (F[degF] == 0) { degF--; continue; }
            int64_t factor = (__int128)F[degF] * mod_inv(G[degG]) % MOD;
            int shift = degF - degG;
            for (int j = 0; j <= degG; j++) {
                F[shift + j] = mod_norm(F[shift + j] - (__int128)factor * G[j] % MOD);
            }
            while (degF > 0 && F[degF] == 0) degF--;
        }
        for (int j = 0; j <= d; j++) { int64_t t = F[j]; F[j] = G[j]; G[j] = t; }
        int td = degF; degF = degG; degG = td;
    }
    return degF >= 1;
}

int is_primitive(int d, const int64_t *b, const int64_t *c) {
    int64_t k = b[0];
    if (k <= 2) return 0;
    int bip = (c[d - 1] == k);
    for (int i = 1; i < d && bip; i++) if (b[i] + c[i - 1] != k) bip = 0;
    if (bip) return 0;
    int antip = 1;
    for (int i = 0; i < d; i++) {
        if (i != d / 2 && b[i] != c[d - 1 - i]) { antip = 0; break; }
    }
    if (antip) return 0;
    return 1;
}

int main() {
    uint64_t tested3 = 0, mod_hits3 = 0;
    // Search d = 3 up to k = 250
    for (int64_t k = 3; k <= 250; k++) {
        for (int64_t b1 = 1; b1 < k; b1++) {
            for (int64_t c2 = 1; c2 <= b1 && c2 <= k - 1; c2++) {
                if ((k * b1) % c2 != 0) continue;
                int64_t k2 = (k * b1) / c2;
                int64_t max_b2 = b1 < (k - c2) ? b1 : (k - c2);
                for (int64_t b2 = 1; b2 <= max_b2; b2++) {
                    for (int64_t c3 = c2; c3 <= k; c3++) {
                        // BCN Prop 4.1.6: b_i >= c_j for i + j <= d:
                        // i=1,j=2 -> b1 >= c2 (done); i=2,j=1 -> b2 >= 1; i=0,j=3 -> k >= c3
                        if ((k2 * b2) % c3 != 0) continue;
                        int64_t k3 = (k2 * b2) / c3;
                        int64_t n = 1 + k + k2 + k3;
                        if ((n * k) & 1) continue; // handshake
                        int64_t b[3] = {k, b1, b2}, c[3] = {1, c2, c3}, kl[4] = {1, k, k2, k3};
                        if (!is_primitive(3, b, c)) continue;
                        tested3++;
                        if (has_common_root_mod(3, b, c, kl)) {
                            mod_hits3++;
                            printf("d=3 candidate: {%lld, %lld, %lld; 1, %lld, %lld} n=%lld\n",
                                   (long long)k, (long long)b1, (long long)b2, (long long)c2, (long long)c3, (long long)n);
                        }
                    }
                }
            }
        }
    }
    printf("d=3 (k<=250): tested=%llu, mod_hits=%llu\n", (unsigned long long)tested3, (unsigned long long)mod_hits3);

    uint64_t tested4 = 0, mod_hits4 = 0;
    // Search d = 4 up to k = 50
    for (int64_t k = 3; k <= 50; k++) {
        for (int64_t b1 = 1; b1 < k; b1++) {
            for (int64_t c2 = 1; c2 <= b1; c2++) {
                if ((k * b1) % c2 != 0) continue;
                int64_t k2 = (k * b1) / c2;
                int64_t max_b2 = b1 < (k - c2) ? b1 : (k - c2);
                for (int64_t b2 = 1; b2 <= max_b2; b2++) {
                    for (int64_t c3 = c2; c3 <= b1; c3++) { // i=1,j=3 <= 4 => b1 >= c3
                        if ((k2 * b2) % c3 != 0) continue;
                        int64_t k3 = (k2 * b2) / c3;
                        int64_t max_b3 = b2 < (k - c3) ? b2 : (k - c3);
                        for (int64_t b3 = 1; b3 <= max_b3; b3++) {
                            if (b2 < c2) continue; // i=2,j=2 => b2 >= c2
                            for (int64_t c4 = c3; c4 <= k; c4++) {
                                if ((k3 * b3) % c4 != 0) continue;
                                int64_t k4 = (k3 * b3) / c4;
                                int64_t n = 1 + k + k2 + k3 + k4;
                                if ((n * k) & 1) continue;
                                int64_t b[4] = {k, b1, b2, b3}, c[4] = {1, c2, c3, c4}, kl[5] = {1, k, k2, k3, k4};
                                if (!is_primitive(4, b, c)) continue;
                                tested4++;
                                if (has_common_root_mod(4, b, c, kl)) {
                                    mod_hits4++;
                                    printf("d=4 candidate: {%lld, %lld, %lld, %lld; 1, %lld, %lld, %lld} n=%lld\n",
                                           (long long)k, (long long)b1, (long long)b2, (long long)b3,
                                           (long long)c2, (long long)c3, (long long)c4, (long long)n);
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    printf("d=4 (k<=50): tested=%llu, mod_hits=%llu\n", (unsigned long long)tested4, (unsigned long long)mod_hits4);
    return 0;
}
