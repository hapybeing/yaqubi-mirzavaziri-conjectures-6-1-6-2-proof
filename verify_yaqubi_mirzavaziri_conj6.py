#!/usr/bin/env python3
"""
Independent Verification Suite for the Complete Resolution of
Conjectures 6.1 and 6.2 of Daniel Yaqubi & Madjid Mirzavaziri
(arXiv:2611.05623v2, November 28, 2026: "Partitions with designated summands:
k-tuples and their congruences").

Author: Gaurang Kumar
Date: December 13, 2026

Pure Python 3 integer/rational arithmetic (no external dependencies).
Verifies:
  1. Both classical 2-dissections (f_1 f_3 and 1/(f_1 f_3)) up to q^300.
  2. All 5 base cases (including exact/modular generating-function identities)
     up to q^300.
  3. Exact q^3 formulas A_k(3) = k(k+1)(k+14)/6 and B_k(3) = k(k+2)(k+7)/6.
  4. All 3 exact cleared-denominator q^7 witness polynomials:
       315 * A_{16t+2}(7)  / 8 === 1 (mod 2),
       315 * B_{16t+9}(7)  / 4 === 1 (mod 2),
       315 * B_{16t+14}(7) / 8 === 1 (mod 2)   for all t >= 0.
  5. Conjecture 6.1 and Conjecture 6.2 exhaustively across all k = 1..128
     and n = 0..40 (0 mismatches).
"""

from fractions import Fraction
import math
import sys
import time


# ---------------------------------------------------------------------------
# Fast truncated power series arithmetic in Z[[q]] mod q^(N+1)
# ---------------------------------------------------------------------------

def series_mul(a, b, N):
    res = [0] * (N + 1)
    for i in range(N + 1):
        ai = a[i]
        if ai:
            lim = N + 1 - i
            for j in range(lim):
                bj = b[j]
                if bj:
                    res[i + j] += ai * bj
    return res


def series_inv(a, N):
    assert a[0] == 1, "Series must have constant term 1 to invert in Z[[q]]"
    res = [0] * (N + 1)
    res[0] = 1
    # Store nonzero indices of a for speed
    nz = [(j, a[j]) for j in range(1, N + 1) if a[j] != 0]
    for i in range(1, N + 1):
        s = 0
        for j, aj in nz:
            if j > i:
                break
            s += aj * res[i - j]
        res[i] = -s
    return res


def series_pow(a, e, N):
    if e < 0:
        return series_pow(series_inv(a, N), -e, N)
    res = [0] * (N + 1)
    res[0] = 1
    base = a[:]
    while e > 0:
        if e & 1:
            res = series_mul(res, base, N)
        e >>= 1
        if e:
            base = series_mul(base, base, N)
    return res


def eta_f(m, N, cache={}):
    """Return f_m(q) = prod_{j>=1} (1 - q^{m*j}) up to q^N via Euler's pentagonal theorem."""
    key = (m, N)
    if key in cache:
        return cache[key]
    c = [0] * (N + 1)
    c[0] = 1
    k = 1
    while True:
        e1 = m * k * (3 * k - 1) // 2
        e2 = m * k * (3 * k + 1) // 2
        if e1 > N:
            break
        sign = -1 if (k & 1) else 1
        c[e1] += sign
        if e2 <= N:
            c[e2] += sign
        k += 1
    cache[key] = c
    return c


def eta_quotient(factors, N):
    """
    Compute prod_{m} f_m(q)^{e_m} up to q^N.
    factors: list of (m, exponent) pairs.
    """
    num = [0] * (N + 1)
    num[0] = 1
    den = [0] * (N + 1)
    den[0] = 1
    for m, e in factors:
        fm = eta_f(m, N)
        if e > 0:
            num = series_mul(num, series_pow(fm, e, N), N)
        elif e < 0:
            den = series_mul(den, series_pow(fm, -e, N), N)
    if den[0] == 1 and all(x == 0 for x in den[1:]):
        return num
    return series_mul(num, series_inv(den, N), N)


def subst_q2(a, N):
    """Return a(q^2) truncated to q^N."""
    res = [0] * (N + 1)
    for i in range(N // 2 + 1):
        res[2 * i] = a[i]
    return res


def shift_q(a, shift, N):
    """Return q^shift * a(q) truncated to q^N."""
    res = [0] * (N + 1)
    for i in range(N + 1 - shift):
        res[i + shift] = a[i]
    return res


def series_sub(a, b, N):
    return [a[i] - b[i] for i in range(N + 1)]


def series_add(a, b, N):
    return [a[i] + b[i] for i in range(N + 1)]


def series_scale(a, c, N):
    return [c * a[i] for i in range(N + 1)]


def v2(n):
    """2-adic valuation of nonzero integer n."""
    assert n != 0, "v2(0) is infinite"
    n = abs(n)
    return (n & -n).bit_length() - 1


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic over Q for symbolic q^3 and q^7 witnesses
# ---------------------------------------------------------------------------

def poly_mul(p, q):
    res = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


def poly_add(p, q):
    n = max(len(p), len(q))
    res = [Fraction(0)] * n
    for i in range(len(p)):
        res[i] += p[i]
    for i in range(len(q)):
        res[i] += q[i]
    return res


def poly_scale(p, c):
    return [a * c for a in p]


def binom_poly(m):
    p = [Fraction(1)]
    for j in range(m):
        p = poly_mul(p, [Fraction(-j), Fraction(1)])
    return poly_scale(p, Fraction(1, math.factorial(m)))


def coeff_poly_in_k(S, n):
    """Exact polynomial in k for [q^n] S(q)^k, where S(0) = 1."""
    S1 = S[: n + 1]
    S1[0] = 0
    pw = [0] * (n + 1)
    pw[0] = 1
    res = [Fraction(0)]
    for m in range(1, n + 1):
        pw = series_mul(pw, S1, n)
        c = pw[n]
        if c:
            res = poly_add(res, poly_scale(binom_poly(m), Fraction(c)))
    return res


def poly_subst_linear(p, a, b):
    """Substitute k = a*t + b into polynomial p(k)."""
    res = [Fraction(0)]
    lin = [Fraction(b), Fraction(a)]
    pw = [Fraction(1)]
    for c in p:
        res = poly_add(res, poly_scale(pw, c))
        pw = poly_mul(pw, lin)
    return res


def poly_eval(p, x):
    val = Fraction(0)
    for c in reversed(p):
        val = val * x + c
    return val


# ---------------------------------------------------------------------------
# Verification Sections
# ---------------------------------------------------------------------------

def verify_dissections_and_base_cases(N=300):
    print(f"[1/4] Verifying classical 2-dissections and all 5 base cases up to q^{N}...")

    # Classical 2-dissection 1: f_1 f_3
    f1f3 = eta_quotient([(1, 1), (3, 1)], N)
    rhs1_even = eta_quotient([(2, 1), (8, 2), (12, 4), (4, -2), (6, -1), (24, -2)], N)
    rhs1_odd = shift_q(
        eta_quotient([(4, 4), (6, 1), (24, 2), (2, -1), (8, -2), (12, -2)], N), 1, N
    )
    rhs1 = series_sub(rhs1_even, rhs1_odd, N)
    assert f1f3 == rhs1, "2-dissection of f_1 f_3 failed!"
    print(f"  PASS: 2-dissection of f_1 f_3 verified up to q^{N}.")

    # Classical 2-dissection 2: 1/(f_1 f_3) = X(q^2) + q Y(q^2)
    inv_f1f3 = eta_quotient([(1, -1), (3, -1)], N)
    X_q2 = eta_quotient([(8, 2), (12, 5), (2, -2), (4, -1), (6, -4), (24, -2)], N)
    Y_q2 = eta_quotient([(4, 5), (24, 2), (2, -4), (6, -2), (8, -2), (12, -1)], N)
    rhs2 = series_add(X_q2, shift_q(Y_q2, 1, N), N)
    assert inv_f1f3 == rhs2, "2-dissection of 1/(f_1 f_3) failed!"
    print(f"  PASS: 2-dissection of 1/(f_1 f_3) verified up to q^{N}.")

    # Build F(q), F(q)^(-1), G(q) up to q^N
    F = eta_quotient([(6, 1), (1, -1), (2, -1), (3, -1)], N)
    Finv = eta_quotient([(1, 1), (2, 1), (3, 1), (6, -1)], N)
    G = eta_quotient([(4, 1), (6, 2), (1, -1), (3, -1), (12, -1)], N)

    # Base Case 1: [q^{4n+3}] F(q)^(-1) == 0 identically, and exact Odd(F^(-1))
    odd_Finv = [Finv[i] if (i & 1) else 0 for i in range(N + 1)]
    expected_odd_Finv = series_scale(
        shift_q(eta_quotient([(4, 4), (24, 2), (8, -2), (12, -2)], N), 1, N), -1, N
    )
    assert odd_Finv == expected_odd_Finv, "Exact Odd(F^(-1)) identity failed!"
    for idx in range(3, N + 1, 4):
        assert Finv[idx] == 0, f"Base Case 1 failed at q^{idx}"
    print(f"  PASS: Base Case 1 ([q^(4n+3)] F^(-1) = 0 identically) verified up to q^{N}.")

    # Base Case 2: [q^{4n+3}] F(q)^2 === 0 (mod 8)
    F2 = series_mul(F, F, N)
    M = (N - 1) // 2
    A2_odd = [F2[2 * m + 1] for m in range(M + 1)]
    exact_A2_odd = series_scale(eta_quotient([(2, 4), (6, 4), (1, -8), (3, -4)], M), 2, M)
    assert A2_odd == exact_A2_odd, "Exact sum A_2(2m+1) q^m failed!"
    mod8_A2_odd = series_scale(eta_quotient([(6, 2)], M), 2, M)
    for m in range(M + 1):
        assert (A2_odd[m] - mod8_A2_odd[m]) % 8 == 0, f"Base Case 2 mod 8 congruence failed at m={m}"
    for idx in range(3, N + 1, 4):
        assert F2[idx] % 8 == 0, f"Base Case 2 failed at q^{idx}"
    print(f"  PASS: Base Case 2 ([q^(4n+3)] F^2 === 0 mod 8) verified up to q^{N}.")

    # Base Case 3: [q^{4n+3}] G(q) === 0 (mod 4)
    B1_odd = [G[2 * m + 1] for m in range(M + 1)]
    exact_B1_odd = eta_quotient([(2, 6), (12, 2), (1, -4), (4, -2), (6, -2)], M)
    assert B1_odd == exact_B1_odd, "Exact sum B_1(2m+1) q^m failed!"
    mod4_B1_odd = eta_quotient([(12, 2), (6, -2)], M)
    for m in range(M + 1):
        assert (B1_odd[m] - mod4_B1_odd[m]) % 4 == 0, f"Base Case 3 mod 4 congruence failed at m={m}"
    for idx in range(3, N + 1, 4):
        assert G[idx] % 4 == 0, f"Base Case 3 failed at q^{idx}"
    print(f"  PASS: Base Case 3 ([q^(4n+3)] G === 0 mod 4) verified up to q^{N}.")

    # Base Case 4: [q^{4n+3}] G(q)^2 === 0 (mod 4)
    G2 = series_mul(G, G, N)
    B2_odd = [G2[2 * m + 1] for m in range(M + 1)]
    exact_B2_odd = series_scale(eta_quotient([(2, 6), (6, 2), (1, -6), (3, -2)], M), 2, M)
    assert B2_odd == exact_B2_odd, "Exact sum B_2(2m+1) q^m failed!"
    mod4_B2_odd = series_scale(eta_quotient([(2, 3), (6, 1)], M), 2, M)
    for m in range(M + 1):
        assert (B2_odd[m] - mod4_B2_odd[m]) % 4 == 0, f"Base Case 4 mod 4 congruence failed at m={m}"
    for idx in range(3, N + 1, 4):
        assert G2[idx] % 4 == 0, f"Base Case 4 failed at q^{idx}"
    print(f"  PASS: Base Case 4 ([q^(4n+3)] G^2 === 0 mod 4) verified up to q^{N}.")

    # Base Case 5: [q^{4n+3}] G(q)^6 === 0 (mod 8) via G(q)G(-q) = f_4^3 f_6 / (f_2^3 f_12)
    G_neg = [G[i] if (i % 2 == 0) else -G[i] for i in range(N + 1)]
    GGneg = series_mul(G, G_neg, N)
    expected_GGneg = eta_quotient([(4, 3), (6, 1), (2, -3), (12, -1)], N)
    assert GGneg == expected_GGneg, "Identity G(q)G(-q) = f_4^3 f_6 / (f_2^3 f_12) failed!"

    G6 = series_pow(G, 6, N)
    B6_odd = [G6[2 * m + 1] for m in range(M + 1)]
    mod8_B6_odd_1 = series_scale(eta_quotient([(2, 12), (1, -12)], M), -2, M)
    mod8_B6_odd_2 = series_scale(eta_quotient([(2, 6)], M), -2, M)
    for m in range(M + 1):
        assert (B6_odd[m] - mod8_B6_odd_1[m]) % 8 == 0, f"Base Case 5 mod 8 (f_2^12/f_1^12) failed at m={m}"
        assert (B6_odd[m] - mod8_B6_odd_2[m]) % 8 == 0, f"Base Case 5 mod 8 (-2 f_2^6) failed at m={m}"
    for idx in range(3, N + 1, 4):
        assert G6[idx] % 8 == 0, f"Base Case 5 failed at q^{idx}"
    print(f"  PASS: Base Case 5 (G(q)G(-q) and [q^(4n+3)] G^6 === 0 mod 8) verified up to q^{N}.")

    return F, G


def verify_exact_witness_polynomials(F, G):
    print("[2/4] Verifying exact q^3 formulas and all 3 cleared-denominator q^7 witness polynomials...")

    # Exact q^3 polynomials
    Ak3 = coeff_poly_in_k(F, 3)
    Bk3 = coeff_poly_in_k(G, 3)
    # A_k(3) = k(k+1)(k+14)/6 = (14k + 15k^2 + k^3)/6
    expected_Ak3 = [Fraction(0), Fraction(14, 6), Fraction(15, 6), Fraction(1, 6)]
    # B_k(3) = k(k+2)(k+7)/6 = (14k + 9k^2 + k^3)/6
    expected_Bk3 = [Fraction(0), Fraction(14, 6), Fraction(9, 6), Fraction(1, 6)]
    assert Ak3 == expected_Ak3, f"A_k(3) mismatch: {Ak3}"
    assert Bk3 == expected_Bk3, f"B_k(3) mismatch: {Bk3}"
    print("  PASS: A_k(3) = k(k+1)(k+14)/6 and B_k(3) = k(k+2)(k+7)/6 verified symbolically.")

    # Exact q^7 witness polynomials
    Ak7 = coeff_poly_in_k(F, 7)
    Bk7 = coeff_poly_in_k(G, 7)

    expected_witnesses = [
        (
            "315 * A_{16t+2}(7) / 8",
            Ak7, 16, 2, 8,
            [12915, 334662, 3295432, 15387008, 34961920, 36528128, 15597568, 2097152],
        ),
        (
            "315 * B_{16t+9}(7) / 4",
            Bk7, 16, 9, 4,
            [3620295, 29516058, 99438696, 178459456, 183214080, 107118592, 33030144, 4194304],
        ),
        (
            "315 * B_{16t+14}(7) / 8",
            Bk7, 16, 14, 8,
            [15049755, 86019534, 205886968, 266822528, 201725440, 88825856, 21102592, 2097152],
        ),
    ]

    for label, poly_k, a, b, div, expected_ints in expected_witnesses:
        qt = poly_subst_linear(poly_k, a, b)
        scaled = [c * 315 / div for c in qt]
        assert all(x.denominator == 1 for x in scaled), f"Non-integer coeff in {label}: {scaled}"
        ints = [int(x) for x in scaled]
        assert ints == expected_ints, f"Coefficient mismatch in {label}: {ints} != {expected_ints}"
        assert ints[0] % 2 == 1, f"Constant term not odd in {label}"
        assert all(c % 2 == 0 for c in ints[1:]), f"Higher coeff not even in {label}"
        print(f"  PASS: {label} in Z[t], constant term {ints[0]} (odd), all t^j (j>=1) even => === 1 (mod 2) for all t >= 0.")


def predicted_eA(k):
    if k % 16 == 2:
        return 3
    ak3 = k * (k + 1) * (k + 14) // 6
    return v2(ak3)


def predicted_eB(k):
    if k % 8 == 1:
        return 2
    if k % 8 == 6:
        return 3
    bk3 = k * (k + 2) * (k + 7) // 6
    return v2(bk3)


def verify_conjectures_exhaustive(K_max=128, N_max=40):
    deg = 4 * N_max + 3  # 163
    print(f"[3/4] Exhaustively verifying Conjecture 6.1 across k = 1..{K_max}, n = 0..{N_max} (up to q^{deg})...")
    F = eta_quotient([(6, 1), (1, -1), (2, -1), (3, -1)], deg)
    Fk = [0] * (deg + 1)
    Fk[0] = 1
    mismatches_61 = 0
    for k in range(1, K_max + 1):
        Fk = series_mul(Fk, F, deg)
        # Check q^3 formula
        ak3 = k * (k + 1) * (k + 14) // 6
        assert Fk[3] == ak3, f"A_{k}(3) mismatch"
        # Compute min_{0 <= n <= N_max} v_2(A_k(4n+3))
        vals = [v2(Fk[4 * n + 3]) for n in range(N_max + 1) if Fk[4 * n + 3] != 0]
        obs = min(vals)
        exp = predicted_eA(k)
        if obs != exp:
            print(f"  MISMATCH Conj 6.1 at k={k}: observed={obs}, predicted={exp}")
            mismatches_61 += 1
    assert mismatches_61 == 0, f"Conjecture 6.1 had {mismatches_61} mismatches!"
    print(f"  PASS: Conjecture 6.1 verified for all k = 1..{K_max}, n = 0..{N_max} (0 mismatches).")

    print(f"[4/4] Exhaustively verifying Conjecture 6.2 across k = 1..{K_max}, n = 0..{N_max} (up to q^{deg})...")
    G = eta_quotient([(4, 1), (6, 2), (1, -1), (3, -1), (12, -1)], deg)
    Gk = [0] * (deg + 1)
    Gk[0] = 1
    mismatches_62 = 0
    for k in range(1, K_max + 1):
        Gk = series_mul(Gk, G, deg)
        # Check q^3 formula
        bk3 = k * (k + 2) * (k + 7) // 6
        assert Gk[3] == bk3, f"B_{k}(3) mismatch"
        # Compute min_{0 <= n <= N_max} v_2(B_k(4n+3))
        vals = [v2(Gk[4 * n + 3]) for n in range(N_max + 1) if Gk[4 * n + 3] != 0]
        obs = min(vals)
        exp = predicted_eB(k)
        if obs != exp:
            print(f"  MISMATCH Conj 6.2 at k={k}: observed={obs}, predicted={exp}")
            mismatches_62 += 1
    assert mismatches_62 == 0, f"Conjecture 6.2 had {mismatches_62} mismatches!"
    print(f"  PASS: Conjecture 6.2 verified for all k = 1..{K_max}, n = 0..{N_max} (0 mismatches).")


def main():
    t0 = time.perf_counter()
    F, G = verify_dissections_and_base_cases(N=300)
    verify_exact_witness_polynomials(F, G)
    verify_conjectures_exhaustive(K_max=128, N_max=40)
    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED (0 mismatches) in {elapsed:.2f}s.")


if __name__ == "__main__":
    main()