#!/usr/bin/env python3
"""
Exact integer and rational verification companion for:
  "Proof of the Han-Xiong 1/2-Conjecture for Fractional Gaussian Binomial Coefficients"
settling Conjecture 2.2 of Han and Xiong (arXiv:2606.01919v2, 2026) and the
remaining uniform primitive problem (eq. (31)) of Ono (arXiv:2608.00323v1, 2026).

All computations use 100% exact Python integers and Fractions (no floating-point
arithmetic, no approximations).

Verifies:
  1. Exact inductive partition bounds for p_8, q_8, u_8, and g_m (base cases &
     consistency checks).
  2. Regime 2 finite check: P(q) - R(q) >=_q 0 for all even s in [4, 16] and
     d in {s-1, s, s+1} up to n = 2*s + 5 (analytic for n >= 2*s + 5 and s >= 18).
  3. Regime 3 exact rational Bernstein positivity certificates for Psi(x) > 0 on
     all 7 subintervals of [3/2, 22] for s_0 = 350 (proving Q_s(q) >=_q 0 for
     all even s >= 350).
  4. Regime 3 finite check: Q_s(q) >=_q 0 for s = 4 (c_4 = 2, up to n = 99;
     analytic tail n >= 35), s = 6 (c_6 = 1, up to n = 249; analytic tail n >= 200),
     and all 171 even s in [8, 348] up to n = 26*s + 300 (analytic tail n >= 26*s + 300).
  5. Direct spot-check of the original primitive conjecture T_{1/2, k}(q) >=_q T_{1/(2m), k}(q)
     for 4 <= k <= 30 and 2 <= m <= floor(k/2).
"""

from fractions import Fraction
import math
import time


def div_by_1_minus_qd(poly, d, max_deg):
    """Exact integer division of power series `poly` by (1 - q^d) through degree `max_deg`."""
    res = list(poly[: max_deg + 1]) + [0] * max(0, max_deg + 1 - len(poly))
    for i in range(d, max_deg + 1):
        res[i] += res[i - d]
    return res


def verify_partition_bounds():
    print("=" * 72)
    print("1. VERIFYING BASE CASES OF ELEMENTARY PARTITION BOUNDS")
    print("=" * 72)
    max_n = 300
    # g_m = [q^m] 1/((1-q)^2 (1-q^2)^2)
    g = [1] + [0] * max_n
    for j in [1, 1, 2, 2]:
        g = div_by_1_minus_qd(g, j, max_n)
    for m in range(max_n + 1):
        assert m**3 <= 24 * g[m] <= (m + 6) ** 3

    # q_3(n) <= (n+6)/6 and q_8(n) <= (n+36)^6 / (6!*8!)
    q3 = [1] + [0] * max_n
    for j in [2, 3]:
        q3 = div_by_1_minus_qd(q3, j, max_n)
    for n in range(max_n + 1):
        assert 6 * q3[n] <= n + 6

    q8 = [1] + [0] * max_n
    for j in range(2, 9):
        q8 = div_by_1_minus_qd(q8, j, max_n)
    for n in range(max_n + 1):
        assert q8[n] * math.factorial(6) * math.factorial(8) <= (n + 36) ** 6

    # u_4(n) >= (n-5)_+/12 and u_8(n) >= (n-5)_+^5 / (5! * 8!/2)
    u4 = [1] + [0] * max_n
    for j in [3, 4]:
        u4 = div_by_1_minus_qd(u4, j, max_n)
    for n in range(max_n + 1):
        assert 12 * u4[n] >= max(0, n - 5)

    u8 = [1] + [0] * max_n
    for j in range(3, 9):
        u8 = div_by_1_minus_qd(u8, j, max_n)
    for n in range(max_n + 1):
        assert u8[n] * math.factorial(5) * (math.factorial(8) // 2) >= max(0, n - 5) ** 5

    # p_8(n) >= n^7 / (7!*8!)
    p8 = [1] + [0] * max_n
    for j in range(1, 9):
        p8 = div_by_1_minus_qd(p8, j, max_n)
    for n in range(max_n + 1):
        assert p8[n] * math.factorial(7) * math.factorial(8) >= n**7

    print("[PASS] All elementary partition bounds verified through n = 300.")


def verify_regime_2():
    print("\n" + "=" * 72)
    print("2. VERIFYING REGIME 2 (d in {s-1, s, s+1}, even s in [4, 16])")
    print("=" * 72)
    # Note: analytic proof covers ALL n >= 2s+5 (for all s >= 4) and ALL s >= 18.
    checked = 0
    for s in range(4, 18, 2):
        G = (3 * s) // 2 + 1
        Delta = s // 2 - 1
        max_deg = 2 * s + 5
        for d in (s - 1, s, s + 1):
            num = [0] * (max_deg + 1)
            num[0] += 1
            num[s - 1] -= 1
            num[s] -= 1
            if 2 * s - 1 <= max_deg:
                num[2 * s - 1] += 1
            terms = [(0, 1), (Delta, -1)]
            for sh in (d + 1, d + 2):
                terms = [(e, c) for e, c in terms] + [(e + sh, -c) for e, c in terms]
            for e, c in terms:
                if G + e <= max_deg:
                    num[G + e] -= 2 * c
            cur = num
            for j in (1, 1, 2, 2):
                cur = div_by_1_minus_qd(cur, j, max_deg)
            assert min(cur) >= 0, f"Regime 2 failed at s={s}, d={d}"
            checked += 1
    print(f"[PASS] All {checked} finite pairs (s in {{4,6,...,16}}, d in {{s-1,s,s+1}}) verified.")


def verify_bernstein_certificates():
    print("\n" + "=" * 72)
    print("3. VERIFYING EXACT RATIONAL BERNSTEIN CERTIFICATES FOR Psi(x) (s >= 350)")
    print("=" * 72)
    eps = Fraction(1, 350)

    def poly_add(a, b):
        return [x + y for x, y in zip(a, b)]

    def poly_scale(a, c):
        return [x * c for x in a]

    def power_shifted(shift, deg=7):
        return [Fraction(math.comb(deg, k)) * ((-shift) ** (deg - k)) for k in range(deg + 1)]

    def psi_poly(a, b):
        mid = (a + b) / 2
        terms = [
            (Fraction(1), 5 * eps),
            (Fraction(-2), 1 + 4 * eps),
            (Fraction(1), 2 + 3 * eps),
            (Fraction(1), 4 + 4 * eps),
            (Fraction(-2), Fraction(3, 2) - 36 * eps),
            (Fraction(2), 2 - 36 * eps),
        ]
        p = [Fraction(0)] * 8
        for coeff, sh in terms:
            if mid > sh:
                p = poly_add(p, poly_scale(power_shifted(sh, 7), coeff))
        return p

    def to_bernstein(p, a, b):
        d = len(p) - 1
        q = [Fraction(0)] * (d + 1)
        h = b - a
        for m, cm in enumerate(p):
            if cm != 0:
                for k in range(m + 1):
                    q[k] += cm * math.comb(m, k) * (a ** (m - k)) * (h ** k)
        c = []
        for i in range(d + 1):
            val = Fraction(0)
            for k in range(i + 1):
                val += Fraction(math.comb(i, k), math.comb(d, k)) * q[k]
            c.append(val)
        return c

    intervals = [
        (Fraction(3, 2), Fraction(332, 175)),
        (Fraction(332, 175), Fraction(703, 350)),
        (Fraction(703, 350), Fraction(702, 175)),
        (Fraction(702, 175), Fraction(8)),
        (Fraction(8), Fraction(12)),
        (Fraction(12), Fraction(17)),
        (Fraction(17), Fraction(22)),
    ]
    for a, b in intervals:
        p = psi_poly(a, b)
        bern = to_bernstein(p, a, b)
        mn = min(bern)
        assert mn > 0, f"Non-positive Bernstein coeff on [{a}, {b}]: {mn}"
        print(f"  [PASS] [{float(a):7.4f}, {float(b):7.4f}]: all 8 Bernstein coeffs > 0 (min = {float(mn):.4f})")

    # Verify exact rational tail bound at x = 22: (22 - 4 - 4/350)^7 > 7 * (22 - 3/2 + 36/350)^6
    lhs22 = (Fraction(22) - 4 - 4 * eps) ** 7
    rhs22 = 7 * (Fraction(22) - Fraction(3, 2) + 36 * eps) ** 6
    assert lhs22 > rhs22
    print("[PASS] Exact rational tail inequality at x >= 22 verified.")


def verify_regime_3_finite():
    print("\n" + "=" * 72)
    print("4. VERIFYING REGIME 3 FINITE CASES (even s in [4, 348])")
    print("=" * 72)
    t0 = time.time()

    # s = 4 (c_4 = 2, denominator (q;q)_4, analytic tail n >= 35)
    num4 = [0] * 100
    num4[0] += 2
    num4[3] -= 2
    num4[4] -= 2
    num4[7] += 2
    num4[20] += 1
    num4[7] -= 2
    num4[8] += 2
    cur4 = num4
    for j in range(1, 5):
        cur4 = div_by_1_minus_qd(cur4, j, 99)
    assert min(cur4) >= 0
    print(f"  [PASS] s = 4 (c_4 = 2, n <= 99, analytic tail n >= 35): min coeff = {min(cur4)}")

    # s = 6 (c_6 = 1, denominator (q;q)_6, analytic tail n >= 200)
    num6 = [0] * 250
    num6[0] += 1
    num6[5] -= 1
    num6[6] -= 1
    num6[11] += 1
    num6[28] += 1
    num6[10] -= 2
    num6[12] += 2
    cur6 = num6
    for j in range(1, 7):
        cur6 = div_by_1_minus_qd(cur6, j, 249)
    assert min(cur6) >= 0
    print(f"  [PASS] s = 6 (c_6 = 1, n <= 249, analytic tail n >= 200): min coeff = {min(cur6)}")

    # All 171 even s in [8, 348] (c_s = 1, denominator (q;q)_8, analytic tail n >= 26*s + 300)
    count = 0
    for s in range(8, 350, 2):
        G = (3 * s) // 2 + 1
        Delta = s // 2 - 1
        shift2 = 4 * s + 4
        max_deg = 26 * s + 300
        num = [0] * (max_deg + 1)
        num[0] += 1
        num[s - 1] -= 1
        num[s] -= 1
        num[2 * s - 1] += 1
        num[shift2] += 1
        num[G] -= 2
        num[G + Delta] += 2
        cur = num
        for j in range(1, 9):
            cur = div_by_1_minus_qd(cur, j, max_deg)
        assert min(cur) >= 0, f"Regime 3 failed at s={s}: min={min(cur)}"
        count += 1
    print(f"  [PASS] All {count} even s in [8, 348] verified up to n = 26s + 300 in {time.time() - t0:.2f}s.")


def verify_original_conjecture_spot_check():
    print("\n" + "=" * 72)
    print("5. DIRECT SPOT-CHECK OF T_{1/2, k}(q) >=_q T_{1/(2m), k}(q) (4 <= k <= 30)")
    print("=" * 72)
    max_deg = 120
    checked = 0
    for k in range(4, 31):
        # Compute T_{1/2, k}(q) through max_deg
        lhs = [0] * (max_deg + 1)
        for j in range(k // 2 + 1):
            exp = 2 * j * (j + 1)
            if exp > max_deg:
                continue
            term = [0] * (max_deg + 1)
            term[exp] = 1
            for a in range(1, 2 * j + 1):
                term = div_by_1_minus_qd(term, a, max_deg)
            for a in range(1, k - 2 * j + 1):
                term = div_by_1_minus_qd(term, a, max_deg)
            for i in range(max_deg + 1):
                lhs[i] += term[i]

        for m in range(2, k // 2 + 1):
            rhs = [0] * (max_deg + 1)
            for l in range(k // (2 * m) + 1):
                exp = 2 * m * m * l * l + (m + 1) * l
                if exp > max_deg:
                    continue
                term = [0] * (max_deg + 1)
                term[exp] = 1
                for a in range(1, 2 * m * l + 1):
                    term = div_by_1_minus_qd(term, a, max_deg)
                for a in range(1, k - 2 * m * l + 1):
                    term = div_by_1_minus_qd(term, a, max_deg)
                for i in range(max_deg + 1):
                    rhs[i] += term[i]
            assert all(lhs[i] >= rhs[i] for i in range(max_deg + 1)), f"Failed at k={k}, m={m}"
            checked += 1
    print(f"[PASS] Spot-checked {checked} primitive pairs (k in [4, 30], 2 <= m <= floor(k/2)) through q^{max_deg}.")


if __name__ == "__main__":
    verify_partition_bounds()
    verify_regime_2()
    verify_bernstein_certificates()
    verify_regime_3_finite()
    verify_original_conjecture_spot_check()
    print("\nALL EXACT INTEGER AND RATIONAL VERIFICATIONS PASSED SUCCESSFULLY.")
