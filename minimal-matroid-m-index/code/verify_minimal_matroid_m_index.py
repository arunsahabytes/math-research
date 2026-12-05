#!/usr/bin/env python3
"""
Standalone verification script:
Exact Determination of the Magic-Positivity Index m-index(B(T_{k,n})) = max(k, n - k)
for Base Polytopes of Minimal Matroids, settling Question 5.5 of Masato Konoike
(arXiv:2504.21395) and the open problem of Chen, Crigler, Ding, Paquin, and Schennach
(arXiv:2610.32050v1).

Verifies:
  1. Duality D_{k,n}(x) = D_{n-k,n}(x) and symmetric h*-polynomial formula
     h*(B(T_{k,n}); z) = sum_r binom(k-1, r) binom(n-k-1, r) z^r for 2 <= n <= 12.
  2. Exact Chu-Vandermonde sign-alternation identity
     S_{k,n}(-r) = (-1)^{r-1} binom(n-k-1, r-1) for 2 <= n <= 25, 1 <= k <= n//2, 1 <= r <= k.
  3. Strict interlacing of all k-1 roots of S_{k,n}(x) in (-k, -1) for 2 <= n <= 20.
  4. Exact rational magic-basis expansion confirming m-index(B(T_{k,n})) = max(k, n-k)
     for all 2 <= n <= 30 and all 1 <= k <= n - 1.
"""

from fractions import Fraction
import math
import numpy as np
import sympy as sp


def poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return res


def poly_add(a, b):
    L = max(len(a), len(b))
    res = [Fraction(0)] * L
    for i in range(len(a)):
        res[i] += a[i]
    for i in range(len(b)):
        res[i] += b[i]
    return res


def magic_coeffs_D(k, n, sigma):
    """Exact rational coefficients of D_{k,n}(sigma * x) in {x^u (1+x)^{n-1-u}}."""
    m = n - k
    # Q_{k,n}(sigma * x) in magic basis:
    # (1/m!) prod_{i=0}^{m-1} ((m-i) + (sigma - (m-i)) x)
    A = [Fraction(1, math.factorial(m))]
    for i in range(m):
        A = poly_mul(A, [Fraction(m - i), Fraction(sigma - (m - i))])

    # S_{k,n}(sigma * x) in magic basis:
    B = [Fraction(0)]
    for j in range(k):
        term = [Fraction(math.comb(m - 1 + j, j), math.factorial(j))]
        for _ in range(k - 1 - j):
            term = poly_mul(term, [Fraction(1), Fraction(-1)])
        for r in range(1, j + 1):
            term = poly_mul(term, [Fraction(r), Fraction(sigma - r)])
        B = poly_add(B, term)

    AB = poly_mul(A, B)
    scale = Fraction(1, math.comb(n - 1, k - 1))
    return [c * scale for c in AB]


def main():
    x = sp.Symbol("x")

    print("[1/4] Verifying duality D_{k,n}(x) = D_{n-k,n}(x) and symmetric h*-formula (2 <= n <= 12)...")
    for n in range(2, 13):
        for k in range(1, n):
            m = n - k
            D_kn = (
                sp.binomial(x + m, m)
                * sum(sp.binomial(m - 1 + j, j) * sp.expand_func(sp.binomial(x + j, j)) for j in range(k))
                / sp.binomial(n - 1, k - 1)
            )
            D_dual = (
                sp.binomial(x + k, k)
                * sum(sp.binomial(k - 1 + j, j) * sp.binomial(x + j, j) for j in range(m))
                / sp.binomial(n - 1, m - 1)
            )
            assert sp.simplify(D_kn - D_dual) == 0
            # Verify h*-polynomial formula
            D_from_h = sum(
                sp.binomial(k - 1, r) * sp.binomial(m - 1, r) * sp.binomial(x + n - 1 - r, n - 1)
                for r in range(min(k, m))
            )
            assert sp.simplify(D_kn - D_from_h) == 0
    print("  PASS: Duality and symmetric h*-polynomial verified identically for all 2 <= n <= 12.")

    print("[2/4] Verifying Chu-Vandermonde sign alternation S_{k,n}(-r) = (-1)^{r-1} binom(n-k-1, r-1)...")
    for n in range(2, 26):
        for k in range(1, n // 2 + 1):
            m = n - k
            for r in range(1, k + 1):
                val = sum(
                    math.comb(m - 1 + j, j) * ((-1) ** j) * math.comb(r - 1, j)
                    for j in range(min(k, r))
                )
                expected = ((-1) ** (r - 1)) * math.comb(m - 1, r - 1)
                assert val == expected
    print("  PASS: Sign-alternation identity verified for all 2 <= n <= 25, 1 <= k <= floor(n/2), 1 <= r <= k.")

    print("[3/4] Verifying strict root interlacing of S_{k,n}(x) in (-k, -1) for 2 <= n <= 20...")
    for n in range(4, 21):
        for k in range(2, n // 2 + 1):
            m = n - k
            S = sp.Poly(
                sum(sp.binomial(m - 1 + j, j) * sp.expand_func(sp.binomial(x + j, j)) for j in range(k)),
                x,
            )
            coeffs = [float(c) for c in S.all_coeffs()]
            roots = np.roots(coeffs)
            assert all(abs(rt.imag) < 1e-8 for rt in roots)
            real_roots = sorted(rt.real for rt in roots)
            assert len(real_roots) == k - 1
            for idx, rt in enumerate(real_roots):
                # idx=0 is smallest root in (-k, -(k-1)), ..., idx=k-2 in (-2, -1)
                lo = -(k - idx)
                hi = -(k - idx - 1)
                assert lo < rt < hi, f"Root {rt} not in ({lo}, {hi}) for n={n}, k={k}"
    print("  PASS: All k-1 roots of S_{k,n}(x) strictly interlace (-k, -(k-1), ..., -1) for 4 <= n <= 20.")

    print("[4/4] Verifying exact m-index(B(T_{k,n})) = max(k, n-k) in exact rational arithmetic (2 <= n <= 30)...")
    total_pairs = 0
    for n in range(2, 31):
        for k in range(1, n):
            total_pairs += 1
            target = max(k, n - k)
            c_ok = magic_coeffs_D(k, n, target)
            assert all(c >= 0 for c in c_ok), f"Not magic positive at n={n}, k={k}, sigma={target}"
            if target >= 2:
                c_bad = magic_coeffs_D(k, n, target - 1)
                assert any(c < 0 for c in c_bad), f"Unexpectedly magic positive at n={n}, k={k}, sigma={target-1}"
    print(f"  PASS: Exact m-index(B(T_{{k,n}})) = max(k, n-k) verified for all {total_pairs} pairs (2 <= n <= 30).")
    print("\nALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
