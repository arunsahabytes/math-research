"""Independent check: m-index of the minimal matroid base polytope = max(k, n-k).

Written separately from verify_minimal_matroid_m_index.py. Exact rational arithmetic only (fractions), standard library.

A. The Ehrhart formula D_{k,n} itself: build T_{k,n} from scratch as a graphic matroid
   (a (k+1)-cycle with one edge replaced by n-k parallel edges: rank k, k(n-k)+1 bases,
   connected), count lattice points of t*B(T_{k,n}) directly from the rank inequalities
   (matroid base polytopes are integral, so these are the lattice points), and compare
   with the closed formula for t = 0..n (enough points to fix a degree n-1 polynomial).
B. Magic coefficients: f(x) = sum c_i x^i (x+1)^(d-i)  <=>  (1-t)^d f(t/(1-t)) = sum c_i t^i.
   For every 2 <= n <= N, 1 <= k <= n-1, check all c_i >= 0 at sigma = max(k, n-k)
   and some c_i < 0 at sigma = max(k, n-k) - 1 (when that is >= 1).
C. The sign pattern used in the root lemma: S_{k,n}(-r) = (-1)^(r-1) C(m-1, r-1), r = 1..k.
"""
from fractions import Fraction as Fr
from itertools import combinations, product
from math import comb, factorial
import sys

# ---------- polynomial helpers (lists of Fractions, index = power) ----------
def pmul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out

def padd(a, b):
    out = [Fr(0)] * max(len(a), len(b))
    for i, x in enumerate(a): out[i] += x
    for i, x in enumerate(b): out[i] += x
    return out

def pscale(a, c):
    return [x * c for x in a]

def peval(a, x):
    return sum(c * x ** i for i, c in enumerate(a))

def binom_poly(shift, j):
    """C(x + shift, j) as a polynomial in x."""
    p = [Fr(1)]
    for i in range(j):
        p = pmul(p, [Fr(shift - i), Fr(1)])
    return pscale(p, Fr(1, factorial(j)))

def D_poly(k, n):
    m = n - k
    Q = binom_poly(m, m)
    S = [Fr(0)]
    for j in range(k):
        S = padd(S, pscale(binom_poly(j, j), comb(m - 1 + j, j)))
    return pscale(pmul(Q, S), Fr(1, comb(n - 1, k - 1))), S

def magic_coeffs(f):
    """c_i with f(x) = sum c_i x^i (x+1)^(d-i), d = deg f."""
    while len(f) > 1 and f[-1] == 0:
        f = f[:-1]
    d = len(f) - 1
    total = [Fr(0)]
    for i, a in enumerate(f):
        if a:
            # x^i -> t^i (1-t)^(d-i) after multiplying by (1-t)^d
            term = [Fr(0)] * i + [Fr(1)]
            for _ in range(d - i):
                term = pmul(term, [Fr(1), Fr(-1)])
            total = padd(total, pscale(term, a))
    return total[: d + 1]

def dilate(f, s):
    return [c * Fr(s) ** i for i, c in enumerate(f)]

# ---------- A: lattice-point count from the matroid itself ----------
def rank_fn(k, n):
    m = n - k
    simple = list(range(k))          # edges of the cycle path
    par = list(range(k, n))          # parallel class
    def r(A):
        s = sum(1 for e in A if e < k)
        p = 1 if any(e >= k for e in A) else 0
        # graphic rank in the (k+1)-cycle: the cycle has k+1 edge classes; rank = #classes used, minus 1 if all used
        used = s + p
        return used - 1 if used == k + 1 else used
    return r

def count_points(k, n, t):
    r = rank_fn(k, n)
    subsets = [A for size in range(1, n) for A in combinations(range(n), size)]
    caps = [(A, t * r(A)) for A in subsets]
    cnt = 0
    for x in product(range(t + 1), repeat=n):
        if sum(x) != t * k:
            continue
        if all(sum(x[e] for e in A) <= c for A, c in caps):
            cnt += 1
    return cnt

def check_formula(nmax):
    bad = 0
    for n in range(2, nmax + 1):
        for k in range(1, n):
            r = rank_fn(k, n)
            nb = sum(1 for B in combinations(range(n), k) if r(B) == k)
            assert nb == k * (n - k) + 1, (k, n, nb)
            D, _ = D_poly(k, n)
            for t in range(0, n + 1):
                if count_points(k, n, t) != peval(D, t):
                    bad += 1
                    print('FORMULA MISMATCH', k, n, t)
    return bad

# ---------- B, C ----------
def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    nform = int(sys.argv[2]) if len(sys.argv) > 2 else 7
    bad = check_formula(nform)
    print(f'A. Formula vs direct lattice-point count of t*B(T_k,n), all 2<=n<={nform}, all k, t=0..n: '
          f'{"ALL MATCH" if not bad else str(bad) + " MISMATCHES"} (and #bases = k(n-k)+1 each time)')
    pairs = fails = 0
    for n in range(2, N + 1):
        for k in range(1, n):
            D, S = D_poly(k, n)
            sig = max(k, n - k)
            ok_at = all(c >= 0 for c in magic_coeffs(dilate(D, sig)))
            below_neg = True
            if sig - 1 >= 1:
                below_neg = any(c < 0 for c in magic_coeffs(dilate(D, sig - 1)))
            # C: sign pattern (only meaningful for k <= n/2)
            sign_ok = True
            if k <= n // 2:
                m = n - k
                for rr in range(1, k + 1):
                    if peval(S, Fr(-rr)) != (-1) ** (rr - 1) * comb(m - 1, rr - 1):
                        sign_ok = False
            pairs += 1
            if not (ok_at and below_neg and sign_ok):
                fails += 1
                print('FAIL', k, n, ok_at, below_neg, sign_ok)
    print(f'B+C. m-index = max(k,n-k) and sign identity: {pairs} pairs (2<=n<={N}), {fails} failures')
    print('VERDICT:', 'ALL PASS' if not bad and not fails else 'PROBLEMS FOUND')

if __name__ == '__main__':
    main()
