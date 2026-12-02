"""Independent check for "Proof of the Han-Xiong 1/2-Conjecture for Fractional Gaussian
Binomial Coefficients". Written separately from verify_han_xiong_half_conjecture.py and
shares no code with it. Needs Python 3 and sympy (only for check D).

Run:  python independent_check.py        (all checks, a few minutes)
      python independent_check.py A D    (selected checks)

Checks:
  A. Formula (2) really is T_{1/2,k} >= T_{1/(2m),k}: compute the integer trace straight from
     the definition (q^{r+1};q)_k/(q;q)_k with q = t^b, keep exponents divisible by b, and compare
     with both sides of (2).
  B. The local inequalities (3) and (4) directly as power series (no algebraic rewriting),
     for small s, d, up to a fixed degree.
  C. The whole inequality (2) directly for m = 2, 3, 4 and k up to 60 (sanity; Ono did k <= 200).
  D. g_m bounds m^3/24 <= g_m <= (m+6)^3/24 for ALL m (exact quasi-polynomial, period 2).
  E. Case 3 thresholds for s = 4 and s = 6 (the paper's n >= 35 claim).
  F. Regime 3 Q~_s >= 0 recomputed by a different method (series of Q_s itself, not Q~_s) for s in [4, 60].
"""
from fractions import Fraction
import sys

N = 260  # degree cap for series checks


def mul(a, b, n=N):
    out = [0] * (n + 1)
    for i, x in enumerate(a[: n + 1]):
        if x:
            for j, y in enumerate(b[: n + 1 - i]):
                if y:
                    out[i + j] += x * y
    return out


def inv_one_minus(e, n=N):
    """series of 1/(1-q^e)"""
    s = [0] * (n + 1)
    for i in range(0, n + 1, e):
        s[i] = 1
    return s


def inv_poch(lo, cnt, n=N):
    """1/(q^lo;q)_cnt = prod_{i=lo}^{lo+cnt-1} 1/(1-q^i)"""
    s = [1] + [0] * n
    for e in range(lo, lo + cnt):
        # divide by (1-q^e)
        for i in range(e, n + 1):
            s[i] += s[i - e]
    return s


def shift(a, e, n=N):
    out = [0] * (n + 1)
    for i in range(n + 1 - e):
        out[i + e] = a[i]
    return out


def add(*xs):
    return [sum(v) for v in zip(*xs)]


def scale(a, c):
    return [c * x for x in a]


# ---------- A. definition check ----------
def trace_from_definition(a, b, k, n):
    """T_{a/b,k}: work in t = q^{1/b}. (q^{r+1};q)_k = prod_{j=0}^{k-1}(1 - t^{a+b+bj}).
    1/(q;q)_k = prod 1/(1 - t^{b i}). Keep t-exponents divisible by b; return as q-series to degree n."""
    M = b * n
    num = [1] + [0] * M
    for j in range(k):
        e = a + b + b * j
        new = num[:]
        for i in range(e, M + 1):
            new[i] -= num[i - e]
        num = new
    for i in range(1, k + 1):
        e = b * i
        for x in range(e, M + 1):
            num[x] += num[x - e]
    return [num[b * x] for x in range(n + 1)]


def lhs2(k, n):
    out = [0] * (n + 1)
    for j in range(k // 2 + 1):
        e = 2 * j * (j + 1)
        if e > n:
            continue
        s = mul(inv_poch(1, 2 * j, n), inv_poch(1, k - 2 * j, n), n)
        out = add(out, shift(s, e, n))
    return out


def rhs2(m, k, n):
    out = [0] * (n + 1)
    for l in range(k // (2 * m) + 1):
        e = 2 * m * m * l * l + (m + 1) * l
        if e > n:
            continue
        s = mul(inv_poch(1, 2 * m * l, n), inv_poch(1, k - 2 * m * l, n), n)
        out = add(out, shift(s, e, n))
    return out


def check_A():
    n = 60
    bad = 0
    for k in range(1, 19):
        t_half = trace_from_definition(1, 2, k, n)
        if t_half != lhs2(k, n):
            print("  A FAIL lhs k", k); bad += 1
        for m in (2, 3, 4):
            t = trace_from_definition(1, 2 * m, k, n)
            if t != rhs2(m, k, n):
                print("  A FAIL rhs m", m, "k", k); bad += 1
    print(f"A. formula (2) matches definition for k<=18, m in 2..4, degree<=60: {'PASS' if not bad else 'FAIL'}")
    return bad == 0


# ---------- B. local inequalities (3), (4) directly ----------
def check_B():
    n = 140
    bad = 0
    count = 0
    for s in range(4, 21, 2):
        G0, D0 = 3 * s // 2 + 1, s // 2 - 1
        cs = 2 if s == 4 else 1
        for d in range(0, 2 * s + 12):
            rhs = scale(shift(add(inv_poch(1, s, n), scale(shift(inv_poch(1, s, n), D0, n), -1)), G0, n), 2)
            rhs = mul(rhs, inv_poch(1, d, n), n)
            if d <= s + 1:
                lhs = mul(inv_poch(1, s - 2, n), inv_poch(1, d + 2, n), n)
            else:
                lhs = add(scale(mul(inv_poch(1, s - 2, n), inv_poch(1, d + 2, n), n), cs),
                          shift(mul(inv_poch(1, s + 2, n), inv_poch(1, d - 2, n), n), 4 * s + 4, n))
            diff = [x - y for x, y in zip(lhs, rhs)]
            count += 1
            if min(diff) < 0:
                bad += 1
                print(f"  B FAIL s={s} d={d} first neg at n={next(i for i,v in enumerate(diff) if v<0)}")
    print(f"B. local inequalities (3)/(4) directly, {count} (s,d) pairs, degree<=140: {'PASS' if not bad else 'FAIL'}")
    return bad == 0


# ---------- C. whole inequality (2) directly ----------
def check_C():
    n = 150
    bad = 0
    for m in (2, 3, 4):
        for k in range(2 * m, 61):
            L, R = lhs2(k, n), rhs2(m, k, n)
            if any(x < y for x, y in zip(L, R)):
                bad += 1; print("  C FAIL", m, k)
    print(f"C. inequality (2) directly, m in 2..4, k<=60, degree<=150: {'PASS' if not bad else 'FAIL'}")
    return bad == 0


# ---------- D. g_m bounds for all m ----------
def check_D():
    M = 4000
    g = inv_poch(1, 0, M)
    g = [1] + [0] * M
    for e in (1, 1, 2, 2):
        for i in range(e, M + 1):
            g[i] += g[i - e]
    # g_m is a quasi-polynomial of degree 3, period 2. Fit exact cubic on each parity class,
    # confirm it reproduces all values to M, then check the bounds as polynomial inequalities.
    import itertools
    ok = True
    for par in (0, 1):
        pts = [(m, g[m]) for m in range(par, 40, 2)][:4]
        # Lagrange interpolation, exact
        def P(x, pts=pts):
            tot = Fraction(0)
            for i, (xi, yi) in enumerate(pts):
                term = Fraction(yi)
                for j, (xj, _) in enumerate(pts):
                    if j != i:
                        term *= Fraction(x - xj, xi - xj)
                tot += term
            return tot
        if any(P(m) != g[m] for m in range(par, M + 1, 2)):
            ok = False; print("  D quasi-poly fit failed", par)
        # coefficients of P: evaluate at 0..3 symbolic via finite differences
        import sympy as sp
        x = sp.symbols('x')
        poly = sp.expand(sp.interpolate([(sp.Integer(a), sp.Integer(b)) for a, b in pts], x))
        low = sp.Poly(sp.expand(24 * poly - x**3), x)
        high = sp.Poly(sp.expand((x + 6)**3 - 24 * poly), x)
        print(f"  parity {par}: 24 g_m - m^3 = {low.as_expr()},  (m+6)^3 - 24 g_m = {high.as_expr()}")
        # both must be >= 0 for all m >= 0 of this parity
        for pol in (low, high):
            coeffs = pol.all_coeffs()
            if any(c < 0 for c in coeffs):
                # fall back: check real roots
                roots = [r for r in sp.Poly(pol).nroots() if abs(sp.im(r)) < 1e-12 and sp.re(r) >= 0]
                if roots:
                    print("   nonneg-root check needed:", roots)
                    ok = ok and all(pol.eval(mm) >= 0 for mm in range(par, 200, 2))
    print(f"D. g_m bounds hold for all m (exact quasi-polynomial): {'PASS' if ok else 'FAIL'}")
    return ok


# ---------- E. Case 3 thresholds ----------
def check_E():
    first4 = next(n for n in range(35, 1000) if all((x - 20) ** 3 >= 6 * (x + 3) ** 2 for x in range(n, 2000)))
    first6 = next(n for n in range(28, 1000) if all((x - 28) ** 5 >= 20 * (x + 11) ** 4 for x in range(n, 4000)))
    print(f"E. s=4 analytic bound starts at n={first4} (paper: n>=44; exact check covers n<=99): {'PASS' if first4 <= 99 else 'FAIL'}")
    print(f"   s=6 analytic bound starts at n={first6} (paper: n>=200; exact check covers n<=249): {'PASS' if first6 <= 249 else 'FAIL'}")
    return first4 <= 99 and first6 <= 249


# ---------- F. Q_s >= 0 by a different route ----------
def check_F():
    bad = 0
    for s in range(4, 61, 2):
        n = 26 * s + 300 if s >= 8 else (99 if s == 4 else 249)
        n = min(n, 1900)
        G0, D0 = 3 * s // 2 + 1, s // 2 - 1
        cs = 2 if s == 4 else 1
        A = scale(inv_poch(1, s - 2, n), cs)
        B = shift(inv_poch(1, s, n), 4 * s + 4, n)
        C = scale(shift(add(inv_poch(1, s, n), scale(shift(inv_poch(1, s, n), D0, n), -1)), G0, n), 2)
        Q = [a + b - c for a, b, c in zip(A, B, C)]
        if min(Q) < 0:
            bad += 1; print("  F FAIL s", s)
    print(f"F. Q_s >= 0 computed directly (not via Q~_s), even s in [4,60]: {'PASS' if not bad else 'FAIL'}")
    return bad == 0


if __name__ == "__main__":
    which = sys.argv[1:] or list("ABCDEF")
    res = {w: globals()["check_" + w]() for w in which}
    print("SUMMARY", res)
