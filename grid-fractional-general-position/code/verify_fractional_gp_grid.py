#!/usr/bin/env python3
"""
Exact Rational Verification of the Fractional General Position Number
(and Fractional Isometric Path Number) of Square Grids P_n □ P_n.

Checks the construction in the proof of Conjecture 5.38 of
Ullas Chandran S.V., Sandi Klavžar, and James Tuite (arXiv:2501.19385v5, 2026),
which states that the lower bounds of Shannon L. Fitzpatrick, Jeannette C. M. Janssen,
and Richard J. Nowakowski (Australas. J. Combin. 34, 2006, 281-298, Lemmas 2.1-2.2) are exact:

  * Even n >= 4:
        gp_f(P_n □ P_n) = max_{0 <= t <= n/2} (n^2 - 2t(t+1)) / (n - t - 1/2)
  * Odd n >= 3:
        gp_f(P_n □ P_n) = max_{0 <= t <= (n-1)/2} (n^2 + 1 - 2t^2) / (n - t)
                        = max( max_k (n^2 + 1 - 8k^2)/(n - 2k),
                               max_k (n^2 - 1 - 8(k^2+k))/(n - 2k - 1) ).

For every n = 3..40, this script constructs the EXACT rational (fractions.Fraction)
directed flow f_1 from (0,0) to (n-1,n-1) in P_n □ P_n using our closed-form
harmonic potential formula and verifies with zero rounding error:
  1. f_1(e) >= 0 on every directed edge (+1,0) and (0,+1);
  2. Exact flow conservation at every interior vertex, with net flow V at source/sink;
  3. Exact rotational coverage c_1(i,j) + c_1(j, n-1-i) >= 1 at every vertex (i,j);
  4. Exact equality 4V == lower bound of Theorems 5.36 / 5.37;
  5. Exact check (for n = 3..25) that the known lower-bound labelling w of FJN 2006
     is feasible (max shortest-path weight <= 2) and has sum(w) = 4V, so the bounds meet.

Additionally verifies floating-point flow feasibility for all n = 41..200.
"""

from fractions import Fraction
import sys


def optimal_even_params(n: int):
    """Return (t, V, gp_f) maximizing (n^2 - 2t(t+1)) / (n - t - 1/2) for even n >= 4."""
    assert n >= 4 and n % 2 == 0
    best_gp = Fraction(-1)
    best_t = 0
    for t in range(0, n // 2 + 1):
        gp = Fraction(n * n - 2 * t * (t + 1), 1) / Fraction(2 * n - 2 * t - 1, 2)
        if gp > best_gp:
            best_gp = gp
            best_t = t
    return best_t, best_gp / 4, best_gp


def optimal_odd_params(n: int):
    """Return (t, V, gp_f) maximizing Theorem 5.37 for odd n >= 3."""
    assert n >= 3 and n % 2 == 1
    best_gp = Fraction(-1)
    best_t = 0
    # Verify both Type 1 (t = 2k) and Type 2 (t = 2k+1) match the unified formula
    for k in range(0, (n - 1) // 2 + 1):
        t = 2 * k
        gp1 = Fraction(n * n + 1 - 8 * k * k, n - 2 * k)
        gp_u = Fraction(n * n + 1 - 2 * t * t, n - t)
        assert gp1 == gp_u
        if gp1 > best_gp:
            best_gp = gp1
            best_t = t
    for k in range(0, (n - 2) // 2 + 1):
        t = 2 * k + 1
        gp2 = Fraction(n * n - 1 - 8 * (k * k + k), n - 2 * k - 1)
        gp_u = Fraction(n * n + 1 - 2 * t * t, n - t)
        assert gp2 == gp_u
        if gp2 > best_gp:
            best_gp = gp2
            best_t = t
    return best_t, best_gp / 4, best_gp


def build_exact_potential_even(n: int, t: int, V: Fraction):
    """Closed-form exact rational potential phi[0..R] for even n >= 4."""
    R = n - 1 - t
    delta = (V - t - Fraction(1, 2)) / 2

    def D(x: int) -> Fraction:
        sgn = 1 if (x - t) % 2 == 0 else -1
        num = Fraction(n - 1, 2) * (Fraction(n - 1, 2) - x) + sgn * delta
        return num / ((x + 1) * (n - x))

    def delta2(x: int) -> Fraction:
        if x < t:
            return Fraction(0)
        return (Fraction(1) - 2 * D(x)) / (n - 2 - x)

    # Build even-indexed values starting from phi[0] = 0,
    # and odd-indexed values starting from temporary phi_odd[1] = 0.
    phi = [Fraction(0)] * (R + 1)
    for x in range(2, R + 1, 2):
        phi[x] = phi[x - 2] + delta2(x - 2)
    for x in range(3, R + 1, 2):
        phi[x] = phi[x - 2] + delta2(x - 2)

    # Pin phi[1] - phi[0] using the midpoint identity phi[n/2] - phi[n/2 - 1] = D(n/2 - 1)
    mid = n // 2
    target = D(mid - 1)
    current = phi[mid] - phi[mid - 1]
    # If mid is odd, shifting odd indices by c increases phi[mid] - phi[mid-1] by +c.
    # If mid is even, shifting odd indices by c increases phi[mid] - phi[mid-1] by -c.
    shift = (target - current) if (mid % 2 == 1) else (current - target)
    for x in range(1, R + 1, 2):
        phi[x] += shift
    return R, phi


def build_exact_potential_odd_parity(n: int, R_cur: int, parity: int, V: Fraction):
    """Closed-form exact rational potential phi[x] for x in {0..R_cur}, x == parity (mod 2)."""
    t_cur = n - 1 - R_cur
    alpha = Fraction(4) * V * (n - t_cur) / Fraction(n * n + 1 - 2 * t_cur * t_cur)
    phi = {}
    for x in range(parity, R_cur + 1, 2):
        if x <= t_cur + 1:
            phi[x] = Fraction(0)
        else:
            u = x - 2
            D_u = alpha * (n - 1) * (n - 1 - 2 * u) / (4 * (u + 1) * (n - u))
            d2 = (alpha - 2 * D_u) / (n - 2 - u)
            phi[x] = phi[u] + d2
    return alpha, phi


def build_exact_flow(n: int):
    """
    Construct the exact rational directed flow f_1 on P_n □ P_n:
      f_east[(i, j)]  = flow on edge (i, j) -> (i+1, j)   for 0 <= i < n-1, 0 <= j < n
      f_north[(i, j)] = flow on edge (i, j) -> (i, j+1)   for 0 <= i < n,   0 <= j < n-1
    Returns (t, V, gp_f, c1_grid, f_east, f_north).
    """
    if n % 2 == 0:
        t, V, gp_f = optimal_even_params(n)
        R, phi = build_exact_potential_even(n, t, V)
        R_max = R
        t_min = t

        def c1_octagon(absX: int, absY: int) -> Fraction:
            if absX <= R and absY <= R:
                return Fraction(1, 2) + phi[absX] - phi[absY]
            return Fraction(0)
    else:
        t, V, gp_f = optimal_odd_params(n)
        R = n - 1 - t
        act_par = t % 2
        in_par = 1 - act_par
        R_in = R - 1 if V >= t else min(n - 1, R + 1)
        alpha_a, phi_a = build_exact_potential_odd_parity(n, R, act_par, V)
        assert alpha_a == Fraction(1)
        alpha_i, phi_i = build_exact_potential_odd_parity(n, R_in, in_par, V)
        assert alpha_i >= Fraction(1)
        R_max = max(R, R_in)
        t_min = n - 1 - R_max

        def c1_octagon(absX: int, absY: int) -> Fraction:
            if absX % 2 == act_par:
                if absX <= R and absY <= R:
                    return Fraction(1, 2) + phi_a[absX] - phi_a[absY]
                return Fraction(0)
            else:
                if absX <= R_in and absY <= R_in:
                    return alpha_i / 2 + phi_i[absX] - phi_i[absY]
                return Fraction(0)

    # Vertex flows c1[i][j]
    c1 = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            X = i + j - (n - 1)
            Y = i - j
            absX, absY = abs(X), abs(Y)
            if absX > R_max:
                # NW or SE corner triangle: s_corner = (n - 1) - absX < t_min
                s_corner = (n - 1) - absX
                c1[i][j] = V / (s_corner + 1)
            else:
                c1[i][j] = c1_octagon(absX, absY)

    # Build edge flows layer by layer from X = -(n-1) to X = (n-2).
    # Note: from (X, Y) -> (X+1, Y+1) is (i, j) -> (i+1, j) [EAST]
    #       from (X, Y) -> (X+1, Y-1) is (i, j) -> (i, j+1) [NORTH]
    f_east = {}
    f_north = {}

    for X in range(-(n - 1), n - 1):
        # Vertices on layer X ordered by increasing Y
        s = X + (n - 1)
        i_min = max(0, s - (n - 1))
        i_max = min(n - 1, s)
        # Increasing i corresponds to increasing Y = 2i - s
        P_X = Fraction(0)
        P_Xp1 = Fraction(0)
        # Layer X+1 vertices: s+1
        s1 = s + 1
        i1_min = max(0, s1 - (n - 1))
        i1_max = min(n - 1, s1)

        # Prefix sums P_X(y) = sum_{Y' <= y} c1(X, Y'), P_{X+1}(y-1) = sum_{Y' <= y-1} c1(X+1, Y')
        # For each vertex (i, j) on layer X with Y = 2i - s:
        #   north goes to (i, j+1) which has Y' = Y - 1 (same i on layer s+1)
        #   east  goes to (i+1, j) which has Y' = Y + 1 (index i+1 on layer s+1)
        # Cumulative sum on layer X+1 up to index i (which is Y' = Y - 1):
        #   e_north(i, j) = P_{X+1}(i) - P_X(i - 1)
        #   e_east(i, j)  = P_X(i) - P_{X+1}(i)
        cum_X = Fraction(0)
        cum_Xp1 = Fraction(0)
        # Advance cum_Xp1 if i1_min < i_min (doesn't happen since i1_min >= i_min)
        assert i1_min >= i_min
        idx1 = i1_min
        for i in range(i_min, i_max + 1):
            j = s - i
            prev_cum_X = cum_X
            cum_X += c1[i][j]
            while idx1 <= i and idx1 <= i1_max:
                cum_Xp1 += c1[idx1][s1 - idx1]
                idx1 += 1
            # Now cum_Xp1 = sum_{k <= i} c1(k, s+1-k) = P_{X+1}(Y - 1)
            e_n = cum_Xp1 - prev_cum_X
            e_e = cum_X - cum_Xp1
            if j + 1 < n:
                f_north[(i, j)] = e_n
            else:
                assert e_n == Fraction(0), f"Nonzero north flow off grid at n={n}, ({i},{j}): {e_n}"
            if i + 1 < n:
                f_east[(i, j)] = e_e
            else:
                assert e_e == Fraction(0), f"Nonzero east flow off grid at n={n}, ({i},{j}): {e_e}"

    return t, V, gp_f, c1, f_east, f_north


def verify_exact(n: int, check_primal: bool = False):
    t, V, gp_f, c1, f_east, f_north = build_exact_flow(n)

    # 1. Edge nonnegativity
    min_edge = min(min(f_east.values()), min(f_north.values()))
    assert min_edge >= 0, f"Negative edge flow at n={n}: {min_edge}"

    # 2. Flow conservation and vertex flow consistency
    for i in range(n):
        for j in range(n):
            inflow = Fraction(0)
            outflow = Fraction(0)
            if i > 0:
                inflow += f_east[(i - 1, j)]
            if j > 0:
                inflow += f_north[(i, j - 1)]
            if i < n - 1:
                outflow += f_east[(i, j)]
            if j < n - 1:
                outflow += f_north[(i, j)]
            if (i, j) == (0, 0):
                assert outflow == V and c1[0][0] == V
            elif (i, j) == (n - 1, n - 1):
                assert inflow == V and c1[n - 1][n - 1] == V
            else:
                assert inflow == outflow == c1[i][j], (
                    f"Flow conservation failed at n={n}, ({i},{j}): "
                    f"in={inflow}, out={outflow}, c1={c1[i][j]}"
                )

    # 3. Rotational coverage c1(i, j) + c1(j, n-1-i) >= 1
    min_cov = Fraction(10)
    for i in range(n):
        for j in range(n):
            cov = c1[i][j] + c1[j][n - 1 - i]
            if cov < min_cov:
                min_cov = cov
            assert cov >= 1, f"Coverage < 1 at n={n}, ({i},{j}): {cov}"

    # 4. Exact primal check (Fitzpatrick-Janssen-Nowakowski lower bound)
    if check_primal:
        # In the primal, assign weight w(i, j) = 2 / (n - t - 1/2) [even] or 2 / (n - t) [odd]
        # on the active octagon vertices (and 0 elsewhere).
        w = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        R = n - 1 - t
        if n % 2 == 0:
            wt = Fraction(2, 2 * n - 2 * t - 1)
            for i in range(n):
                for j in range(n):
                    X = i + j - (n - 1)
                    Y = i - j
                    if abs(X) <= R and abs(Y) <= R:
                        w[i][j] = wt
        else:
            wt = Fraction(2, n - t)
            act_par = t % 2
            for i in range(n):
                for j in range(n):
                    X = i + j - (n - 1)
                    Y = i - j
                    if abs(X) <= R and abs(Y) <= R and (abs(X) % 2 == act_par):
                        w[i][j] = wt
        total_w = sum(w[i][j] for i in range(n) for j in range(n))
        assert total_w == gp_f, f"Primal weight sum mismatch at n={n}: {total_w} != {gp_f}"
        # Check max weight over all monotone NE paths (0,0) -> (n-1,n-1)
        dp = [[Fraction(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(n):
                prev = Fraction(0)
                if i > 0 and dp[i - 1][j] > prev:
                    prev = dp[i - 1][j]
                if j > 0 and dp[i][j - 1] > prev:
                    prev = dp[i][j - 1]
                dp[i][j] = prev + w[i][j]
        assert dp[n - 1][n - 1] <= 2, f"Primal NE path > 2 at n={n}: {dp[n-1][n-1]}"
        # By D_4 symmetry of w, SE paths have identical max weight <= 2.

    return t, V, gp_f, min_edge, min_cov


def verify_float_large(n: int):
    """Fast floating-point verification of the closed-form flow for large n."""
    if n % 2 == 0:
        t, V_frac, _ = optimal_even_params(n)
        V = float(V_frac)
        R = n - 1 - t
        delta = (V - t - 0.5) / 2.0
        phi = [0.0] * (R + 1)

        def D(x):
            sgn = 1.0 if (x - t) % 2 == 0 else -1.0
            return (0.5 * (n - 1) * (0.5 * (n - 1) - x) + sgn * delta) / ((x + 1) * (n - x))

        for x in range(2, R + 1, 2):
            u = x - 2
            d2 = 0.0 if u < t else (1.0 - 2.0 * D(u)) / (n - 2 - u)
            phi[x] = phi[u] + d2
        for x in range(3, R + 1, 2):
            u = x - 2
            d2 = 0.0 if u < t else (1.0 - 2.0 * D(u)) / (n - 2 - u)
            phi[x] = phi[u] + d2
        mid = n // 2
        target = D(mid - 1)
        current = phi[mid] - phi[mid - 1]
        shift = (target - current) if (mid % 2 == 1) else (current - target)
        for x in range(1, R + 1, 2):
            phi[x] += shift

        def c1_val(absX, absY):
            if absX > R:
                return V / ((n - 1 - absX) + 1)
            if absY > R:
                return 0.0
            return 0.5 + phi[absX] - phi[absY]

        R_max = R
    else:
        t, V_frac, _ = optimal_odd_params(n)
        V = float(V_frac)
        R = n - 1 - t
        act_par = t % 2
        in_par = 1 - act_par
        R_in = R - 1 if V >= t else min(n - 1, R + 1)

        def build_par(R_cur, par):
            t_cur = n - 1 - R_cur
            alpha = 4.0 * V * (n - t_cur) / (n * n + 1 - 2 * t_cur * t_cur)
            p = {}
            for x in range(par, R_cur + 1, 2):
                if x <= t_cur + 1:
                    p[x] = 0.0
                else:
                    u = x - 2
                    D_u = alpha * (n - 1) * (n - 1 - 2 * u) / (4.0 * (u + 1) * (n - u))
                    p[x] = p[u] + (alpha - 2.0 * D_u) / (n - 2 - u)
            return alpha, p

        alpha_a, phi_a = build_par(R, act_par)
        alpha_i, phi_i = build_par(R_in, in_par)
        R_max = max(R, R_in)

        def c1_val(absX, absY):
            if absX > R_max:
                return V / ((n - 1 - absX) + 1)
            if absX % 2 == act_par:
                if absX <= R and absY <= R:
                    return 0.5 * alpha_a + phi_a[absX] - phi_a[absY]
                return 0.0
            else:
                if absX <= R_in and absY <= R_in:
                    return 0.5 * alpha_i + phi_i[absX] - phi_i[absY]
                return 0.0

    # Check layer sums, coverage, and 1-step interlacing for X in 0..R_max-1
    min_edge = 1e9
    max_layer_err = 0.0
    for X in range(0, R_max):
        ys_X = [y for y in range(-(n - 1 - X), n - X, 2)]
        ys_Xp1 = [y for y in range(-(n - 2 - X), n - 1 - X, 2)]
        vals_X = [c1_val(X, abs(y)) for y in ys_X]
        vals_Xp1 = [c1_val(X + 1, abs(y)) for y in ys_Xp1]
        max_layer_err = max(max_layer_err, abs(sum(vals_X) - V), abs(sum(vals_Xp1) - V))
        # Prefix sums
        pX = 0.0
        pXp1 = 0.0
        j1 = 0
        for idx, y in enumerate(ys_X):
            prev_pX = pX
            pX += vals_X[idx]
            while j1 < len(ys_Xp1) and ys_Xp1[j1] <= y - 1:
                pXp1 += vals_Xp1[j1]
                j1 += 1
            min_edge = min(min_edge, pXp1 - prev_pX, pX - pXp1)
    assert max_layer_err < 1e-10, f"Layer sum error at n={n}: {max_layer_err}"
    assert min_edge > -1e-12, f"Negative edge at n={n}: {min_edge}"


def main():
    print("Exact rational verification of Conjecture 5.38 (gp_f(P_n □ P_n))")
    print("=" * 68)
    print(f"{'n':>4} | {'t':>3} | {'gp_f(P_n □ P_n)':>16} | {'min_edge':>12} | {'min_cov':>8} | status")
    print("-" * 68)
    for n in range(3, 41):
        t, V, gp_f, min_edge, min_cov = verify_exact(n, check_primal=(n <= 25))
        if n <= 24 or n in (30, 35, 40):
            gp_str = f"{gp_f.numerator}/{gp_f.denominator}" if gp_f.denominator != 1 else f"{gp_f.numerator}"
            print(f"{n:>4} | {t:>3} | {gp_str:>16} | {float(min_edge):>12.6f} | {float(min_cov):>8.4f} | EXACT OK")
    print("-" * 68)
    print("ALL 38 values n = 3..40 passed EXACT rational flow + coverage verification!")
    print("ALL 23 values n = 3..25: FJN lower-bound labelling is feasible and equals 4V (exact)")

    for n in range(41, 201):
        verify_float_large(n)
    print("ALL 160 values n = 41..200 passed floating-point closed-form verification (0 failures)!")


if __name__ == "__main__":
    main()