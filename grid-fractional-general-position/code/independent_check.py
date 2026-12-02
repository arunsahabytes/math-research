#!/usr/bin/env python3
"""
Independent check of the claimed formula for gp_f(P_n x P_n)  (Conjecture 5.38, CKT survey).
Written from the survey's definitions, NOT from the paper's construction.

Part A (LP, numeric, HiGHS): solve rho_f(P_n x P_n) directly as two simultaneous
        flows (FJN 2006 Sec. 2: every maximal isometric path goes corner to opposite corner,
        so it is a monotone NE path or a monotone SE path). gp_f = 2 * rho_f by LP duality.
        Compare to the conjectured closed form.
Part B (exact, Fraction): the survey's lower-bound labellings (Thm 5.36 / 5.37, with the
        survey's own k-ranges), checked to have weight <= 2 on every shortest path, by DP over
        both monotone directions. Max over allowed t must equal the closed form.
Part C (exact, Fraction): take the paper's flow f1 (imported from the paper's script), and re-check it with
        independent code: nonnegativity, conservation, rotate the EDGE flow by 90 deg and check the
        rotated flow is a valid flow between the other two corners, then coverage >= 1 on
        the union. Run for n beyond the paper script's exact range.

Usage: python -I independent_check.py <folder containing verify_fractional_gp_grid.py>   (Part A needs numpy + scipy)
"""
import sys, importlib.util
from fractions import Fraction as F

# ---------------- closed forms (from the survey statement) ----------------
def conj_even(n):
    return max(F(n*n - 2*t*(t+1)) / (F(n - t) - F(1, 2)) for t in range(0, n//2 + 1))

def survey_odd_terms(n):
    """Thm 5.37 exactly as printed in the survey (with its k ranges)."""
    if n % 4 == 1:
        m1 = (n-1)//4; m2 = (n-1)//4
    else:
        m1 = (n+1)//4; m2 = (n-3)//4
    vals = [F(n*n + 1 - 8*k*k, n - 2*k) for k in range(0, m1+1)]
    vals += [F(n*n - 1 - 8*(k*k+k), n - 2*k - 1) for k in range(0, m2+1)]
    return vals

def conj(n):
    if n % 2 == 0:
        return conj_even(n)
    # conjecture for odd n is the max of Thm 5.37 (survey ranges). Thm 5.36 is also a valid
    # lower bound for odd n; check it never beats 5.37 (otherwise the conjecture is self-inconsistent)
    a = max(survey_odd_terms(n)); b = conj_even(n)
    assert a >= b, (n, a, b)
    return a

def paper_odd_formula(n):
    return max(F(n*n + 1 - 2*t*t, n - t) for t in range(0, (n-1)//2 + 1))

# ---------------- Part A: LP ----------------
def lp_gpf(n):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix
    idx = {}
    def var(k):
        if k not in idx: idx[k] = len(idx)
        return idx[k]
    # family 1: NE edges (i,j)->(i+1,j), (i,j)->(i,j+1); source (0,0) sink (n-1,n-1)
    # family 2: SE edges (i,j)->(i+1,j), (i,j)->(i,j-1); source (0,n-1) sink (n-1,0)
    E = {1: [], 2: []}
    for i in range(n):
        for j in range(n):
            if i+1 < n: E[1].append(((i,j),(i+1,j))); E[2].append(((i,j),(i+1,j)))
            if j+1 < n: E[1].append(((i,j),(i,j+1)))
            if j-1 >= 0: E[2].append(((i,j),(i,j-1)))
    for fam in (1,2):
        for e in E[fam]: var((fam,e))
    src = {1:(0,0), 2:(0,n-1)}; snk = {1:(n-1,n-1), 2:(n-1,0)}
    N = len(idx)
    def through(fam, v):
        """list of edge vars whose sum = flow through v"""
        if v == src[fam]: return [idx[(fam,e)] for e in E[fam] if e[0]==v]
        return [idx[(fam,e)] for e in E[fam] if e[1]==v]
    Aeq = []; beq = []
    for fam in (1,2):
        for i in range(n):
            for j in range(n):
                v=(i,j)
                if v in (src[fam], snk[fam]): continue
                row = {}
                for e in E[fam]:
                    if e[1]==v: row[idx[(fam,e)]] = row.get(idx[(fam,e)],0)+1
                    if e[0]==v: row[idx[(fam,e)]] = row.get(idx[(fam,e)],0)-1
                Aeq.append(row); beq.append(0)
    Aub = []; bub = []
    for i in range(n):
        for j in range(n):
            row = {}
            for fam in (1,2):
                for k in through(fam,(i,j)): row[k] = row.get(k,0)-1
            Aub.append(row); bub.append(-1)
    def mat(rows):
        M = lil_matrix((len(rows), N))
        for r,row in enumerate(rows):
            for k,v in row.items(): M[r,k]=v
        return M.tocsr()
    c = np.zeros(N)
    for fam in (1,2):
        for k in through(fam, src[fam]): c[k] = 1
    res = linprog(c, A_ub=mat(Aub), b_ub=bub, A_eq=mat(Aeq), b_eq=beq, bounds=(0,None), method='highs')
    assert res.status == 0, res.message
    return 2*res.fun

# ---------------- Part B: exact lower-bound labellings ----------------
def max_path_weight(w, n):
    best = F(0)
    for dirs in ((1,1),(1,-1)):           # NE-monotone and SE-monotone
        dp = {}
        jr = range(n) if dirs[1]==1 else range(n-1,-1,-1)
        for i in range(n):
            for j in jr:
                p = F(0)
                if i>0: p = max(p, dp[(i-1,j)])
                pj = j - dirs[1]
                if 0 <= pj < n: p = max(p, dp[(i,pj)])
                dp[(i,j)] = p + w[i][j]
                best = max(best, dp[(i,j)])
    return best

def dist_corner(i,j,n):
    return min(i+j, i+(n-1-j), (n-1-i)+j, (n-1-i)+(n-1-j))

def labelling_even_type(n,t):
    """survey: label 0 within distance < t of a corner, 2/(2n-2t-1) elsewhere"""
    lab = F(2, 2*n-2*t-1)
    return [[F(0) if dist_corner(i,j,n) < t else lab for j in range(n)] for i in range(n)]

def best_checkerboard(n):
    """Odd n: corners zeroed to distance < t, checkerboard on the rest, label 2/(n-t).
    Built from the survey's verbal description; try both checkerboard colours and
    every t, keep only FEASIBLE ones (max path weight <= 2), return the best total."""
    best = F(0); arg=None
    for t in range(0, n):
        for col in (0,1):
            w = [[F(0)]*n for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    if dist_corner(i,j,n) >= t and (i+j) % 2 == col:
                        w[i][j] = F(2, n-t) if n-t>0 else F(0)
            if max_path_weight(w,n) <= 2:
                s = sum(map(sum,w))
                if s > best: best, arg = s, (t,col)
    return best, arg

# ---------------- Part C: re-check the paper's flow ----------------
def recheck_paper_flow(mod, n):
    t, V, gp, c1, fe, fn = mod.build_exact_flow(n)
    # edges of family 1 as dict (u->v): flow
    f1 = {}
    for (i,j),v in fe.items(): f1[((i,j),(i+1,j))] = v
    for (i,j),v in fn.items(): f1[((i,j),(i,j+1))] = v
    assert all(v >= 0 for v in f1.values()), "negative edge"
    rot = lambda p: (p[1], n-1-p[0])
    f2 = {(rot(u),rot(v)): x for (u,v),x in f1.items()}
    def check_flow(f, s, k):
        inn = {}; out = {}
        for (u,v),x in f.items():
            assert abs(u[0]-v[0])+abs(u[1]-v[1]) == 1
            out[u] = out.get(u,0)+x; inn[v] = inn.get(v,0)+x
        thr = {}
        for i in range(n):
            for j in range(n):
                p=(i,j); a=inn.get(p,0); b=out.get(p,0)
                if p==s: assert a==0; thr[p]=b
                elif p==k: assert b==0; thr[p]=a
                else: assert a==b, ("conservation", p); thr[p]=a
        assert thr[s]==thr[k]
        return thr[s], thr
    V1, c1m = check_flow(f1, (0,0), (n-1,n-1))
    V2, c2m = check_flow(f2, rot((0,0)), rot((n-1,n-1)))
    # f2 must be monotone between its corners (every edge moves away from source in both coords)
    s2 = rot((0,0))
    for (u,v) in f2:
        du = abs(u[0]-s2[0])+abs(u[1]-s2[1]); dv = abs(v[0]-s2[0])+abs(v[1]-s2[1])
        assert dv == du+1
    mincov = min(c1m[(i,j)]+c2m[(i,j)] for i in range(n) for j in range(n))
    assert mincov >= 1, ("coverage", mincov)
    return 2*(V1+V2), mincov   # gp_f upper bound = 2*rho_f <= 2*(V1+V2)

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    spec = importlib.util.spec_from_file_location("paper", sys.argv[1] + "/verify_fractional_gp_grid.py")
    paper = importlib.util.module_from_spec(spec); spec.loader.exec_module(paper)

    print("Part B0: survey odd formula (with its k ranges) == the paper's unified max over t<=(n-1)/2 ?")
    for n in range(3, 401, 2):
        assert conj(n) == paper_odd_formula(n), n
    print("  OK for odd n = 3..399")

    print("Part B: exact lower-bound labellings (built independently from the survey description), n = 3..30")
    for n in range(3, 31):
        if n % 2 == 0:
            best = F(0)
            for t in range(0, n//2+1):
                w = labelling_even_type(n,t)
                assert max_path_weight(w,n) <= 2, (n,t)
                best = max(best, sum(map(sum,w)))
        else:
            best, arg = best_checkerboard(n)
            for t in range(0,(n+1)//2):
                w = labelling_even_type(n,t); assert max_path_weight(w,n) <= 2
                best = max(best, sum(map(sum,w)))
        assert best == conj(n), (n, best, conj(n))
    print("  OK: feasible labellings reach the conjectured value for every n = 3..30")

    print("Part A: LP optimum vs conjecture")
    for n in list(range(3, 31)) + [36, 40]:
        g = lp_gpf(n); c = conj(n)
        print(f"  n={n:>2}  LP gp_f={g:.10f}  conj={float(c):.10f}  ({c})  diff={g-float(c):+.2e}")
        assert abs(g - float(c)) < 1e-7, n

    print("Part C: the paper's flow re-checked with independent code (exact)")
    for n in range(3, 81):
        ub, mc = recheck_paper_flow(paper, n)
        assert ub == conj(n), (n, ub, conj(n))
    print("  OK: the paper's flow is a valid fractional cover with 2*(V1+V2) == conj for n = 3..80")
