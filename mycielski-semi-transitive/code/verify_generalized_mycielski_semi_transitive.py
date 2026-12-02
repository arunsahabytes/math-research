#!/usr/bin/env python3
"""
Independent verification script for the complete proof of Conjecture 8 of
S. Kitaev and A. Pyatkin (Discuss. Math. Graph Theory 45(4), 2025, 1157-1162):

    For every integer t >= 1 and every finite simple graph G,
    the generalized Mycielski graph mu_t(G) is semi-transitive
    if and only if G is bipartite.

Verifies:
  1. Lemma 1 (Square-Diamond Parity Lemma) exhaustively on all 16 orientations
     of C_4 and all 32 orientations of K_4 - e.
  2. Structural hypotheses and telescoping layer-product identity
     +1 = P_1 = P_2 = ... = P_t = (-1)^n = -1 on mu_t(C_{2k+1}) for all
     k in {1, 2, 3, 4} and t in {1, 2, 3, 4, 5}.
  3. Direct exhaustive backtracking search confirming NO semi-transitive
     orientation exists for mu_t(C_3) (t=1..4), mu_t(C_5) (t=1..3), and mu_1(C_7).
  4. Explicit semi-transitive orientation for mu_t(G) on bipartite graphs G
     (P_4, C_4, C_6, K_{2,3}, K_{3,3}) for t=1..3, checking acyclicity and
     shortcut-freeness directly from the definition.
"""

import itertools


def build_generalized_mycielski(n, edges, t):
    """Build mu_t(G) where G has vertices 0..n-1 and undirected edge list `edges`.
    Vertices:
      j*n + i  for layer j in 0..t, vertex i in 0..n-1
      (t+1)*n  for the apex vertex x.
    """
    N = (t + 1) * n + 1
    x = (t + 1) * n
    adj = [set() for _ in range(N)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
        for j in range(1, t + 1):
            a1, b1 = (j - 1) * n + u, j * n + v
            a2, b2 = (j - 1) * n + v, j * n + u
            adj[a1].add(b1)
            adj[b1].add(a1)
            adj[a2].add(b2)
            adj[b2].add(a2)
    for v in range(n):
        vt = t * n + v
        adj[vt].add(x)
        adj[x].add(vt)
    return N, adj


def is_semi_transitive_orientation(n, adj, out):
    """Directly verify from definition whether directed graph (n, out) on
    underlying undirected graph (n, adj) is acyclic and shortcut-free."""
    # 1. Acyclicity via Kahn's algorithm
    indeg = [0] * n
    for u in range(n):
        for v in out[u]:
            indeg[v] += 1
    q = [u for u in range(n) if indeg[u] == 0]
    visited = 0
    while q:
        u = q.pop()
        visited += 1
        for v in out[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    if visited < n:
        return False

    # 2. Shortcut-freeness: no directed path v_0 -> v_1 -> ... -> v_k (k >= 2)
    #    with v_0 -> v_k whose vertex set fails to induce a clique.
    def dfs(path):
        u = path[-1]
        if len(path) >= 3 and u in out[path[0]]:
            for i in range(len(path)):
                for j in range(i + 1, len(path)):
                    if path[j] not in adj[path[i]]:
                        return False
        for w in out[u]:
            if w not in path:
                if not dfs(path + [w]):
                    return False
        return True

    for start in range(n):
        if not dfs([start]):
            return False
    return True


def verify_lemma_1():
    """Exhaustively check Lemma 1 on induced C_4 and induced diamond K_4 - bd."""
    # Induced C_4: a=0, b=1, c=2, d=3; edges ab, bc, ad, dc; non-edges ac, bd
    edges_c4 = [(0, 1), (1, 2), (0, 3), (3, 2)]
    adj_c4 = [{1, 3}, {0, 2}, {1, 3}, {0, 2}]
    c4_valid = 0
    for dirs in itertools.product([1, -1], repeat=4):
        out = [set() for _ in range(4)]
        for (u, v), s in zip(edges_c4, dirs):
            if s == 1:
                out[u].add(v)
            else:
                out[v].add(u)
        if is_semi_transitive_orientation(4, adj_c4, out):
            c4_valid += 1
            assert dirs[0] * dirs[1] == dirs[2] * dirs[3], f"C4 violation: {dirs}"
    assert c4_valid == 6, f"Expected 6 valid orientations of C4, got {c4_valid}"

    # Induced diamond K_4 - bd: a=0, b=1, c=2, d=3; edges ab, bc, ad, dc, ac; non-edge bd
    edges_dia = [(0, 1), (1, 2), (0, 3), (3, 2), (0, 2)]
    adj_dia = [{1, 2, 3}, {0, 2}, {0, 1, 3}, {0, 2}]
    dia_valid = 0
    for dirs in itertools.product([1, -1], repeat=5):
        out = [set() for _ in range(4)]
        for (u, v), s in zip(edges_dia, dirs):
            if s == 1:
                out[u].add(v)
            else:
                out[v].add(u)
        if is_semi_transitive_orientation(4, adj_dia, out):
            dia_valid += 1
            assert dirs[0] * dirs[1] == dirs[2] * dirs[3], f"Diamond violation: {dirs}"
    assert dia_valid == 10, f"Expected 10 valid orientations of K4-e, got {dia_valid}"
    print(f"[PASS] Lemma 1 verified: C_4 ({c4_valid}/16 valid) and K_4-e ({dia_valid}/32 valid) all satisfy sigma(a,b)sigma(b,c) = sigma(a,d)sigma(d,c).")


def verify_telescoping_structure():
    """Verify every Q_{i,j} satisfies Lemma 1 hypotheses and that edge multiplicities
    in the telescoping product identity match exactly."""
    for k in [1, 2, 3, 4]:
        n = 2 * k + 1
        c_edges = [(i, (i + 1) % n) for i in range(n)]
        for t in [1, 2, 3, 4, 5]:
            N, adj = build_generalized_mycielski(n, c_edges, t)
            x = (t + 1) * n
            # Check bottom Q_{i,0}: a=(i-1,0), b=(i,0), c=(i+1,0), d=(i,1)
            lhs_bottom = []
            rhs_bottom = []
            for i in range(n):
                a, b, c, d = (i - 1) % n, i, (i + 1) % n, n + i
                assert len({a, b, c, d}) == 4
                assert b in adj[a] and c in adj[b] and d in adj[a] and c in adj[d]
                assert d not in adj[b]
                lhs_bottom.extend([(a, b), (b, c)])
                rhs_bottom.extend([(a, d), (d, c)])
            # Every directed edge (i,0)->(i+1,0) appears twice in lhs_bottom -> product +1
            from collections import Counter
            c_lhs = Counter(lhs_bottom)
            assert all(cnt == 2 for cnt in c_lhs.values()) and len(c_lhs) == n

            # Check middle Q_{i,j} for j = 1..t-1:
            # a=(i-1,j), b=(i,j-1), c=(i+1,j), d=(i,j+1)
            prev_rhs = Counter(rhs_bottom)
            for j in range(1, t):
                lhs_mid = []
                rhs_mid = []
                for i in range(n):
                    a = j * n + (i - 1) % n
                    b = (j - 1) * n + i
                    c = j * n + (i + 1) % n
                    d = (j + 1) * n + i
                    assert len({a, b, c, d}) == 4
                    assert b in adj[a] and c in adj[b] and d in adj[a] and c in adj[d]
                    assert d not in adj[b]
                    lhs_mid.extend([(a, b), (b, c)])
                    rhs_mid.extend([(a, d), (d, c)])
                assert Counter(lhs_mid) == prev_rhs, f"Mismatch at n={n}, t={t}, j={j}"
                prev_rhs = Counter(rhs_mid)

            # Check top Q_{i,t}: a=(i-1,t), b=(i,t-1), c=(i+1,t), d=x
            lhs_top = []
            rhs_top = []
            for i in range(n):
                a = t * n + (i - 1) % n
                b = (t - 1) * n + i
                c = t * n + (i + 1) % n
                d = x
                assert len({a, b, c, d}) == 4
                assert b in adj[a] and c in adj[b] and d in adj[a] and c in adj[d]
                assert d not in adj[b]
                lhs_top.extend([(a, b), (b, c)])
                rhs_top.extend([(a, d), (d, c)])
            assert Counter(lhs_top) == prev_rhs, f"Top mismatch at n={n}, t={t}"
            # Verify rhs_top consists of exact pairs ((i,t), x) and (x, (i,t)) -> product (-1)^n = -1
            c_top = Counter(rhs_top)
            for i in range(n):
                vt = t * n + i
                assert c_top[(vt, x)] == 1 and c_top[(x, vt)] == 1
            assert len(c_top) == 2 * n
    print("[PASS] Telescoping 4-cycle/diamond structure verified for all n in {3,5,7,9} and t in {1,2,3,4,5}.")


def has_semi_transitive_orientation_exact(N, adj, triangle_free=False):
    """Exact backtracking solver testing whether (N, adj) has ANY semi-transitive
    orientation with vertex x = N-1 fixed as a source (WLOG by Halldorsson-Kitaev-Pyatkin 2016)."""
    x = N - 1
    adj_mask = [0] * N
    for u in range(N):
        for v in adj[u]:
            adj_mask[u] |= (1 << v)

    out_m = [0] * N
    in_m = [0] * N
    for v in adj[x]:
        out_m[x] |= (1 << v)
        in_m[v] |= (1 << x)

    rem_edges = []
    for u in range(N - 1):
        for v in sorted(adj[u]):
            if u < v < x:
                rem_edges.append((u, v))
    rem_edges.reverse()  # top layers first for fast pruning
    m = len(rem_edges)

    def reaches(s, target):
        vis = 1 << s
        st = [s]
        while st:
            c = st.pop()
            nxt = out_m[c] & ~vis
            if nxt & (1 << target):
                return True
            while nxt:
                lsb = nxt & -nxt
                vis |= lsb
                st.append(lsb.bit_length() - 1)
                nxt ^= lsb
        return False

    def bad_tf(u, v):
        if reaches(v, u):
            return True
        out_m[u] ^= (1 << v)
        if reaches(u, v):
            out_m[u] ^= (1 << v)
            return True
        out_m[u] ^= (1 << v)
        anc = 1 << u
        st = [u]
        while st:
            c = st.pop()
            im = in_m[c] & ~anc
            while im:
                lsb = im & -im
                anc |= lsb
                st.append(lsb.bit_length() - 1)
                im ^= lsb
        desc = 1 << v
        st = [v]
        while st:
            c = st.pop()
            om = out_m[c] & ~desc
            while om:
                lsb = om & -om
                desc |= lsb
                st.append(lsb.bit_length() - 1)
                om ^= lsb
        tmp = anc
        while tmp:
            lsb = tmp & -tmp
            a = lsb.bit_length() - 1
            tmp ^= lsb
            hits = out_m[a] & desc
            if a == u:
                hits &= ~(1 << v)
            if hits:
                return True
        return False

    def bad_general(u, v):
        if reaches(v, u):
            return True
        # Check shortcut with u -> v as shortcutting edge
        def dfs_uv(curr, pmask, is_cl):
            if curr == v:
                return not is_cl
            om = out_m[curr]
            if curr == u:
                om &= ~(1 << v)
            while om:
                lsb = om & -om
                w = lsb.bit_length() - 1
                om ^= lsb
                if not (pmask & lsb):
                    if dfs_uv(w, pmask | lsb, is_cl and ((adj_mask[w] & pmask) == pmask)):
                        return True
            return False
        if dfs_uv(u, 1 << u, True):
            return True
        # Check shortcut with u -> v as internal edge
        anc = {u}
        st = [u]
        while st:
            c = st.pop()
            im = in_m[c]
            while im:
                lsb = im & -im
                w = lsb.bit_length() - 1
                im ^= lsb
                if w not in anc:
                    anc.add(w)
                    st.append(w)
        desc = {v}
        st = [v]
        while st:
            c = st.pop()
            om = out_m[c]
            while om:
                lsb = om & -om
                w = lsb.bit_length() - 1
                om ^= lsb
                if w not in desc:
                    desc.add(w)
                    st.append(w)
        for a in anc:
            for b in desc:
                if a == u and b == v:
                    continue
                if out_m[a] & (1 << b):
                    def dfs_ab(curr, phase, pmask, is_cl):
                        if phase == 0:
                            if curr == u:
                                return dfs_ab(v, 1, pmask | (1 << v), is_cl and ((adj_mask[v] & pmask) == pmask))
                            om = out_m[curr]
                            while om:
                                lsb = om & -om
                                w = lsb.bit_length() - 1
                                om ^= lsb
                                if w in anc and not (pmask & lsb):
                                    if dfs_ab(w, 0, pmask | lsb, is_cl and ((adj_mask[w] & pmask) == pmask)):
                                        return True
                            return False
                        else:
                            if curr == b:
                                return not is_cl
                            om = out_m[curr]
                            while om:
                                lsb = om & -om
                                w = lsb.bit_length() - 1
                                om ^= lsb
                                if w in desc and not (pmask & lsb):
                                    if dfs_ab(w, 1, pmask | lsb, is_cl and ((adj_mask[w] & pmask) == pmask)):
                                        return True
                            return False
                    if dfs_ab(a, 0, 1 << a, True):
                        return True
        return False

    bad_fn = bad_tf if triangle_free else bad_general

    def solve(idx):
        if idx == m:
            return True
        u, v = rem_edges[idx]
        out_m[u] |= (1 << v)
        in_m[v] |= (1 << u)
        if not bad_fn(u, v):
            if solve(idx + 1):
                return True
        out_m[u] ^= (1 << v)
        in_m[v] ^= (1 << u)

        out_m[v] |= (1 << u)
        in_m[u] |= (1 << v)
        if not bad_fn(v, u):
            if solve(idx + 1):
                return True
        out_m[v] ^= (1 << u)
        in_m[u] ^= (1 << v)
        return False

    return solve(0)


def verify_non_semi_transitivity_exact():
    """Independently confirm via exact search that mu_t(C_n) is not semi-transitive."""
    cases = [
        (3, 1, False), (3, 2, False), (3, 3, False), (3, 4, False),
        (5, 1, True), (5, 2, True), (5, 3, True),
        (7, 1, True),
    ]
    for n, t, tf in cases:
        edges = [(i, (i + 1) % n) for i in range(n)]
        N, adj = build_generalized_mycielski(n, edges, t)
        res = has_semi_transitive_orientation_exact(N, adj, triangle_free=tf)
        assert res is False, f"Unexpected semi-transitive orientation for mu_{t}(C_{n})!"
        print(f"[PASS] Exact search confirms mu_{t}(C_{n}) (|V|={N}) is NOT semi-transitive.")


def verify_bipartite_construction():
    """Verify the explicit 3-coloring semi-transitive orientation for bipartite G."""
    bipartite_graphs = [
        ("P_4", 4, [(0, 1), (1, 2), (2, 3)], [0, 1, 0, 1]),
        ("C_4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], [0, 1, 0, 1]),
        ("C_6", 6, [(i, (i + 1) % 6) for i in range(6)], [0, 1, 0, 1, 0, 1]),
        ("K_{2,3}", 5, [(a, b) for a in range(2) for b in range(2, 5)], [0, 0, 1, 1, 1]),
        ("K_{3,3}", 6, [(a, b) for a in range(3) for b in range(3, 6)], [0, 0, 0, 1, 1, 1]),
    ]
    for name, n, edges, part in bipartite_graphs:
        for t in [1, 2, 3]:
            N, adj = build_generalized_mycielski(n, edges, t)
            x = N - 1
            # Color class: 0 for A-vertices across all layers, 1 for B-vertices, 2 for x
            col = [part[v % n] for v in range(N - 1)] + [2]
            out = [set() for _ in range(N)]
            for u in range(N):
                for v in adj[u]:
                    assert col[u] != col[v], f"Improper 3-coloring on mu_{t}({name})"
                    if col[u] < col[v]:
                        out[u].add(v)
            assert is_semi_transitive_orientation(N, adj, out), f"Failed semi-transitivity on mu_{t}({name})"
    print("[PASS] Explicit 3-coloring orientation verified semi-transitive for mu_t(G) on P_4, C_4, C_6, K_{2,3}, K_{3,3} (t=1,2,3).")


if __name__ == "__main__":
    verify_lemma_1()
    verify_telescoping_structure()
    verify_non_semi_transitivity_exact()
    verify_bipartite_construction()
    print("\nALL VERIFICATIONS PASSED SUCCESSFULLY.")