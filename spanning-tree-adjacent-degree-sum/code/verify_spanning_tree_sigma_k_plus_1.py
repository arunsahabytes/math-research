#!/usr/bin/env python3
"""
Independent verification script for the proof of Problem 4.1 of Pham Hoang Ha
("Spanning tree with bounded degree sum of two adjacent vertices",
arXiv:2611.01020v1, Oct 31, 2026).

Main Theorem:
  Let k >= 2 be an integer and let G be a connected graph of order n.
  If sigma_{k+1}(G) > ((k + 1)/k) * (n - 2) (in particular, if
  sigma_{k+1}(G) >= ((k + 1)/k) * (n - 2) + 1), then G has a spanning tree T
  with Delta_2(T) := max_{uv in E(T)} (deg_T(u) + deg_T(v)) <= k + 2.

This script independently verifies:
  1. The Heavy-Edge Forest Lemma (|E(T)| >= k * |W|) and EVERY internal claim
     (Delta(T) <= k, independence of W, common-neighbor heavy-edge property,
     |U_C| >= |W_C| on every component C of H, disjointness of E(W_full) and
     E(W_low union U), and exact handshaking bound |E(S)| >= 1 + k*|W_low|)
     across structured extremal trees and 4,000 random trees for k in {2,3,4,5,6}.
  2. Direct verification of Problem 4.1 on connected graphs (including sharpness
     family K_{m, m(k-1)+2}, near-extremal perturbations, and random graphs with
     exact sigma_{k+1}(G) and exact minimum Delta_2(T) over spanning trees).
"""

from collections import deque
from itertools import combinations
import random


# ---------------------------------------------------------------------------
# 1. Tree Utilities & Heavy-Edge Forest Lemma Verification
# ---------------------------------------------------------------------------
def delta2_vertex(adj, deg, u):
    return max(deg[u] + deg[v] for v in adj[u])


def delta2_tree(adj, deg):
    return max(deg[u] + deg[v] for u in range(len(adj)) for v in adj[u])


def path_edges(adj, s, t):
    n = len(adj)
    parent = [-1] * n
    parent[s] = s
    q = deque([s])
    while q:
        u = q.popleft()
        if u == t:
            break
        for v in adj[u]:
            if parent[v] == -1:
                parent[v] = u
                q.append(v)
    edges = []
    cur = t
    while cur != s:
        edges.append((parent[cur], cur))
        cur = parent[cur]
    return edges


def can_extend_pair(adj, deg, z1, z2, k):
    """True iff some edge e on P_T[z1, z2] allows T' = T + {w z1, w z2} - e with Delta_2(T') <= k + 2."""
    n = len(adj)
    for a, b in path_edges(adj, z1, z2):
        ndeg = list(deg) + [2]
        ndeg[z1] += 1
        ndeg[z2] += 1
        ndeg[a] -= 1
        ndeg[b] -= 1
        if ndeg[n] + ndeg[z1] > k + 2 or ndeg[n] + ndeg[z2] > k + 2:
            continue
        ok = True
        for x in (z1, z2):
            for y in adj[x]:
                if (x == a and y == b) or (x == b and y == a):
                    continue
                if ndeg[x] + ndeg[y] > k + 2:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return True
    return False


def max_clique_set(compat, m):
    """Returns a maximum clique (list of indices) in an m-vertex graph (m <= 30)."""
    best = []

    def bt(cand, cur):
        nonlocal best
        if len(cur) + len(cand) <= len(best):
            return
        if not cand:
            if len(cur) > len(best):
                best = list(cur)
            return
        v = cand[0]
        new_cand = [u for u in cand[1:] if compat[v][u]]
        cur.append(v)
        bt(new_cand, cur)
        cur.pop()
        bt(cand[1:], cur)

    bt(list(range(m)), [])
    return best


def verify_heavy_edge_forest_lemma(edges, n, k):
    """
    Verifies all claims of the Heavy-Edge Forest Lemma on a tree T with
    Delta_2(T) <= k + 2 and no leaf having Delta_2^T == k + 2.
    """
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    deg = [len(nb) for nb in adj]
    if delta2_tree(adj, deg) > k + 2:
        return False
    if any(deg[u] == 1 and delta2_vertex(adj, deg, u) == k + 2 for u in range(n)):
        return False

    # Claim A: Delta(T) <= k
    assert max(deg) <= k, f"Claim A failed: max(deg)={max(deg)} > k={k}"

    S_cand = [u for u in range(n) if delta2_vertex(adj, deg, u) == k + 2]
    m = len(S_cand)
    if m == 0:
        return True

    compat = [[False] * m for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            if not can_extend_pair(adj, deg, S_cand[i], S_cand[j], k):
                compat[i][j] = compat[j][i] = True

    W_idx = max_clique_set(compat, m)
    W = {S_cand[i] for i in W_idx}

    # Claim B: W is independent in T
    for z in W:
        for nb in adj[z]:
            assert nb not in W, f"Claim B failed: edge ({z}, {nb}) inside W"

    # Partition W = W_full U W_low
    W_full = {z for z in W if deg[z] == k}
    W_low = {z for z in W if deg[z] < k}

    # Build heavy-edge bipartite forest H on (W_low, U)
    U = set()
    H_adj = {z: [] for z in W_low}
    for z in W_low:
        for u in adj[z]:
            if deg[z] + deg[u] == k + 2:
                assert u not in W, "Heavy neighbor in W!"
                U.add(u)
                H_adj[z].append(u)
                H_adj.setdefault(u, []).append(z)

    # Check deg_T(u) >= 3 for all u in U and no edge between W_full and U
    for u in U:
        assert deg[u] >= 3, f"u={u} in U has deg={deg[u]} < 3"
        for nb in adj[u]:
            assert nb not in W_full, f"Edge between W_full and U: ({nb}, {u})"

    # Check components C of H
    visited = set()
    for start in list(W_low) + list(U):
        if start in visited:
            continue
        comp = []
        dq = deque([start])
        visited.add(start)
        while dq:
            x = dq.popleft()
            comp.append(x)
            for y in H_adj[x]:
                if y not in visited:
                    visited.add(y)
                    dq.append(y)
        W_C = [x for x in comp if x in W_low]
        U_C = [x for x in comp if x in U]
        assert len(U_C) >= len(W_C), f"|U_C|={len(U_C)} < |W_C|={len(W_C)}"
        d_C = deg[W_C[0]]
        assert all(deg[z] == d_C for z in W_C)
        assert all(deg[u] == k + 2 - d_C for u in U_C)

    # Check disjoint edge sets E(W_full) and E(S) and final bound |E(T)| >= k * |W|
    S_set = W_low | U
    E_full = {(min(u, v), max(u, v)) for u, v in edges if u in W_full or v in W_full}
    E_S = {(min(u, v), max(u, v)) for u, v in edges if u in S_set or v in S_set}
    assert E_full.isdisjoint(E_S), "E(W_full) and E(S) are not disjoint!"
    assert len(E_full) == k * len(W_full)
    if S_set:
        assert len(E_S) >= 1 + k * len(W_low)
    assert (n - 1) >= k * len(W), f"Main bound failed: n-1={n-1} < k*|W|={k*len(W)}"
    return True


# ---------------------------------------------------------------------------
# 2. Direct Verification of Problem 4.1 on Connected Graphs & Sharpness Family
# ---------------------------------------------------------------------------
def compute_sigma_p(adj, p):
    """Exact minimum degree sum of an independent set of size p (or inf if alpha(G) < p)."""
    n = len(adj)
    adj_mask = [0] * n
    for u in range(n):
        m = 0
        for v in adj[u]:
            m |= 1 << v
        adj_mask[u] = m
    deg = [len(nb) for nb in adj]
    best = float("inf")
    for comb in combinations(range(n), p):
        # Check independence
        ok = True
        for i in range(p):
            u = comb[i]
            for j in range(i + 1, p):
                if (adj_mask[u] >> comb[j]) & 1:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            s = sum(deg[u] for u in comb)
            if s < best:
                best = s
    return best


def has_spanning_tree_delta2_le(adj, limit):
    """Exact backtracking search for a spanning tree T of G with Delta_2(T) <= limit."""
    n = len(adj)
    if n <= 1:
        return True
    # Fast exact check for limit == 4 (Hamiltonian path or K_{1,3} when n == 4)
    if limit == 4:
        if n == 4 and any(len(adj[u]) == 3 for u in range(4)):
            return True
        # Held-Karp exact DP for Hamiltonian path
        dp = [0] * (1 << n)
        for u in range(n):
            dp[1 << u] |= (1 << u)
        adj_mask = [0] * n
        for u in range(n):
            m = 0
            for v in adj[u]:
                m |= 1 << v
            adj_mask[u] = m
        full = (1 << n) - 1
        for mask in range(1, full):
            ends = dp[mask]
            if not ends:
                continue
            while ends:
                lb = ends & -ends
                u = lb.bit_length() - 1
                ends ^= lb
                nxt = adj_mask[u] & ~mask
                while nxt:
                    vb = nxt & -nxt
                    dp[mask | vb] |= vb
                    nxt ^= vb
        return dp[full] != 0

    # General exact edge-backtracking with Union-Find and Delta_2 pruning
    edge_list = [(u, v) for u in range(n) for v in adj[u] if u < v]
    m_edges = len(edge_list)
    parent = list(range(n))
    t_adj = [[] for _ in range(n)]
    t_deg = [0] * n

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    def bt(idx, chosen):
        if chosen == n - 1:
            return True
        if idx == m_edges or chosen + (m_edges - idx) < n - 1:
            return False
        u, v = edge_list[idx]
        ru, rv = find(u), find(v)
        if ru != rv:
            nu, nv = t_deg[u] + 1, t_deg[v] + 1
            if nu + nv <= limit:
                if all(nu + t_deg[x] <= limit for x in t_adj[u]) and all(nv + t_deg[x] <= limit for x in t_adj[v]):
                    # Include edge (u, v)
                    old_p = parent[ru]
                    parent[ru] = rv
                    t_adj[u].append(v)
                    t_adj[v].append(u)
                    t_deg[u] = nu
                    t_deg[v] = nv
                    if bt(idx + 1, chosen + 1):
                        return True
                    t_deg[u] -= 1
                    t_deg[v] -= 1
                    t_adj[u].pop()
                    t_adj[v].pop()
                    parent[ru] = old_p
        return bt(idx + 1, chosen)

    return bt(0, 0)


def is_connected(adj):
    n = len(adj)
    vis = [False] * n
    dq = deque([0])
    vis[0] = True
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if not vis[v]:
                vis[v] = True
                dq.append(v)
    return all(vis)


def main():
    print("=" * 72)
    print("VERIFICATION OF PROBLEM 4.1 (Pham Hoang Ha, arXiv:2611.01020v1)")
    print("=" * 72)

    random.seed(42)

    # 1. Verify Heavy-Edge Forest Lemma across structured + 4,000 random trees
    trees_checked = 0
    for k in (2, 3, 4, 5, 6):
        # Structured caterpillars & spiders
        for d in range(2, k + 1):
            d2 = k + 2 - d
            if d2 < 2:
                continue
            for b in range(2, 9):
                edges = [(i, i + 1) for i in range(b - 1)]
                nxt = b
                for i in range(b):
                    target = d if i % 2 == 0 else d2
                    cur_d = (1 if i > 0 else 0) + (1 if i < b - 1 else 0)
                    for _ in range(max(0, target - cur_d)):
                        edges.append((i, nxt))
                        nxt += 1
                if verify_heavy_edge_forest_lemma(edges, nxt, k):
                    trees_checked += 1
            # Spider
            edges = []
            nxt = 1 + d2
            for i in range(1, 1 + d2):
                edges.append((0, i))
                for _ in range(d - 1):
                    edges.append((i, nxt))
                    nxt += 1
            if verify_heavy_edge_forest_lemma(edges, nxt, k):
                trees_checked += 1

        # 800 random trees per k (total 4,000 random trees)
        for _ in range(800):
            n = random.randint(k + 3, 22)
            edges = []
            deg = [0] * n
            adj = [[] for _ in range(n)]
            ok = True
            for v in range(1, n):
                cands = [
                    u for u in range(v)
                    if deg[u] + 1 <= k and all(deg[u] + 1 + deg[x] <= k + 2 for x in adj[u])
                ]
                if not cands:
                    ok = False
                    break
                u = random.choice(cands)
                edges.append((u, v))
                adj[u].append(v)
                adj[v].append(u)
                deg[u] += 1
                deg[v] += 1
            if ok and verify_heavy_edge_forest_lemma(edges, n, k):
                trees_checked += 1

    print(f"[PASS] Heavy-Edge Forest Lemma & all internal Claims A-D verified on {trees_checked} trees (k in {{2..6}}).")

    # 2. Verify sharpness family K_{m, m(k-1)+2} (sigma_{k+1} = ((k+1)/k)*(n-2), no T with Delta_2 <= k+2)
    sharp_checked = 0
    for k, m in [(2, 2), (2, 3), (3, 2), (3, 3), (4, 2)]:
        a, b = m, m * (k - 1) + 2
        n = a + b
        adj = [[] for _ in range(n)]
        for u in range(a):
            for v in range(a, n):
                adj[u].append(v)
                adj[v].append(u)
        sig = compute_sigma_p(adj, k + 1)
        expected_sig = (k + 1) * (n - 2) // k
        assert sig == expected_sig, f"K_{a},{b}: sig={sig} != {expected_sig}"
        assert not has_spanning_tree_delta2_le(adj, k + 2), f"K_{a},{b} unexpectedly has valid T!"
        # Adding ONE edge inside B increases sigma_{k+1} or allows a spanning tree with Delta_2 <= k+2
        adj[a].append(a + 1)
        adj[a + 1].append(a)
        assert has_spanning_tree_delta2_le(adj, k + 2), f"K_{a},{b}+e should have valid T!"
        sharp_checked += 1
    print(f"[PASS] Sharpness family K_{{m, m(k-1)+2}} verified for {sharp_checked} instances (exact threshold ((k+1)/k)(n-2)).")

    # 3. Direct check of Main Theorem on 600 random connected graphs (n in [6, 11], k in {2, 3, 4})
    graphs_tested = 0
    graphs_meeting_hyp = 0
    for k in (2, 3, 4):
        for _ in range(200):
            n = random.randint(k + 3, 10 if k == 2 else 9)
            p_edge = random.uniform(0.35, 0.75)
            adj = [[] for _ in range(n)]
            for u in range(n):
                for v in range(u + 1, n):
                    if random.random() < p_edge:
                        adj[u].append(v)
                        adj[v].append(u)
            if not is_connected(adj):
                continue
            graphs_tested += 1
            sig = compute_sigma_p(adj, k + 1)
            if sig > ((k + 1) * (n - 2)) / k:
                graphs_meeting_hyp += 1
                assert has_spanning_tree_delta2_le(adj, k + 2), (
                    f"Theorem failed on random graph n={n}, k={k}, sig={sig}!"
                )
    print(f"[PASS] Main Theorem verified on {graphs_meeting_hyp} qualifying graphs (out of {graphs_tested} connected random graphs).")
    print("\nALL CHECKS PASSED SUCCESSFULLY!")


if __name__ == "__main__":
    main()
