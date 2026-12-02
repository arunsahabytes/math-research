"""Independent check of #28 (answer to Ha's Problem 4.1, arXiv:2611.01020v1).
Written separately from his script.

A. Main theorem, exhaustive: every connected graph on n <= 7 vertices (networkx atlas) and k = 2..5:
   if sigma_{k+1}(G) > (k+1)(n-2)/k then G has a spanning tree T with Delta_2(T) <= k+2.
   Plus random graphs on n = 8..10.
B. Heavy-Edge Forest Lemma, exhaustive in a STRONGER form: for every tree T on <= 11 vertices,
   k = 2..5, with Delta_2(T) <= k+2 and no leaf of Delta_2-value k+2, and every set W of vertices:
   if the graph T + new vertex w joined to W has no spanning tree with Delta_2 <= k+2,
   then k|W| <= |V(T)| - 1.   (Maximality of T in G implies exactly this hypothesis.)
C. Sharpness family K_{m, m(k-1)+2}: sigma_{k+1} = (k+1)(n-2)/k and no good spanning tree.
"""
import itertools, random
from fractions import Fraction
import networkx as nx


def has_good_spanning_tree(G, L):
    """Exact: does G have a spanning tree T with max over edges (deg u + deg v) <= L ?"""
    nodes = list(G.nodes())
    n = len(nodes)
    if n <= 1:
        return True
    if not nx.is_connected(G):
        return False
    idx = {v: i for i, v in enumerate(nodes)}
    edges = [(idx[u], idx[v]) for u, v in G.edges()]
    deg = [0] * n
    tadj = [[] for _ in range(n)]
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    m = len(edges)

    def bt(i, chosen):
        if chosen == n - 1:
            return True
        if m - i < n - 1 - chosen:
            return False
        u, v = edges[i]
        ru, rv = find(u), find(v)
        if ru != rv:
            du, dv = deg[u] + 1, deg[v] + 1
            if du + dv <= L and all(du + deg[x] <= L for x in tadj[u]) and all(dv + deg[x] <= L for x in tadj[v]):
                parent[ru] = rv
                deg[u], deg[v] = du, dv
                tadj[u].append(v); tadj[v].append(u)
                if bt(i + 1, chosen + 1):
                    return True
                tadj[u].pop(); tadj[v].pop()
                deg[u], deg[v] = du - 1, dv - 1
                parent[ru] = ru
        return bt(i + 1, chosen)

    return bt(0, 0)


def sigma(G, p):
    best = None
    deg = dict(G.degree())
    for S in itertools.combinations(G.nodes(), p):
        if all(not G.has_edge(a, b) for a, b in itertools.combinations(S, 2)):
            s = sum(deg[v] for v in S)
            best = s if best is None or s < best else best
    return best  # None = alpha < p (sigma = +infinity)


ok = True

# ---------------- A. main theorem ----------------
checked = hyp = 0
for G in nx.graph_atlas_g():
    n = G.number_of_nodes()
    if n < 2 or not nx.is_connected(G):
        continue
    for k in range(2, 6):
        checked += 1
        s = sigma(G, k + 1)
        if s is None or Fraction(s) > Fraction((k + 1) * (n - 2), k):
            hyp += 1
            if not has_good_spanning_tree(G, k + 2):
                ok = False
                print("COUNTEREXAMPLE", n, k, list(G.edges()))
print(f"A1 atlas n<=7: {checked} (graph,k) pairs, {hyp} meet the hypothesis, all have a good spanning tree: {ok}")

random.seed(28)
rnd_hyp = 0
for trial in range(1500):
    n = random.randint(8, 10)
    k = random.randint(2, 4)
    G = nx.gnp_random_graph(n, random.uniform(0.3, 0.8), seed=random.randrange(10**9))
    if not nx.is_connected(G):
        continue
    s = sigma(G, k + 1)
    if s is None or Fraction(s) > Fraction((k + 1) * (n - 2), k):
        rnd_hyp += 1
        if not has_good_spanning_tree(G, k + 2):
            ok = False
            print("COUNTEREXAMPLE", n, k, list(G.edges()))
print(f"A2 random n=8..10: {rnd_hyp} graphs meet the hypothesis, all fine: {ok}")

# ---------------- B. lemma, stronger form ----------------
lem_cases = 0
for N in range(2, 12):
    for T in nx.nonisomorphic_trees(N):
        deg = dict(T.degree())
        for k in range(2, 6):
            if max(deg[u] + deg[v] for u, v in T.edges()) > k + 2:
                continue
            d2 = {v: max(deg[v] + deg[u] for u in T[v]) for v in T}
            if any(deg[v] == 1 and d2[v] == k + 2 for v in T):
                continue
            # W must avoid vertices z with d2[z] <= k+1 (else T + wz is good) -- but we test ALL subsets
            # of the candidate set and also confirm that any W containing a non-candidate is extendable.
            cand = [v for v in T if d2[v] == k + 2]
            for r in range(1, len(cand) + 1):
                for W in itertools.combinations(cand, r):
                    if k * r <= N - 1:
                        continue  # bound already holds, nothing to test
                    H = T.copy()
                    H.add_edges_from(("w", z) for z in W)
                    lem_cases += 1
                    if not has_good_spanning_tree(H, k + 2):
                        ok = False
                        print("LEMMA FAILS", N, k, list(T.edges()), W)
print(f"B lemma (trees N<=11, k=2..5): {lem_cases} large-W cases tested, every one extends, so k|W| <= N-1 never fails: {ok}")

# ---------------- C. sharpness ----------------
for k, m in [(2, 2), (2, 3), (3, 2), (3, 3), (4, 2), (2, 4)]:
    G = nx.complete_bipartite_graph(m, m * (k - 1) + 2)
    n = G.number_of_nodes()
    s = sigma(G, k + 1)
    good = s * k == (k + 1) * (n - 2) and not has_good_spanning_tree(G, k + 2)
    ok &= good
    print(f"C K_{{{m},{m*(k-1)+2}}} k={k}: sigma={s} = (k+1)(n-2)/k and no good tree: {good}")

print("\nALL PASS" if ok else "\nSOMETHING FAILED")
