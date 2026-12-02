"""Independent check for #8 (sequential orderability, Gorzkowska-Kwasny Conjecture 10).
Own implementation of the construction in the paper (hub prefix block + post-order insertion +
slot for e1 + cherry for d=3). Every produced edge order is verified directly (adjacent sequences differ).
Also: brute-force test of the cherry lemma on many 2-connected cubic graphs, including ones with
2-edge-cuts, and exhaustive orderability searches on tiny graphs as a sanity check of the checker."""
import random, itertools, sys
import networkx as nx

F = lambda a, b: frozenset((a, b))

def seqs(G, col, order):
    pos = {frozenset(e): i for i, e in enumerate(order)}
    return {x: tuple(col[F(x, y)] for y in sorted(G[x], key=lambda y: pos[F(x, y)])) for x in G}

def valid(G, col, order):
    assert len(order) == G.number_of_edges() and len({frozenset(e) for e in order}) == len(order)
    s = seqs(G, col, order)
    return all(s[x] != s[y] for x, y in G.edges())

def cherry(G, rng):
    cands = []
    for v in G:
        for a, b in itertools.combinations(list(G[v]), 2):
            R = G.copy(); R.remove_nodes_from([v, a, b])
            if R.number_of_nodes() and nx.is_connected(R):
                cands.append((v, a, b))
    return rng.choice(cands) if cands else None

def construct(G, col, rng):
    d = max(dict(G.degree()).values())
    if d >= 4:
        v = rng.choice(list(G)); u = list(G[v]); rng.shuffle(u); L = []
    else:
        ch = cherry(G, rng)
        assert ch is not None, "cherry lemma failed"
        v, u2, u3 = ch
        u1 = next(y for y in G[v] if y not in (u2, u3)); u = [u1, u2, u3]; L = [u2, u3]
    c = [col[F(v, x)] for x in u]
    pre = {x: col[F(v, x)] for x in u[1:]}   # fixed first entry for u_2..u_d (prefix block)
    H = G.copy(); H.remove_node(v)
    lst = []; inl = set(); P = set()

    def hseq(x):
        return ((pre[x],) if x in pre else ()) + tuple(col[e] for e in lst if x in e)

    if d == 3:
        u2, u3 = L
        if H.has_edge(u2, u3):
            assert col[F(u2, u3)] == c[0]
            h2 = next(F(u2, y) for y in H[u2] if y != u3)
            h3 = next(F(u3, y) for y in H[u3] if y != u2)
            lst += [F(u2, u3), h2, h3]
        else:
            lst += sorted((F(u2, y) for y in H[u2]), key=lambda e: col[e] != c[0])
            lst += sorted((F(u3, y) for y in H[u3]), key=lambda e: col[e] != c[0])
        inl |= set(lst); P |= {u2, u3}
        assert hseq(u2) == (c[1], c[0], c[2]) and hseq(u3) == (c[2], c[0], c[1])
    G0 = H.copy(); G0.remove_nodes_from(L)
    assert nx.is_connected(G0)
    T = nx.dfs_tree(G0, u[0])
    parent = {y: x for x, y in T.edges()}
    for x in nx.dfs_postorder_nodes(T, u[0]):
        if x == u[0]:
            continue
        un = [F(x, y) for y in H[x] if F(x, y) not in inl]
        estar = F(x, parent[x]); assert estar in un
        for e in un:
            if e != estar:
                lst.append(e); inl.add(e)
        mine = [i for i, e in enumerate(lst) if x in e]
        forb = {hseq(y) for y in H[x] if y in P}
        for s in mine + [len(lst)]:
            lst.insert(s, estar)
            if hseq(x) not in forb:
                break
            lst.pop(s)
        else:
            raise AssertionError("no slot at x")
        inl.add(estar); P.add(x)
    assert len(lst) == H.number_of_edges()
    u1 = u[0]; e1 = F(v, u1)
    gidx = [i for i, e in enumerate(lst) if u1 in e]
    cols = [col[lst[i]] for i in gidx]
    forb = {hseq(y) for y in H[u1]}
    choice = next(j for j in range(d) if tuple(cols[:j]) + (c[0],) + tuple(cols[j:]) not in forb)
    fu1 = tuple(cols[:choice]) + (c[0],) + tuple(cols[choice:])
    full = list(lst)
    if choice >= 1:
        full.insert(gidx[choice - 1] + 1, e1); block = [F(v, x) for x in u[1:]]
    else:
        block = [F(v, x) for x in u]
    nb = {fu1} | {hseq(x) for x in u[1:]}
    for perm in itertools.permutations(block):
        order = list(perm) + full
        sv = tuple(col[e] for e in order if v in e)
        if sv not in nb:
            return [tuple(e) for e in order]
    raise AssertionError("no prefix order at v")

def matching_union(n, d, rng, tries=200):
    for _ in range(tries):
        G = nx.Graph(); G.add_nodes_from(range(n)); col = {}; ok = True
        for k in range(d):
            for _ in range(50):
                p = list(range(n)); rng.shuffle(p)
                M = [(p[2 * i], p[2 * i + 1]) for i in range(n // 2)]
                if not any(G.has_edge(a, b) for a, b in M):
                    break
            else:
                ok = False; break
            for a, b in M:
                G.add_edge(a, b); col[F(a, b)] = k + 1
        if ok and nx.is_biconnected(G):
            return G, col
    return None

def edge_colour3(G):
    E = list(G.edges()); col = {}
    def bt(i):
        if i == len(E):
            return True
        a, b = E[i]
        used = {col[F(a, y)] for y in G[a] if F(a, y) in col} | {col[F(b, y)] for y in G[b] if F(b, y) in col}
        for k in (1, 2, 3):
            if k not in used:
                col[F(a, b)] = k
                if bt(i + 1):
                    return True
                del col[F(a, b)]
        return False
    return dict(col) if bt(0) else None

def necklace(rng, pieces):
    """2-connected cubic graph with 2-edge-cuts: ring of cubic pieces, each with one edge removed."""
    G = nx.Graph(); ends = []; off = 0
    for _ in range(pieces):
        m = rng.choice([4, 6, 8])
        P = nx.complete_graph(4) if m == 4 else nx.random_regular_graph(3, m, seed=rng.randrange(10 ** 9))
        P = nx.relabel_nodes(P, {x: x + off for x in P}); off += m
        a, b = rng.choice(list(P.edges())); P.remove_edge(a, b)
        G.update(P); ends.append((a, b))
    for i in range(pieces):
        G.add_edge(ends[i][1], ends[(i + 1) % pieces][0])
    return G

def brute_orderable(G, col):
    E = list(G.edges())
    return any(valid(G, col, list(p)) for p in itertools.permutations(E))

def main(N=300, seed=7):
    rng = random.Random(seed); stats = {}
    K4 = nx.complete_graph(4); assert brute_orderable(K4, edge_colour3(K4))
    C4 = [(0, 1), (1, 2), (2, 3), (3, 0)]
    assert not brute_orderable(nx.Graph(C4), {F(*e): 1 + i % 2 for i, e in enumerate(C4)})
    for d in (3, 4, 5, 6):
        for _ in range(N):
            n = rng.choice([x for x in range(d + 1, 31) if x % 2 == 0])
            r = matching_union(n, d, rng)
            if r is None:
                continue
            G, col = r
            assert valid(G, col, construct(G, col, rng))
            stats[d] = stats.get(d, 0) + 1
    neck = cher = 0
    for _ in range(N):
        G = necklace(rng, rng.randint(2, 5))
        if not nx.is_biconnected(G) or max(dict(G.degree()).values()) != 3:
            continue
        assert cherry(G, rng) is not None; cher += 1
        if G.number_of_nodes() <= 26:
            col = edge_colour3(G)
            if col is not None:
                assert valid(G, col, construct(G, col, rng)); neck += 1
    classics = [nx.complete_graph(4), nx.complete_bipartite_graph(3, 3), nx.circular_ladder_graph(3),
                nx.hypercube_graph(3), nx.circular_ladder_graph(5), nx.moebius_kantor_graph(), nx.heawood_graph()]
    cl = 0
    for G in classics:
        G = nx.convert_node_labels_to_integers(G); base = edge_colour3(G)
        for perm in itertools.permutations((1, 2, 3)):
            col = {e: perm[k - 1] for e, k in base.items()}
            for _ in range(5):
                assert valid(G, col, construct(G, col, rng)); cl += 1
    print("matching-union 2-connected regular graphs verified, per d:", stats)
    print("necklace cubic graphs with 2-edge-cuts: cherry found", cher, "| full construction verified", neck)
    print("classic cubic graph runs verified:", cl)
    print("ALL OK")

if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 300)
