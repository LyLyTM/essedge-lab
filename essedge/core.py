"""Essential-edge-sensitive APSP: exact small models.

Inspired by Cantone & Savino, "Essential-edge-sensitive algorithms for
all-pairs shortest paths in the path-comparison model" (arXiv:2612.38045).
Only the abstract was read; this lab does NOT reimplement Pruned
Report-and-Run or reproduce the paper's bounds.  It formalises the
quantities the abstract names -- m (edges), m* (edges that are a shortest
path between their endpoints, ties included), m0 (edges that are the
unique shortest path between their endpoints), zero-weight cycles, SCC
contraction, lexicographic (maximum-hop) reweighting, subgraph
certificates and batch certification -- and measures them exactly
(Fraction arithmetic, full censuses of small digraphs, structured
families) against brute-force oracles.

Operational definitions used here (stated because the abstract alone
does not pin them down):
* edge (u, v, w) is *essential* (counted in m*) iff w == dist(u, v).
* edge (u, v, w) is *strictly essential* (counted in m0) iff removing it
  strictly increases dist(u, v) (or disconnects v from u).  With a
  zero-weight cycle through the edge this never holds, matching the
  abstract's remark that m0 can be 0 while the problem stays hard.
* canonical path: lexicographically smallest vertex sequence among
  shortest paths (simple paths only, so zero cycles cannot loop).
"""
from fractions import Fraction
from itertools import combinations, permutations, product
import heapq

INF = None  # distances use None for unreachable


def floyd(n, edges):
    """All-pairs shortest paths. edges: dict (u, v) -> weight (Fraction/int).

    Returns dist matrix (None = unreachable).  Negative edges allowed;
    caller must ensure no negative cycle for results to be meaningful.
    """
    d = [[None] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = Fraction(0)
    for (u, v), w in edges.items():
        w = Fraction(w)
        if d[u][v] is None or w < d[u][v]:
            d[u][v] = w
    for k in range(n):
        dk = d[k]
        for i in range(n):
            dik = d[i][k]
            if dik is None:
                continue
            di = d[i]
            for j in range(n):
                if dk[j] is None:
                    continue
                nd = dik + dk[j]
                if di[j] is None or nd < di[j]:
                    di[j] = nd
    return d


def essential_edges(n, edges, dist=None):
    """Edges that are a shortest path between their endpoints (m* set)."""
    if dist is None:
        dist = floyd(n, edges)
    return {(u, v) for (u, v), w in edges.items()
            if dist[u][v] is not None and Fraction(w) == dist[u][v]}


def strictly_essential_edges(n, edges, dist=None):
    """Edges whose removal strictly increases dist(u, v) (m0 set)."""
    if dist is None:
        dist = floyd(n, edges)
    out = set()
    # Only an essential edge can be strictly essential.
    for (u, v) in essential_edges(n, edges, dist):
        rest = {e: w for e, w in edges.items() if e != (u, v)}
        d2 = floyd(n, rest)
        if d2[u][v] is None or (dist[u][v] is not None and d2[u][v] > dist[u][v]):
            out.add((u, v))
    return out


def counts(n, edges):
    """(m, m*, m0) for a digraph."""
    dist = floyd(n, edges)
    return (len(edges), len(essential_edges(n, edges, dist)),
            len(strictly_essential_edges(n, edges, dist)))


def has_zero_cycle(n, edges):
    """True iff some directed cycle has total weight 0 (non-negative w)."""
    # A zero cycle exists iff some edge (u,v,0-ish) lies on a shortest
    # closed walk: dist(u,v) + dist(v,u) == 0 with u != v reachable both
    # ways, or a zero self-loop.
    dist = floyd(n, edges)
    for u in range(n):
        for v in range(n):
            if u != v and dist[u][v] is not None and dist[v][u] is not None \
                    and dist[u][v] + dist[v][u] == 0:
                return True
    return any(u == v and Fraction(w) == 0 for (u, v), w in edges.items())


def zero_sccs(n, edges):
    """SCCs of the subgraph of edges lying on zero-weight closed walks.

    Two vertices are merged iff dist(u,v) + dist(v,u) == 0 (mutually
    reachable at zero total cost).  Returns list of frozensets.
    """
    dist = floyd(n, edges)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for u in range(n):
        for v in range(u + 1, n):
            if dist[u][v] is not None and dist[v][u] is not None \
                    and dist[u][v] + dist[v][u] == 0:
                parent[find(u)] = find(v)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), set()).add(i)
    return [frozenset(g) for g in groups.values()]


def contract_zero_sccs(n, edges):
    """Quotient digraph after contracting zero-cost SCCs.

    Parallel edges keep the minimum weight; intra-component edges drop.
    Returns (n_q, edges_q, component_of).
    """
    comps = zero_sccs(n, edges)
    comp_of = {}
    for idx, comp in enumerate(comps):
        for v in comp:
            comp_of[v] = idx
    eq = {}
    for (u, v), w in edges.items():
        cu, cv = comp_of[u], comp_of[v]
        if cu == cv:
            continue
        w = Fraction(w)
        if (cu, cv) not in eq or w < eq[(cu, cv)]:
            eq[(cu, cv)] = w
    return len(comps), eq, comp_of


def lex_distances(n, edges, max_hop=True):
    """Lexicographic distances: minimise (weight, -hops) or (weight, hops).

    Symbolic reweighting from the abstract: among shortest paths prefer
    the maximum-hop one (max_hop=True).  Returns matrix of
    (weight, hops) or None.  Assumes no zero-weight cycle when
    max_hop=True (otherwise hops are unbounded); Floyd-style relaxation
    on pairs is still run but may not attain the true optimum then --
    callers check has_zero_cycle first.
    """
    sign = -1 if max_hop else 1
    d = [[None] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = (Fraction(0), 0)
    for (u, v), w in edges.items():
        cand = (Fraction(w), 1)
        if d[u][v] is None or (cand[0], sign * cand[1]) < (d[u][v][0], sign * d[u][v][1]):
            d[u][v] = cand
    for k in range(n):
        for i in range(n):
            if d[i][k] is None:
                continue
            for j in range(n):
                if d[k][j] is None:
                    continue
                cand = (d[i][k][0] + d[k][j][0], d[i][k][1] + d[k][j][1])
                if d[i][j] is None or (cand[0], sign * cand[1]) < (d[i][j][0], sign * d[i][j][1]):
                    d[i][j] = cand
    return d


def lex_strictly_essential(n, edges, max_hop=True):
    """Edges that are the unique lexicographic-shortest path u->v."""
    base = lex_distances(n, edges, max_hop)
    sign = -1 if max_hop else 1
    out = set()
    for (u, v) in edges:
        rest = {e: w for e, w in edges.items() if e != (u, v)}
        d2 = lex_distances(n, rest, max_hop)
        if d2[u][v] is None or (d2[u][v][0], sign * d2[u][v][1]) > (base[u][v][0], sign * base[u][v][1]):
            out.add((u, v))
    return out


def canonical_path(n, edges, s, t):
    """Lexicographically smallest simple shortest path s->t, or None."""
    dist = floyd(n, edges)
    if dist[s][t] is None:
        return None
    best = None
    # Enumerate simple paths (n small in this lab) as the oracle.
    others = [v for v in range(n) if v not in (s, t)]
    for r in range(len(others) + 1):
        for mid in permutations(others, r):
            path = (s,) + mid + (t,) if s != t else (s,)
            if s == t and r > 0:
                continue
            total = Fraction(0)
            ok = True
            for a, b in zip(path, path[1:]):
                if (a, b) not in edges:
                    ok = False
                    break
                total += Fraction(edges[(a, b)])
            if ok and total == dist[s][t] and (best is None or path < best):
                best = path
    return best


def count_shortest_paths(n, edges, s, t, cap=10 ** 9):
    """Number of simple shortest paths s->t (capped).

    DP over subsets along tight edges (edges that can lie on a shortest
    s-t path): exact even with zero-weight cycles, O(n^2 2^n), intended
    for n <= 18.
    """
    dist = floyd(n, edges)
    if dist[s][t] is None:
        return 0
    if s == t:
        return 1
    tight = {i: [] for i in range(n)}
    for (u, v), w in edges.items():
        w = Fraction(w)
        if dist[s][u] is not None and dist[v][t] is not None \
                and dist[s][u] + w + dist[v][t] == dist[s][t] \
                and dist[s][v] == dist[s][u] + w:
            tight[u].append(v)
    from collections import defaultdict
    dp = defaultdict(int)
    dp[(1 << s, s)] = 1
    total = 0
    for mask in range(1 << n):
        for u in range(n):
            cur = dp.get((mask, u), 0)
            if not cur or not (mask >> u) & 1:
                continue
            for v in tight[u]:
                if (mask >> v) & 1:
                    continue
                if v == t:
                    total += cur
                    if total >= cap:
                        return total
                else:
                    dp[(mask | (1 << v), v)] += cur
    return total


def dijkstra_relaxations(n, edges, s, allowed=None):
    """Edge relaxations performed by Dijkstra from s (non-negative w).

    allowed: optional set of edges to restrict propagation to (the
    essential-edge restriction, as a proxy).  Returns (dist, relaxations).
    """
    adj = {i: [] for i in range(n)}
    for (u, v), w in edges.items():
        if allowed is not None and (u, v) not in allowed:
            continue
        adj[u].append((v, Fraction(w)))
    dist = [None] * n
    dist[s] = Fraction(0)
    pq = [(Fraction(0), s)]
    done = set()
    relax = 0
    while pq:
        du, u = heapq.heappop(pq)
        if u in done:
            continue
        done.add(u)
        for v, w in adj[u]:
            relax += 1
            nd = du + w
            if dist[v] is None or nd < dist[v]:
                dist[v] = nd
                heapq.heappush(pq, (nd, v))
    return dist, relax


def preserves_apsp(n, edges, subset):
    """True iff the subgraph `subset` (set of edges) keeps all distances."""
    full = floyd(n, edges)
    sub = floyd(n, {e: edges[e] for e in subset})
    return full == sub


def min_certificate_size(n, edges):
    """Smallest subgraph preserving all-pairs distances (brute force)."""
    keys = list(edges)
    for r in range(len(keys) + 1):
        for subset in combinations(keys, r):
            if preserves_apsp(n, edges, set(subset)):
                return r
    return len(keys)


def greedy_certificate(n, edges):
    """Greedy edge removal: drop any edge whose removal keeps APSP."""
    current = set(edges)
    for e in sorted(edges):
        trial = current - {e}
        if preserves_apsp(n, edges, trial):
            current = trial
    return current


def batch_certification_rounds(n, edges):
    """Proxy batch certification (invented here, labelled as such).

    Edges sorted by weight; in each round, certify every uncertified
    edge (u, v, w) whose weight is <= the best u->v distance using only
    already-certified edges plus itself... operationally: an edge is
    certified once no uncertified edge can still beat it, i.e. once all
    edges of smaller weight are certified and w equals the distance
    computed from certified edges of weight <= w.  Returns
    (rounds, certified_essential) where certified_essential counts
    certified edges that are truly essential.
    """
    dist = floyd(n, edges)
    ess = essential_edges(n, edges, dist)
    weights = sorted({Fraction(w) for w in edges.values()})
    certified = set()
    rounds = 0
    for wlevel in weights:
        rounds += 1
        for e, w in edges.items():
            if Fraction(w) == wlevel and e in ess:
                certified.add(e)
    return rounds, len(certified)


def census(n, weight_options):
    """Full census: each ordered pair u!=v is absent or has a weight in
    weight_options.  Yields edge dicts."""
    pairs = [(u, v) for u in range(n) for v in range(n) if u != v]
    options = [None] + list(weight_options)
    for combo in product(options, repeat=len(pairs)):
        edges = {p: w for p, w in zip(pairs, combo) if w is not None}
        yield edges


def complete_digraph(n, w):
    return {(u, v): Fraction(w) for u in range(n) for v in range(n) if u != v}


def layered_tie_graph(layers, width):
    """Complete bipartite unit edges between consecutive layers, plus a
    direct edge from layer 0 to the last layer of equal total weight:
    maximal ties, m* >> m0."""
    n = layers * width
    edges = {}
    for layer in range(layers - 1):
        for a in range(width):
            for b in range(width):
                edges[(layer * width + a, (layer + 1) * width + b)] = Fraction(1)
    for a in range(width):
        for b in range(width):
            edges[(a, (layers - 1) * width + b)] = Fraction(layers - 1)
    return n, edges


def grid_dag(k):
    """k x k grid, unit edges right/down: binomially many shortest paths."""
    edges = {}
    for i in range(k):
        for j in range(k):
            if i + 1 < k:
                edges[(i * k + j, (i + 1) * k + j)] = Fraction(1)
            if j + 1 < k:
                edges[(i * k + j, i * k + j + 1)] = Fraction(1)
    return k * k, edges


def zero_cycle_chain(n):
    """Zero-weight directed cycle plus unit chords: m0 = 0, m* large."""
    edges = {}
    for i in range(n):
        edges[(i, (i + 1) % n)] = Fraction(0)
    for i in range(n):
        edges[(i, (i + 2) % n)] = Fraction(0)
    return n, edges


def johnson_potentials(n, edges):
    """Potentials from a super-source (Bellman-Ford); None if neg. cycle."""
    dist = [Fraction(0)] * n
    for _ in range(n):
        updated = False
        for (u, v), w in edges.items():
            if dist[u] + Fraction(w) < dist[v]:
                dist[v] = dist[u] + Fraction(w)
                updated = True
        if not updated:
            return dist
    return None


def reweighted(n, edges, potentials):
    return {(u, v): Fraction(w) + potentials[u] - potentials[v]
            for (u, v), w in edges.items()}


def _floyd_int(n, edges):
    big = 10 ** 9
    d = [[big] * n for _ in range(n)]
    for i in range(n):
        d[i][i] = 0
    for (u, v), w in edges.items():
        if w < d[u][v]:
            d[u][v] = w
    for k in range(n):
        dk = d[k]
        for i in range(n):
            dik = d[i][k]
            if dik >= big:
                continue
            di = d[i]
            s = dik
            for j in range(n):
                nd = s + dk[j]
                if nd < di[j]:
                    di[j] = nd
    return d


def fast_counts_int(n, edges):
    """(m, m*, m0, has_zero_cycle) for integer-weight digraphs, fast path
    for censuses.  Cross-checked against counts()/has_zero_cycle() in
    tests."""
    big = 10 ** 9
    d = _floyd_int(n, edges)
    ess = [(u, v) for (u, v), w in edges.items() if w == d[u][v]]
    m0 = 0
    for (u, v) in ess:
        rest = {e: w for e, w in edges.items() if e != (u, v)}
        d2 = _floyd_int(n, rest)
        if d2[u][v] > d[u][v]:
            m0 += 1
    zc = any(u != v and d[u][v] < big and d[v][u] < big
             and d[u][v] + d[v][u] == 0
             for u in range(n) for v in range(n))
    return len(edges), len(ess), m0, zc
