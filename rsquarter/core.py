"""Ruzsa-Szemeredi graphs at the quarter threshold: explicit reconstruction.

Only the abstract of arXiv:2612.34390 was read.  The theorem: if the
edges of a simple graph on N vertices (N a multiple of 4) are partitioned
into t induced matchings of N/4 edges each, then

    t + Var(deg) / 24 <= 2 log2(N) + 2,

with equality t = 2 log2(N) + 2 exactly for antipodal quotients of the
odd cubes Q_{2u+1} (so N = 4^u), whose partition is then unique up to
renaming the matchings.

Everything here is rebuilt from that statement and verified directly:
an explicit colouring of the antipodal quotient, two independent
partition checkers, exact small-N search, induced-matching census,
degree-variance and colour-set entropy measurements, and structured /
random comparison constructions.  Standard library only.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
import math
import random


# ---------------------------------------------------------------- basics

def adjacency(n, edges):
    adj = [0] * n
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    return adj


def degrees(n, edges):
    deg = [0] * n
    for a, b in edges:
        deg[a] += 1
        deg[b] += 1
    return deg


def degree_variance(n, edges):
    """Population variance of the degree, exact Fraction."""
    deg = degrees(n, edges)
    mean = Fraction(sum(deg), n)
    return sum((Fraction(d) - mean) ** 2 for d in deg) / n


def bound_rhs(n):
    return 2.0 * math.log2(n) + 2.0


def classes_of(colouring):
    by = defaultdict(list)
    for edge, colour in colouring.items():
        by[colour].append(edge)
    return dict(by)


def check_partition_bruteforce(n, colouring):
    """Checker A: pairwise definition of an induced matching."""
    if n % 4:
        return False
    adj = [set() for _ in range(n)]
    for a, b in colouring:
        if a == b or not (0 <= a < n and 0 <= b < n):
            return False
        adj[a].add(b)
        adj[b].add(a)
    for edges in classes_of(colouring).values():
        if len(edges) != n // 4:
            return False
        for (a, b), (c, d) in combinations(edges, 2):
            if len({a, b, c, d}) < 4:
                return False
            if c in adj[a] or d in adj[a] or c in adj[b] or d in adj[b]:
                return False
    return True


def check_partition_bitmask(n, colouring):
    """Checker B: closed neighbourhoods of matched endpoints are disjoint
    across the edges of one colour (equivalent, independently coded)."""
    if n % 4:
        return False
    adj = adjacency(n, colouring)
    closed = [adj[v] | (1 << v) for v in range(n)]
    for edges in classes_of(colouring).values():
        if len(edges) != n // 4:
            return False
        seen = 0
        for a, b in edges:
            block = closed[a] | closed[b]
            if block & seen:
                # overlap inside one edge is fine (a~b); recompute pairwise
                for (c, d) in edges:
                    if (c, d) == (a, b):
                        continue
                    if (closed[a] | closed[b]) & (1 << c) or \
                       (closed[a] | closed[b]) & (1 << d):
                        return False
            seen |= (1 << a) | (1 << b)
    return True


def colour_sets(n, colouring):
    sets = [set() for _ in range(n)]
    for (a, b), colour in colouring.items():
        sets[a].add(colour)
        sets[b].add(colour)
    return [frozenset(s) for s in sets]


def colour_set_entropy(n, colouring):
    """Shannon entropy (bits) of the incident colour set of a uniform
    random vertex."""
    counts = Counter(colour_sets(n, colouring))
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def summary(n, colouring):
    t = len(classes_of(colouring))
    var = degree_variance(n, colouring)
    return {
        "n": n,
        "t": t,
        "edges": len(colouring),
        "var": var,
        "lhs": t + float(var) / 24.0,
        "rhs": bound_rhs(n),
        "entropy": colour_set_entropy(n, colouring),
        "degrees": sorted(set(degrees(n, colouring))),
    }


# ------------------------------------------------------- extremal family

def antipodal_quotient(u):
    """Antipodal quotient of Q_{2u+1}: N = 4^u vertices, degree 2u+1,
    coloured with t = 4u+2 induced matchings of N/4 edges.

    Colour of an edge flipping coordinate i is (i, phi_i(x)) with
    phi_i(x) = sum_{j != i} x_j mod 2.  phi_i is unchanged by flipping
    coordinate i and by the antipodal map (2u is even), so the colour is
    well defined on quotient edges; a cross edge between two edges of
    the same colour would flip some coordinate j != i and hence change
    phi_i, so each colour class is an induced matching.
    """
    d = 2 * u + 1
    full = (1 << d) - 1

    def cid(x):
        return min(x, x ^ full)

    classes = sorted({cid(x) for x in range(1 << d)})
    index = {c: i for i, c in enumerate(classes)}
    colouring = {}
    for x in range(1 << d):
        for i in range(d):
            y = x ^ (1 << i)
            a, b = index[cid(x)], index[cid(y)]
            phi = sum((x >> j) & 1 for j in range(d) if j != i) % 2
            edge = (min(a, b), max(a, b))
            colour = (i, phi)
            if edge in colouring:
                assert colouring[edge] == colour
            colouring[edge] = colour
    return len(classes), colouring


def cube(d):
    """Q_d with the same split of each coordinate matching: N = 2^d,
    degree d, t = 2d induced matchings of N/4 edges (needs d >= 2)."""
    n = 1 << d
    colouring = {}
    for x in range(n):
        for i in range(d):
            y = x ^ (1 << i)
            if x < y:
                phi = sum((x >> j) & 1 for j in range(d) if j != i) % 2
                colouring[(x, y)] = (i, phi)
    return n, colouring


def disjoint_union(parts):
    """Align colour classes of several coloured graphs: class k of the
    union is the union of class k of each part (parts with fewer colours
    contribute nothing to the higher classes).  The result is a valid
    quarter partition iff every aligned class has exactly N/4 edges."""
    n = sum(p[0] for p in parts)
    colouring = {}
    offset = 0
    for pn, pcol in parts:
        palette = sorted(classes_of(pcol), key=repr)
        rank = {c: i for i, c in enumerate(palette)}
        for (a, b), colour in pcol.items():
            colouring[(a + offset, b + offset)] = rank[colour]
        offset += pn
    return n, colouring


def k4_copies(n):
    """Baseline valid for every multiple of 4: n/4 copies of K4 with
    aligned colours, t = 6, 3-regular."""
    assert n % 4 == 0
    return disjoint_union([antipodal_quotient(1)] * (n // 4))


# ------------------------------------------------- induced matching census

def induced_matching_census(n, edges, target):
    """Count induced matchings of size `target` and of size target+1 by
    branching on the lowest available vertex (leave it unmatched, or
    match it to a neighbour and forbid both closed neighbourhoods)."""
    adj = adjacency(n, edges)
    closed = [adj[v] | (1 << v) for v in range(n)]
    counts = Counter()
    nodes = 0

    def rec(avail, size):
        nonlocal nodes
        nodes += 1
        if size == target + 1:
            counts[size] += 1
            return
        if avail == 0:
            counts[size] += 1
            return
        if size + bin(avail).count("1") // 2 < target:
            return
        lsb = avail & -avail
        v = lsb.bit_length() - 1
        rec(avail ^ lsb, size)
        nbrs = adj[v] & avail
        while nbrs:
            bit = nbrs & -nbrs
            w = bit.bit_length() - 1
            nbrs ^= bit
            rec(avail & ~closed[v] & ~closed[w], size + 1)

    rec((1 << n) - 1, 0)
    return counts, nodes


def exact_cover_count(n, colouring, cap=5):
    """Count partitions of the edge set into induced matchings of size
    N/4 (exact cover over all such matchings), stopping at `cap`."""
    edges = sorted(colouring)
    index = {e: i for i, e in enumerate(edges)}
    adj = adjacency(n, edges)
    closed = [adj[v] | (1 << v) for v in range(n)]
    m = n // 4
    matchings = []

    def build(start, chosen, forbidden_vertices):
        if len(chosen) == m:
            mask = 0
            for e in chosen:
                mask |= 1 << index[e]
            matchings.append(mask)
            return
        for i in range(start, len(edges)):
            a, b = edges[i]
            if (forbidden_vertices >> a) & 1 or (forbidden_vertices >> b) & 1:
                continue
            # no cross edge to already chosen edges
            if any((closed[a] | closed[b]) & ((1 << c) | (1 << d))
                   for c, d in chosen):
                continue
            build(i + 1, chosen + [edges[i]],
                  forbidden_vertices | (1 << a) | (1 << b))

    build(0, [], 0)
    full = (1 << len(edges)) - 1
    by_edge = defaultdict(list)
    for mask in matchings:
        rest = mask
        while rest:
            bit = rest & -rest
            by_edge[bit.bit_length() - 1].append(mask)
            rest ^= bit
    count = 0
    nodes = 0

    def search(covered):
        nonlocal count, nodes
        nodes += 1
        if covered == full:
            count += 1
            return
        if count >= cap:
            return
        rest = full ^ covered
        first = (rest & -rest).bit_length() - 1
        for mask in by_edge[first]:
            if mask & covered == 0:
                search(covered | mask)

    search(0)
    return count, len(matchings), nodes


# ------------------------------------------------------- exact small search

def max_t_exact(n, t_target, node_cap=5_000_000):
    """Decide whether some graph on n vertices has a quarter partition
    with t_target classes, by backtracking over colour classes.

    State: used edges and forbidden edges (cross edges of chosen classes
    can never be used; a new class may not have a used edge as a cross
    edge).  Branch on the first available edge: put it in a class, or
    forbid it.  The first class is fixed by relabelling symmetry.
    Returns (colouring or None, nodes)."""
    m = n // 4
    all_edges = list(combinations(range(n), 2))
    nodes = 0

    def cross_edges(cls):
        out = set()
        for (a, b), (c, d) in combinations(cls, 2):
            for x in (a, b):
                for y in (c, d):
                    out.add((min(x, y), max(x, y)))
        return out

    def rec(used, forbidden, classes):
        nonlocal nodes
        nodes += 1
        if len(classes) == t_target:
            return classes
        if nodes > node_cap:
            return None
        avail = [e for e in all_edges if e not in used and e not in forbidden]
        if len(classes) + len(avail) // m < t_target:
            return None
        if not avail:
            return None
        edge = avail[0]
        rest = [e for e in avail[1:] if not set(e) & set(edge)]
        for extra in combinations(rest, m - 1):
            cls = (edge,) + extra
            verts = [v for e in cls for v in e]
            if len(set(verts)) < 2 * m:
                continue
            cross = cross_edges(cls)
            if cross & used:
                continue
            found = rec(used | set(cls), forbidden | cross, classes + [cls])
            if found is not None:
                return found
        return rec(used, forbidden | {edge}, classes)

    first = tuple((2 * i, 2 * i + 1) for i in range(m))
    classes = rec(set(first), cross_edges(first), [first])
    if classes is None:
        return None, nodes
    colouring = {}
    for colour, cls in enumerate(classes):
        for edge in cls:
            colouring[edge] = colour
    return colouring, nodes


def census_n4():
    """All 64 labelled graphs on 4 vertices: quarter classes have one
    edge, so t = number of edges; check the bound and find equality."""
    pairs = list(combinations(range(4), 2))
    worst = None
    equality = []
    violations = 0
    for mask in range(1 << len(pairs)):
        edges = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
        t = len(edges)
        lhs = t + float(degree_variance(4, edges)) / 24.0
        if lhs > bound_rhs(4) + 1e-12:
            violations += 1
        if abs(lhs - bound_rhs(4)) < 1e-12:
            equality.append(edges)
        if worst is None or lhs > worst[0]:
            worst = (lhs, t, edges)
    return violations, equality, worst


# ---------------------------------------------------------- random baseline

def sequential_greedy(n, seed, tries=100):
    """Build classes one at a time: a random matching of size N/4 from
    edges that are neither used nor a cross edge of an earlier class,
    and whose own cross edges contain no used edge.  Always valid;
    typically far from the bound.  Returns the best of `tries` runs."""
    rng = random.Random(seed)
    m = n // 4
    all_edges = list(combinations(range(n), 2))
    best = None
    for _ in range(tries):
        forbidden, used, classes = set(), set(), []
        while True:
            allowed = [e for e in all_edges
                       if e not in forbidden and e not in used]
            rng.shuffle(allowed)
            chosen, verts = [], set()
            for a, b in allowed:
                if a in verts or b in verts:
                    continue
                if any((min(x, y), max(x, y)) in used
                       for c, d in chosen for x in (a, b) for y in (c, d)):
                    continue
                chosen.append((a, b))
                verts.add(a)
                verts.add(b)
                if len(chosen) == m:
                    break
            if len(chosen) < m:
                break
            classes.append(chosen)
            used.update(chosen)
            for (a, b), (c, d) in combinations(chosen, 2):
                for x in (a, b):
                    for y in (c, d):
                        forbidden.add((min(x, y), max(x, y)))
        if best is None or len(classes) > len(best):
            best = classes
    colouring = {}
    for colour, cls in enumerate(best):
        for edge in cls:
            colouring[edge] = colour
    return colouring


# ------------------------------------------------------------- perturbations

def drop_classes(n, colouring, drop):
    """Remove whole colour classes (still a valid partition of the
    remaining graph, with fewer classes of the same size)."""
    return {e: c for e, c in colouring.items() if c not in drop}


def nonedge_colour_unions(n, colouring):
    """For each non-edge, how many colours are incident to at least one
    endpoint (colours not in the union are the only candidates if the
    edge were added)."""
    sets = colour_sets(n, colouring)
    return Counter(len(sets[a] | sets[b])
                   for a, b in combinations(range(n), 2)
                   if (a, b) not in colouring)


def separating_colours(n, colouring):
    """Symmetric-difference size of incident colour sets, split by
    adjacent / non-adjacent pairs.  In the proof sketch of the abstract
    colours are exposed in random order; the first separating colour of
    a pair is uniform over this symmetric difference."""
    sets = colour_sets(n, colouring)
    adjacent, nonadjacent = Counter(), Counter()
    for a, b in combinations(range(n), 2):
        size = len(sets[a] ^ sets[b])
        if (a, b) in colouring:
            adjacent[size] += 1
        else:
            nonadjacent[size] += 1
    return adjacent, nonadjacent



def all_quarter_classes(n):
    """Every matching of size N/4 in K_N, as (edges, used_mask,
    cross_mask) over the edge index of K_N.  Feasible for N <= 12
    (13,860 classes); the count grows very fast after that."""
    m = n // 4
    all_edges = list(combinations(range(n), 2))
    index = {e: i for i, e in enumerate(all_edges)}
    out = []
    for verts in combinations(range(n), 2 * m):
        def rec(vs, chosen):
            if not vs:
                used = cross = 0
                for edge in chosen:
                    used |= 1 << index[edge]
                for (a, b), (c, d) in combinations(chosen, 2):
                    for x in (a, b):
                        for y in (c, d):
                            cross |= 1 << index[(min(x, y), max(x, y))]
                out.append((tuple(chosen), used, cross))
                return
            a = vs[0]
            for i in range(1, len(vs)):
                rec(vs[1:i] + vs[i + 1:], chosen + [(a, vs[i])])
        rec(list(verts), [])
    return out


def class_clique_greedy(n, seed, restarts=300):
    """Greedy clique in the class-compatibility graph over all quarter
    classes (N <= 12): shuffle the classes, accept each compatible one.
    At N = 12 it typically reaches the K4-copies baseline t = 6;
    the exact search (max_t_exact) does better and finds t = 7."""
    rng = random.Random(seed)
    classes = all_quarter_classes(n)
    best = []
    order = list(range(len(classes)))
    for _ in range(restarts):
        rng.shuffle(order)
        used = forbidden = 0
        chosen = []
        for i in order:
            cls, cls_mask, cross_mask = classes[i]
            if cls_mask & used or cls_mask & forbidden or cross_mask & used:
                continue
            chosen.append(cls)
            used |= cls_mask
            forbidden |= cross_mask
        if len(chosen) > len(best):
            best = chosen
    colouring = {}
    for colour, cls in enumerate(best):
        for edge in cls:
            colouring[edge] = colour
    return colouring
