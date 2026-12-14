"""Minimum vertex cover, exact and fast, for batches of graphs (N <= 40).

Reads the batch from /input/<id>.in (the only file in /input) and writes
one answer per line to /output/<id>.out.

Method, per connected component (isolated vertices never need covering):
  * bipartite components up to average degree 13: Koenig's theorem --
    the answer is the size of a maximum matching, seeded greedily and
    finished with Kuhn's augmenting-path search from the smaller side;
  * everything else: a maximum independent set is a maximum clique of the
    complement graph, found by a bitset branch-and-bound (BBMC style):
    greedy colouring of the complement (colour classes are cliques of the
    original graph, built with integer bitmask intersections) gives a
    per-class upper bound that prunes the search.  The cover size is
    n - (maximum independent set size).  A min-degree greedy independent
    set seeds the lower bound.  On sparse/medium components the vertices
    are first relabelled by ascending degree (the colouring then picks
    low-degree vertices first and bounds much tighter), and leaves are
    stripped by the standard reduction (a leaf and its neighbour can
    both go, raising the independent-set size by one) before searching.

Adjacency is one Python int bitmask per vertex, so duplicate or reversed
edge lines collapse automatically.  Pure standard library.
"""

import os
import sys

sys.setrecursionlimit(10000)

BIT = [1 << i for i in range(64)]


def mis_bbmc(adj, edges2=None):
    """Size of a maximum independent set of the graph given by bitmasks."""
    n = len(adj)
    if edges2 is None:
        edges2 = sum(map(int.bit_count, adj))
    # Relabelling vertices by ascending degree makes the greedy colouring
    # below pick low-degree vertices first, which tightens the bound a
    # lot on sparse/medium graphs with varied degrees (measured ~2x on
    # random graphs of average degree 3-8).  It does not pay on dense
    # graphs or when all degrees are (nearly) equal, so only do it then.
    added = 0
    degs = None
    if n >= 20 and edges2 <= 9 * n:
        degs = [a.bit_count() for a in adj]
        if min(degs) <= 1:
            # Leaf/isolated reduction: some maximum independent set
            # contains every isolated vertex, and for a leaf v with
            # neighbour u some maximum independent set contains v, so
            # v and u can both be removed and the answer raised by one.
            # Repeat; on sparse graphs this shrinks the core a lot.
            alive = (1 << n) - 1
            stack = [v for v in range(n) if degs[v] <= 1]
            while stack:
                v = stack.pop()
                if not (alive >> v) & 1:
                    continue
                if degs[v] == 0:
                    alive ^= BIT[v]
                    added += 1
                elif degs[v] == 1:
                    u = (adj[v] & alive).bit_length() - 1
                    alive &= ~(BIT[v] | BIT[u])
                    added += 1
                    m = adj[u] & alive
                    while m:
                        b = m & -m
                        w = b.bit_length() - 1
                        m ^= b
                        degs[w] -= 1
                        if degs[w] <= 1:
                            stack.append(w)
            if not alive:
                return added
            if alive != (1 << n) - 1:
                verts = []
                m = alive
                while m:
                    b = m & -m
                    verts.append(b.bit_length() - 1)
                    m ^= b
                # Degree-ascending order for the colouring, for free:
                # degs was maintained during the reduction.
                verts.sort(key=degs.__getitem__)
                idx = [0] * n
                for i, v in enumerate(verts):
                    idx[v] = i
                radj = [0] * len(verts)
                for i, v in enumerate(verts):
                    mm = adj[v] & alive
                    lm = 0
                    while mm:
                        b = mm & -mm
                        lm |= BIT[idx[b.bit_length() - 1]]
                        mm ^= b
                    radj[i] = lm
                adj = radj
                n = len(adj)
                degs = None  # already degree-ordered above
        if degs is not None and max(degs) - min(degs) < 2:
            degs = None
    if degs is not None:
        order = sorted(range(n), key=degs.__getitem__)
        idx = [0] * n
        for i, v in enumerate(order):
            idx[v] = i
        radj = [0] * n
        for i, v in enumerate(order):
            m = adj[v]
            lm = 0
            while m:
                b = m & -m
                lm |= BIT[idx[b.bit_length() - 1]]
                m ^= b
            radj[i] = lm
        adj = radj
    full = (1 << n) - 1
    # Complement adjacency (no self loops): independent sets of adj are
    # cliques of cadj.
    cadj = [full & ~adj[v] & ~BIT[v] for v in range(n)]

    # Lower bound: greedy independent set, always taking a vertex of
    # fewest neighbours left.
    mask = full
    best = 0
    bl = int.bit_length
    while mask:
        bv = -1
        bd = 999
        m = mask
        while m:
            b = m & -m
            v = bl(b) - 1
            d = (adj[v] & mask).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
            m ^= b
        best += 1
        mask &= ~(adj[bv] | BIT[bv])

    def expand(P, depth, adj=adj, cadj=cadj, bl=int.bit_length):
        # P: candidate vertices (bitmask) that may still extend the clique
        # of the complement built so far, of size `depth`.
        nonlocal best
        # Greedy colouring of the complement restricted to P.  A colour
        # class is a clique of the original graph: starting from a vertex,
        # the next vertex of the class must be adjacent (in adj) to every
        # vertex already in the class, which the running intersection
        # `cand &= adj[v]` enforces.  Classes are kept as bitmasks in
        # colour order; a vertex in class i (0-based) can extend the
        # clique to at most depth + i + 1.
        classes = []
        append = classes.append
        uncolored = P
        while uncolored:
            cand = uncolored
            cmask = 0
            while cand:
                b = cand & -cand
                cmask |= b
                cand &= adj[bl(b) - 1]
            append(cmask)
            uncolored ^= cmask
        # Branch on vertices from the highest colour class down; once the
        # bound cannot beat `best`, no earlier class can either.
        color = len(classes)
        for cmask in reversed(classes):
            if depth + color <= best:
                return
            color -= 1
            m = cmask
            while m:
                b = m & -m
                v = bl(b) - 1
                m ^= b
                new_p = P & cadj[v]
                if new_p:
                    expand(new_p, depth + 1)
                elif depth + 1 > best:
                    best = depth + 1
                P ^= b

    expand(full, 0)
    return best + added


def bipartite_cover(adj):
    """Cover size via Koenig if the graph is bipartite, else None.

    The caller only uses this where matching beats branch-and-bound;
    very dense bipartite graphs are handled faster by mis_bbmc.
    """
    n = len(adj)
    # Two-colouring by bitmask frontier expansion: each vertex enters a
    # frontier once, so this is O(n) Python steps regardless of density.
    # An edge inside one colour class shows up as a frontier neighbour
    # already in that class.  `left` accumulates the smaller colour
    # class of each component, as a bitmask.
    seen = 0
    left = 0
    for s in range(n):
        if (seen >> s) & 1 or not adj[s]:
            continue
        sides = [BIT[s], 0]
        comp_seen = BIT[s]
        frontier = BIT[s]
        cur = 0
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            if nb & sides[cur]:
                return None
            nxt = nb & ~comp_seen
            if not nxt:
                break
            cur ^= 1
            sides[cur] |= nxt
            comp_seen |= nxt
            frontier = nxt
        seen |= comp_seen
        if sides[0].bit_count() <= sides[1].bit_count():
            left |= sides[0]
        else:
            left |= sides[1]
    # Maximum matching from the smaller colour classes, fewest
    # neighbours first.  A greedy maximal matching seeds it, so Kuhn
    # augmenting paths only run for the leftovers (usually none on
    # random graphs).
    nbrs = [None] * n
    lens = [0] * n
    lefts = []
    m = left
    while m:
        b = m & -m
        u = b.bit_length() - 1
        m ^= b
        lst = []
        mm = adj[u]
        while mm:
            bb = mm & -mm
            lst.append(bb.bit_length() - 1)
            mm ^= bb
        nbrs[u] = lst
        lens[u] = len(lst)
        lefts.append(u)
    lefts.sort(key=lens.__getitem__)
    match_r = [-1] * n
    match_l = [-1] * n
    matching = 0
    for u in lefts:
        for v in nbrs[u]:
            if match_r[v] == -1:
                match_r[v] = u
                match_l[u] = v
                matching += 1
                break
    seen = None
    token = 0

    def augment(u, tok):
        for v in nbrs[u]:
            if seen[v] == tok:
                continue
            seen[v] = tok
            w = match_r[v]
            if w == -1 or augment(w, tok):
                match_r[v] = u
                match_l[u] = v
                return True
        return False

    for u in lefts:
        if match_l[u] == -1:
            if seen is None:
                seen = [0] * n
            token += 1
            if augment(u, token):
                matching += 1
    return matching


def component_cover(adj):
    """Minimum vertex cover size of one connected component (no isolates)."""
    n = len(adj)
    if n == 1:
        return 0
    edges2 = sum(map(int.bit_count, adj))
    if edges2 == n * (n - 1):  # clique: cover is all but one vertex
        return n - 1
    if edges2 <= 13 * n:  # matching wins if bipartite up to this density
        cover = bipartite_cover(adj)
        if cover is not None:
            return cover
    return n - mis_bbmc(adj, edges2)


def cover_size(n, adj):
    """Minimum vertex cover size of a whole graph, component by component."""
    full = (1 << n) - 1
    rem = 0
    for v in range(n):
        if adj[v]:
            rem |= BIT[v]
    total = 0
    while rem:
        # Grow one connected component by bitmask frontier expansion.
        comp = rem & -rem
        frontier = comp
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nb & ~comp
            comp |= frontier
        rem &= ~comp
        if comp == full:
            total += component_cover(adj)
        else:
            # Relabel the component's vertices to 0..k-1.
            verts = []
            m = comp
            while m:
                b = m & -m
                verts.append(b.bit_length() - 1)
                m ^= b
            idx = [0] * n
            for i, v in enumerate(verts):
                idx[v] = i
            ladj = []
            for v in verts:
                mm = adj[v] & comp
                lm = 0
                while mm:
                    b = mm & -mm
                    lm |= BIT[idx[b.bit_length() - 1]]
                    mm ^= b
                ladj.append(lm)
            total += component_cover(ladj)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    i = 1
    out = []
    append = out.append
    bit = BIT
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = iter(nums[i:i + 2 * m])
        i += 2 * m
        for u, v in zip(seg, seg):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        append(str(cover_size(n, adj)))
    return "\n".join(out) + "\n"


def main():
    if os.path.isdir("/input"):
        names = [name for name in os.listdir("/input")
                 if name.endswith(".in")]
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            data = fh.read()
        os.makedirs("/output", exist_ok=True)
        out_path = os.path.join("/output", name[:-3] + ".out")
    elif len(sys.argv) >= 3:
        # Local testing only; grading always provides /input.
        with open(sys.argv[1], "rb") as fh:
            data = fh.read()
        out_path = sys.argv[2]
    else:
        return
    with open(out_path, "w") as fh:
        fh.write(solve(data))


if __name__ == "__main__":
    main()
