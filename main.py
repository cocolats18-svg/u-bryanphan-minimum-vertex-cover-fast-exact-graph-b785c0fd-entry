"""Exact minimum vertex cover size for a batch of small undirected graphs.

Minimum vertex cover = N - (maximum independent set size), and a maximum
independent set of G is a maximum clique of the complement of G.  Each graph
is first reduced (isolated vertices and leaves are settled immediately, and
connected components are solved apart); each remaining component is solved
with a Tomita-style maximum-clique branch and bound on the complement graph,
using bitmask adjacency and a greedy-colouring upper bound (a clique cover
of the original graph).  A few greedy heuristics seed the incumbent so the
search usually only has to prove optimality.
"""

import os


def _greedy_independent(adj, mask, reverse):
    """Size of a greedy independent set: repeatedly take a vertex of
    smallest degree inside the remaining graph, drop it and its neighbours."""
    size = 0
    while mask:
        pick = -1
        pick_deg = 100
        rest = mask
        while rest:
            lsb = rest & -rest
            v = lsb.bit_length() - 1
            deg = (adj[v] & mask).bit_count()
            if deg < pick_deg or (reverse and deg == pick_deg):
                pick = v
                pick_deg = deg
                if deg == 0:
                    break
            rest &= ~lsb
        size += 1
        mask &= ~(adj[pick] | (1 << pick))
    return size


def _colour(comp, cand):
    """Greedy colouring of the complement graph restricted to `cand`.

    Returns (coded, colours): coded lists vertices colour class by colour
    class, each entry packing (colour << 6) | vertex.  A clique inside the
    first i+1 entries has at most the i-th entry's colour vertices, which
    is the branch-and-bound bound.  Vertices sharing a colour are pairwise
    non-adjacent in the complement, i.e. they form a clique of the original
    graph, so this is a clique cover of the original.
    """
    coded = []
    colour = 0
    rest = cand
    while rest:
        colour += 1
        avail = rest
        base = colour << 6
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            coded.append(base | v)
            rest &= ~lsb
            avail &= ~lsb
            avail &= ~comp[v]
    return coded, colour


def _alpha_component(adj, verts):
    """Maximum independent set size of one connected component.

    `adj` is the whole graph's bitmask adjacency; `verts` the component's
    vertex list.  Vertices are relabelled by increasing degree so the
    complement colouring sees high-degree vertices first, and the component
    is solved as a maximum clique problem on its complement graph with a
    Tomita-style branch and bound.
    """
    verts.sort(key=lambda v: adj[v].bit_count())
    n = len(verts)
    full = (1 << n) - 1
    # Complement adjacency in local labels.
    comp = [0] * n
    for i, v in enumerate(verts):
        row = 0
        av = adj[v]
        for j, u in enumerate(verts):
            if j != i and not (av >> u) & 1:
                row |= 1 << j
        comp[i] = row
    # Local original adjacency, for the greedy incumbent.
    local = [full & ~comp[i] & ~(1 << i) for i in range(n)]
    best = _greedy_independent(local, full, False)
    alt = _greedy_independent(local, full, True)
    if alt > best:
        best = alt

    coded, colours = _colour(comp, full)
    if colours <= best:
        return best

    def expand(cand, size, coded):
        nonlocal best
        for i in range(len(coded) - 1, -1, -1):
            code = coded[i]
            if size + (code >> 6) <= best:
                return
            v = code & 63
            new = cand & comp[v]
            if new:
                sub, sub_colours = _colour(comp, new)
                if size + 1 + sub_colours > best:
                    expand(new, size + 1, sub)
            elif size + 1 > best:
                best = size + 1
            cand &= ~(1 << v)

    expand(full, 0, coded)
    return best


def _alpha(adj, mask):
    """Maximum independent set size of the subgraph induced by `mask`."""
    total = 0
    # Kernel: an isolated vertex is always taken; for a leaf v with sole
    # neighbour u, some maximum independent set contains v, so take v and
    # drop both.  Repeat until every remaining vertex has degree >= 2.
    changed = True
    while changed and mask:
        changed = False
        rest = mask
        while rest:
            lsb = rest & -rest
            rest &= ~lsb
            if not mask & lsb:
                continue  # already settled earlier in this scan
            v = lsb.bit_length() - 1
            nbrs = adj[v] & mask
            if not nbrs:
                total += 1
                mask &= ~lsb
                changed = True
            elif not nbrs & (nbrs - 1):
                total += 1
                mask &= ~lsb & ~nbrs
                changed = True
    if not mask:
        return total
    # Solve connected components apart.
    while mask:
        seed = mask & -mask
        comp_mask = seed
        frontier = seed
        while frontier:
            lsb = frontier & -frontier
            frontier &= ~lsb
            new = adj[lsb.bit_length() - 1] & mask & ~comp_mask
            comp_mask |= new
            frontier |= new
        mask &= ~comp_mask
        verts = []
        rest = comp_mask
        while rest:
            lsb = rest & -rest
            verts.append(lsb.bit_length() - 1)
            rest &= ~lsb
        if len(verts) == 1:
            total += 1
        else:
            total += _alpha_component(adj, verts)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = os.listdir(in_dir)
    name = next((f for f in sorted(names) if f.endswith(".in")), sorted(names)[0])
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))

    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(n - _alpha(adj, (1 << n) - 1)))

    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
