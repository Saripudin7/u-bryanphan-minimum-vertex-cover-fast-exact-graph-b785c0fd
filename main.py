# SPDX-License-Identifier: MIT
"""Exact minimum vertex cover sizes for batches of small graphs.

Minimum vertex cover = N - maximum independent set (MIS).  Each graph
is split into connected components and every component is solved
exactly with a bitmask branch-and-bound search, chosen by density:

* sparse components (average degree at most 3): branch on a vertex of
  maximum degree -- take it into the independent set (removing it and
  its neighbours) or leave it out -- taking degree-0/1 vertices
  immediately, which is always safe;
* denser components: a maximum-clique search on the complement graph
  (a clique there is an independent set here), bounded by a greedy
  colouring of the complement, i.e. a partition of the candidates into
  cliques of the original graph, each contributing at most one vertex
  to an independent set.

Greedy independent sets (minimum-degree first, plus a few deterministic
shuffled orders on larger components) seed the incumbent both searches
prune against.  Duplicate edges, isolated vertices and edgeless
graphs are handled.

Input/output follow the brief: the single file in the input directory
(MAKEFUN_INPUT_DIR, default /input) holds T then T graphs; answers go
one per line to the matching .out file in MAKEFUN_OUTPUT_DIR
(default /output).
"""

import os
from random import Random


def _greedy_best(adj, cand):
    """Size of a good greedy independent set inside cand (lower bound)."""
    rest = cand
    best = 0
    while rest:
        m = rest
        pick = -1
        pick_deg = 100
        pick_nb = 0
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & rest
            d = nb.bit_count()
            if d < pick_deg:
                pick_deg = d
                pick = v
                pick_nb = nb
        best += 1
        rest &= ~((1 << pick) | pick_nb)
    if cand.bit_count() >= 20:
        verts = []
        m = cand
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        rng = Random(cand * 2654435761 & 0xFFFFFFFF)
        order = verts[:]
        for _ in range(4):
            rng.shuffle(order)
            blocked = 0
            size = 0
            for v in order:
                bit = 1 << v
                if not blocked & bit:
                    size += 1
                    blocked |= bit | adj[v]
            if size > best:
                best = size
    return best


def _mis_sparse(adj, cand):
    """Exact MIS size by branching on a maximum-degree vertex."""
    best = _greedy_best(adj, cand)
    stack = [(cand, 0)]
    while stack:
        cand, cur = stack.pop()
        while cand:
            m = cand
            vmax = -1
            dmax = -1
            leaf = -1
            leaf_nb = 0
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & cand
                d = nb.bit_count()
                if d <= 1:
                    leaf = v
                    leaf_nb = nb
                    break
                if d > dmax:
                    dmax = d
                    vmax = v
            if leaf < 0:
                break
            cur += 1
            cand &= ~((1 << leaf) | leaf_nb)
        if not cand:
            if cur > best:
                best = cur
            continue
        if cur + cand.bit_count() <= best:
            continue
        stack.append((cand ^ (1 << vmax), cur))
        stack.append((cand & ~((1 << vmax) | adj[vmax]), cur + 1))
    return best


def _mis_dense(adj, cand):
    """Exact MIS size as a maximum clique of the complement graph.

    Candidates are coloured greedily in the complement graph: each
    colour class is a clique of the original graph, so an independent
    set takes at most one vertex per colour and the colour number of
    a vertex bounds what its branch can still add.
    """
    best = _greedy_best(adj, cand)

    def expand(cur, cand):
        nonlocal best
        # Greedy colouring: avail keeps only original-graph neighbours
        # of every vertex already given this colour.
        verts = []
        colors = []
        rem = cand
        color = 0
        while rem:
            color += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colors.append(color)
                rem ^= lsb
                avail &= adj[v]
        if cur + colors[-1] <= best:
            return
        pref = 0
        prefs = []
        for v in verts:
            prefs.append(pref)
            pref |= 1 << v
        for i in range(len(verts) - 1, -1, -1):
            if cur + colors[i] <= best:
                return
            v = verts[i]
            # Earlier candidates that are not neighbours of v here are
            # its neighbours in the complement graph.
            new = prefs[i] & ~adj[v]
            if new:
                expand(cur + 1, new)
            elif cur + 1 > best:
                best = cur + 1

    expand(0, cand)
    return best


def solve_graph(n, adj):
    """Exact minimum vertex cover size of one graph."""
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    if not active:
        return 0
    # Isolated vertices belong to every maximum independent set.
    mis = n - active.bit_count()
    rest = active
    while rest:
        # Extract one connected component.
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            m = frontier
            while m:
                bit = m & -m
                nxt |= adj[bit.bit_length() - 1]
                m ^= bit
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        cnt = comp.bit_count()
        deg_sum = 0
        m = comp
        while m:
            bit = m & -m
            deg_sum += (adj[bit.bit_length() - 1] & comp).bit_count()
            m ^= bit
        if deg_sum <= 3 * cnt:
            mis += _mis_sparse(adj, comp)
        else:
            mis += _mis_dense(adj, comp)
    return n - mis


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = sorted(os.listdir(in_dir))[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = list(map(int, fh.read().split()))
    pos = 1
    answers = []
    for _ in range(data[0]):
        n = data[pos]
        m = data[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = data[pos]
            v = data[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
