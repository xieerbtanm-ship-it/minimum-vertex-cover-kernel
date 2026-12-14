#!/usr/bin/env python3
"""Exact minimum vertex cover for graphs with at most 40 vertices.

Method
------
Minimum vertex cover = N - (maximum independent set), and a maximum
independent set in G is a maximum clique in the complement of G.  Each
connected component is handled separately:

* bipartite components are solved exactly in polynomial time by Koenig's
  theorem (minimum vertex cover = maximum matching), and
* other components go to a bitmask branch-and-bound maximum-clique search
  (Tomita-style greedy colouring bound) on the complement graph, with all
  vertex sets held in Python integers.

Input/output: the batch is read from the only file in MAKEFUN_INPUT_DIR
(default /input) and answers are written to MAKEFUN_OUTPUT_DIR
(default /output) under the same stem with a .out extension.
"""

import os
import sys
from pathlib import Path

sys.setrecursionlimit(10000)


# --------------------------------------------------------------------------
# Maximum clique (bitmask branch and bound with greedy colouring bound)
# --------------------------------------------------------------------------

def max_clique(adj, verts, full):
    """Size of a maximum clique. adj[v] is a bitmask of v's neighbours
    (original vertex labels, not including v); verts lists the component's
    vertices and full is their combined bitmask."""
    n = len(verts)
    if n == 0:
        return 0

    # Greedy lower bound: grow a maximal clique from each of the
    # highest-degree start vertices, always extending with the candidate
    # that has the most neighbours inside the candidate set.  Profiling
    # showed starting from every vertex cost more than the extra search
    # it saved; the top few starts keep almost all of the bound quality.
    order = sorted(verts, key=lambda v: adj[v].bit_count(), reverse=True)
    best = 1
    for start in order[:8]:
        cand = adj[start]
        size = 1
        while cand:
            pick = -1
            pick_deg = -1
            c = cand
            while c:
                lsb = c & -c
                v = lsb.bit_length() - 1
                d = (adj[v] & cand).bit_count()
                if d > pick_deg:
                    pick_deg = d
                    pick = v
                c ^= lsb
            size += 1
            cand &= adj[pick]
        if size > best:
            best = size
            if best == n:
                return n

    # Branch and bound.  Each node greedy-colours its candidate set
    # (vertices sharing a colour form an independent set, so a clique
    # within the first i coloured vertices has size at most colours[i])
    # and branches on the vertices in reverse colour order.
    def expand(depth, p):
        nonlocal best
        verts_c = []
        colours = []
        colour = 0
        rest = p
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts_c.append(v)
                colours.append(colour)
                rest ^= lsb
                avail &= ~(adj[v] | lsb)
        for i in range(len(verts_c) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = verts_c[i]
            new_p = p & adj[v]
            if new_p:
                expand(depth + 1, new_p)
            elif depth + 1 > best:
                best = depth + 1
            p ^= 1 << v

    expand(0, full)
    return best


# --------------------------------------------------------------------------
# Bipartite components: Koenig's theorem via augmenting-path matching
# --------------------------------------------------------------------------

def bipartite_min_cover(adj_mask, left_mask, right_mask):
    """Minimum vertex cover size (= maximum matching size) of a bipartite
    component given as left/right vertex bitmasks."""
    match_to = {}  # right vertex -> left vertex
    seen = 0       # right vertices visited by the current augment search

    def try_augment(u):
        nonlocal seen
        nbrs = adj_mask[u] & right_mask & ~seen
        while nbrs:
            lsb = nbrs & -nbrs
            w = lsb.bit_length() - 1
            seen |= lsb
            if w not in match_to or try_augment(match_to[w]):
                match_to[w] = u
                return True
            nbrs ^= lsb
        return False

    matching = 0
    left = left_mask
    while left:
        lsb = left & -left
        seen = 0
        if try_augment(lsb.bit_length() - 1):
            matching += 1
        left ^= lsb
    return matching


# --------------------------------------------------------------------------
# One graph
# --------------------------------------------------------------------------

def min_vertex_cover(n, edges):
    if n == 0:
        return 0
    adj_mask = [0] * n
    for u, v in edges:
        if u == v:
            continue
        bit_u = 1 << u
        bit_v = 1 << v
        if not adj_mask[u] & bit_v:
            adj_mask[u] |= bit_v
            adj_mask[v] |= bit_u

    total = 0
    unseen = (1 << n) - 1
    while unseen:
        # Extract one connected component (BFS over bitmasks).
        lsb = unseen & -unseen
        comp_mask = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj_mask[b.bit_length() - 1]
                f ^= b
            frontier = nxt & ~comp_mask
            comp_mask |= frontier
        unseen &= ~comp_mask

        k = comp_mask.bit_count()
        if k == 1:
            continue  # isolated vertex: cover contribution 0

        # Bipartite? 2-colour by BFS levels over bitmasks: a component is
        # non-bipartite iff some vertex has a neighbour of its own colour.
        colour_masks = [lsb, 0]
        frontier = lsb
        seen_mask = lsb
        side = 0
        bipartite = True
        while frontier and bipartite:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                if adj_mask[v] & colour_masks[side]:
                    bipartite = False
                    break
                nxt |= adj_mask[v]
                f ^= b
            nxt &= ~seen_mask
            side ^= 1
            colour_masks[side] |= nxt
            seen_mask |= nxt
            frontier = nxt
        if bipartite:
            total += bipartite_min_cover(adj_mask, colour_masks[0],
                                          colour_masks[1])
            continue

        # Complement graph on the component, keeping original labels:
        # min cover = k - max independent set = k - max clique(complement).
        comp = []
        comp_adj = [0] * n
        m = comp_mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            comp.append(v)
            comp_adj[v] = comp_mask & ~adj_mask[v] & ~b
            m ^= b
        total += k - max_clique(comp_adj, comp, comp_mask)
    return total


# --------------------------------------------------------------------------
# Batch I/O
# --------------------------------------------------------------------------

def solve_text(text):
    data = list(map(int, text.split()))
    if not data:
        return ""
    pos = 0
    t = data[pos]
    pos += 1
    answers = []
    for _ in range(t):
        n = data[pos]
        m = data[pos + 1]
        pos += 2
        edges = []
        for _ in range(m):
            edges.append((data[pos], data[pos + 1]))
            pos += 2
        answers.append(str(min_vertex_cover(n, edges)))
    return "\n".join(answers) + ("\n" if answers else "")


def main():
    in_dir = Path(os.environ.get("MAKEFUN_INPUT_DIR", "/input"))
    out_dir = Path(os.environ.get("MAKEFUN_OUTPUT_DIR", "/output"))
    files = sorted(p for p in in_dir.iterdir() if p.is_file())
    if not files:
        return
    src = files[0]
    result = solve_text(src.read_text())
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / (src.stem + ".out")).write_text(result)


if __name__ == "__main__":
    main()
