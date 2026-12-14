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

def max_clique(adj, n):
    """Size of a maximum clique. adj[v] is a bitmask of v's neighbours
    (not including v itself)."""
    if n == 0:
        return 0

    # Greedy lower bound: grow a maximal clique from every start vertex,
    # always extending with the highest-degree candidate available.
    best = 1
    full = (1 << n) - 1
    for start in range(n):
        cand = adj[start]
        size = 1
        while cand:
            # pick candidate with most neighbours inside cand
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

    # Colour-sort: returns (vertices, colours) with colours non-decreasing.
    # Vertices sharing a colour form an independent set, so a clique inside
    # the first i vertices has size at most colours[i].
    def colour_sort(p):
        verts = []
        colours = []
        colour = 0
        rest = p
        while rest:
            colour += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colours.append(colour)
                rest ^= lsb
                avail &= ~lsb
                avail &= ~adj[v]
        return verts, colours

    def expand(depth, p):
        nonlocal best
        verts, colours = colour_sort(p)
        for i in range(len(verts) - 1, -1, -1):
            if depth + colours[i] <= best:
                return
            v = verts[i]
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

def bipartite_min_cover(adj_list, comp, colour):
    """Minimum vertex cover size (= maximum matching size) of a bipartite
    component. colour maps vertex -> 0/1."""
    match_to = {}  # right vertex -> left vertex

    def try_augment(u, seen):
        for w in adj_list[u]:
            if colour[w] != 1 or w in seen:
                continue
            seen.add(w)
            if w not in match_to or try_augment(match_to[w], seen):
                match_to[w] = u
                return True
        return False

    matching = 0
    for u in comp:
        if colour[u] == 0 and try_augment(u, set()):
            matching += 1
    return matching


# --------------------------------------------------------------------------
# One graph
# --------------------------------------------------------------------------

def min_vertex_cover(n, edges):
    if n == 0:
        return 0
    adj_mask = [0] * n
    adj_list = [[] for _ in range(n)]
    for u, v in edges:
        if u == v:
            continue
        bit_u = 1 << u
        bit_v = 1 << v
        if not adj_mask[u] & bit_v:
            adj_mask[u] |= bit_v
            adj_mask[v] |= bit_u
            adj_list[u].append(v)
            adj_list[v].append(u)

    total = 0
    unseen = (1 << n) - 1
    while unseen:
        # Extract one connected component (BFS over bitmasks).
        lsb = unseen & -unseen
        seed = lsb.bit_length() - 1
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

        comp = []
        m = comp_mask
        while m:
            b = m & -m
            comp.append(b.bit_length() - 1)
            m ^= b
        k = len(comp)
        if k == 1:
            continue  # isolated vertex: cover contribution 0

        # Bipartite? 2-colour the component.
        colour = {comp[0]: 0}
        stack = [comp[0]]
        bipartite = True
        while stack and bipartite:
            u = stack.pop()
            for w in adj_list[u]:
                cw = colour.get(w)
                if cw is None:
                    colour[w] = colour[u] ^ 1
                    stack.append(w)
                elif cw == colour[u]:
                    bipartite = False
                    break
        if bipartite:
            total += bipartite_min_cover(adj_list, comp, colour)
            continue

        # Complement graph on the component, relabelled 0..k-1, then
        # min cover = k - max independent set = k - max clique(complement).
        index = {v: i for i, v in enumerate(comp)}
        comp_adj = [0] * k
        for i, v in enumerate(comp):
            mask = 0
            nbrs = adj_mask[v]
            for j, w in enumerate(comp):
                if j != i and not (nbrs >> w) & 1:
                    mask |= 1 << j
            comp_adj[i] = mask
        total += k - max_clique(comp_adj, k)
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
