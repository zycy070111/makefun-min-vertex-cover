#!/usr/bin/env python3
"""Exact minimum vertex cover for batches of small undirected graphs.

Input (stdin, or each /input/<id>.in file):
    T
    For each graph: "N M" followed by M lines "u v" (0 <= u, v < N).
Output: one integer per line -- the exact minimum vertex-cover size.

Method: branch-and-bound on a bitmask representation of the graph
(N <= 40, so a Python int is the whole vertex set).
  * Kernelisation: isolated vertices are dropped; for a leaf, its
    neighbour is taken into the cover and both are removed.
  * Disconnected components are solved independently and summed.
  * A greedy maximal matching gives a lower bound (every matching edge
    needs a distinct cover vertex); it prunes the second branch and
    proves optimality early when a branch meets it.
  * Branching on a maximum-degree vertex v: either v is in the cover,
    or v is out and therefore every neighbour of v is in.
  * Memoisation on the vertex mask (the induced subgraph is determined
    by the mask, since adjacency is fixed per graph).
Standard library only, no network.
"""

import os
import sys


def solve_graph(n, edges):
    """Exact minimum vertex-cover size of one graph."""
    adj = [0] * n
    forced = 0  # vertices with a self-loop must be in every cover
    for u, v in edges:
        if u == v:
            forced |= 1 << u
        else:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    base = forced.bit_count()
    full = ((1 << n) - 1) & ~forced
    memo = {}

    def matching_lb(mask):
        """Size of a greedy maximal matching inside mask (lower bound)."""
        avail = mask
        cnt = 0
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            nbrs = adj[v] & avail
            if nbrs:
                # Match v with its lowest-degree available neighbour,
                # which tends to leave a larger matching behind.
                u = -1
                best_deg = 100
                m = nbrs
                while m:
                    b = m & -m
                    w = b.bit_length() - 1
                    d = (adj[w] & avail).bit_count()
                    if d < best_deg:
                        best_deg = d
                        u = w
                    m ^= b
                cnt += 1
                avail &= ~(lsb | (1 << u))
            else:
                avail ^= lsb
        return cnt

    def components(mask):
        comps = []
        rest = mask
        while rest:
            seed = rest & -rest
            comp = seed
            frontier = seed
            while frontier:
                nxt = 0
                m = frontier
                while m:
                    b = m & -m
                    nxt |= adj[b.bit_length() - 1]
                    m ^= b
                frontier = nxt & rest & ~comp
                comp |= frontier
            comps.append(comp)
            rest &= ~comp
        return comps

    def bipartite_cover(mask):
        """If the induced subgraph is bipartite, return its exact minimum
        vertex-cover size (Koenig: equals the maximum matching size);
        otherwise return None.  Random/regular bipartite graphs are a
        worst case for branching, so this turns them polynomial."""
        colour = [0] * n  # 0 unvisited, 1 / 2 the two sides
        left = []
        m = mask
        while m:
            b = m & -m
            seed = b.bit_length() - 1
            m ^= b
            if colour[seed]:
                continue
            colour[seed] = 1
            queue = [seed]
            while queue:
                v = queue.pop()
                if colour[v] == 1:
                    left.append(v)
                want = 3 - colour[v]
                nbrs = adj[v] & mask
                while nbrs:
                    nb = nbrs & -nbrs
                    w = nb.bit_length() - 1
                    nbrs ^= nb
                    if colour[w] == 0:
                        colour[w] = want
                        queue.append(w)
                    elif colour[w] != want:
                        return None
        # Kuhn's augmenting-path maximum matching from the left side.
        match_r = [-1] * n

        def augment(v, seen):
            nbrs = adj[v] & mask
            while nbrs:
                nb = nbrs & -nbrs
                w = nb.bit_length() - 1
                nbrs ^= nb
                if seen[w]:
                    continue
                seen[w] = True
                if match_r[w] == -1 or augment(match_r[w], seen):
                    match_r[w] = v
                    return True
            return False

        size = 0
        for v in left:
            if augment(v, [False] * n):
                size += 1
        return size

    def solve(mask):
        # --- kernelisation: degree-0 / degree-1 reductions ---
        cost = 0
        while mask:
            changed = False
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                nbrs = adj[v] & mask
                deg = nbrs.bit_count()
                if deg == 0:
                    mask ^= b
                    changed = True
                elif deg == 1:
                    # Leaf v: taking its sole neighbour is never worse.
                    mask &= ~(b | nbrs)
                    cost += 1
                    changed = True
                m ^= b
                if changed:
                    break
            if not changed:
                break
        if not mask:
            return cost
        hit = memo.get(mask)
        if hit is not None:
            return cost + hit

        # --- split into connected components ---
        comps = components(mask)
        if len(comps) > 1:
            total = sum(solve(c) for c in comps)
            memo[mask] = total
            return cost + total

        # --- pick a maximum-degree vertex; note max degree ---
        v_best = -1
        deg_best = -1
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = (adj[v] & mask).bit_count()
            if d > deg_best:
                deg_best = d
                v_best = v
            m ^= b
        if deg_best <= 2:
            # Minimum degree >= 2 after reductions and connected, so a
            # simple cycle: ceil(k / 2).
            k = mask.bit_count()
            ans = (k + 1) // 2
            memo[mask] = ans
            return cost + ans

        bip = bipartite_cover(mask)
        if bip is not None:
            memo[mask] = bip
            return cost + bip

        lb = matching_lb(mask)

        # Branch A: v in the cover.
        nbrs = adj[v_best] & mask
        ans = 1 + solve(mask & ~(1 << v_best))
        if ans > lb:
            # Branch B: v out, so all neighbours are in.  Only worth
            # exploring if its matching lower bound can beat branch A.
            rest = mask & ~((1 << v_best) | nbrs)
            if deg_best + matching_lb(rest) < ans:
                cand = deg_best + solve(rest)
                if cand < ans:
                    ans = cand
        memo[mask] = ans
        return cost + ans

    return base + solve(full)


def solve_batch(data):
    """Parse one batch (bytes) and return the output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    it = iter(nums)
    t = next(it)
    out = []
    for _ in range(t):
        try:
            n = next(it)
            m = next(it)
        except StopIteration:
            break
        edges = []
        for _ in range(m):
            try:
                u = next(it)
                v = next(it)
            except StopIteration:
                break
            if 0 <= u < n and 0 <= v < n:
                edges.append((u, v))
        out.append(str(solve_graph(n, edges)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_dir = "/input"
    files = []
    if os.path.isdir(in_dir):
        files = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if files:
        os.makedirs("/output", exist_ok=True)
        for name in files:
            with open(os.path.join(in_dir, name), "rb") as fh:
                result = solve_batch(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
