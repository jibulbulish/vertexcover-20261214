# SPDX-License-Identifier: MIT
"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Reads /input/<id>.in, writes /output/<id>.out, one integer per graph.
Falls back to stdin/stdout when there is no /input batch (sample check).

Method: minimum vertex cover = N - maximum independent set (MIS).
MIS is solved exactly with bitmask branch and bound:
  * isolated-vertex and leaf reductions (a leaf is in some MIS),
  * connected-component decomposition,
  * Koenig's theorem (maximum matching) for sparse bipartite components,
  * otherwise a Tomita-style maximum-clique search (MCS) on the
    complement graph with greedy-colouring bounds, seeded by a greedy
    independent set. Vertices are relabelled by ascending degree when
    degrees vary enough for that to sharpen the colouring order.
"""
import os
import sys

sys.setrecursionlimit(10000)


def mis_size(n, adj):
    """Exact maximum independent set size; adj[v] is a neighbour bitmask."""
    if n == 0:
        return 0
    degs = [a.bit_count() for a in adj]
    if max(degs) - min(degs) >= 4 and sum(degs) <= 800:
        order = sorted(range(n), key=lambda v: degs[v])
        pos = [0] * n
        for new, old in enumerate(order):
            pos[old] = new
        relabelled = [0] * n
        for new, old in enumerate(order):
            m = adj[old]
            nm = 0
            while m:
                b = m & -m
                m ^= b
                nm |= 1 << pos[b.bit_length() - 1]
            relabelled[new] = nm
        adj = relabelled
    full = (1 << n) - 1
    cadj = [full & ~adj[i] & ~(1 << i) for i in range(n)]

    def mcs(mask):
        # Greedy independent set (min degree first) as the lower bound.
        cand = mask
        best = 0
        while cand:
            m = cand
            bv = -1
            bd = 99
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & cand).bit_count()
                if d < bd:
                    bd = d
                    bv = v
                    if d == 0:
                        break
            best += 1
            cand &= ~(adj[bv] | (1 << bv))

        def expand(depth, p):
            nonlocal best
            order = []
            colour = 0
            rest = p
            while rest:
                colour += 1
                avail = rest
                while avail:
                    lsb = avail & -avail
                    v = lsb.bit_length() - 1
                    order.append((v, colour))
                    rest &= ~lsb
                    # Same colour class = non-neighbours in the
                    # complement graph = neighbours in the original.
                    avail &= adj[v]
            for i in range(len(order) - 1, -1, -1):
                v, c = order[i]
                if depth + c <= best:
                    return
                new_p = p & cadj[v]
                if new_p:
                    expand(depth + 1, new_p)
                elif depth + 1 > best:
                    best = depth + 1
                p &= ~(1 << v)

        expand(0, mask)
        return best

    def bipartite_left(mask):
        """Left part mask if the induced subgraph is bipartite, else None."""
        left = 0
        right = 0
        rest = mask
        while rest:
            seed = rest & -rest
            left |= seed
            rest &= ~seed
            frontier = seed
            side = 0
            while frontier:
                nb = 0
                f = frontier
                while f:
                    b = f & -f
                    f ^= b
                    nb |= adj[b.bit_length() - 1]
                nb &= mask
                if side == 0:
                    if nb & left:
                        return None
                    frontier = nb & ~right
                    right |= frontier
                else:
                    if nb & right:
                        return None
                    frontier = nb & ~left
                    left |= frontier
                rest &= ~frontier
                side ^= 1
        return left

    def koenig(mask, left):
        """MIS size of a bipartite graph: |V| - maximum matching (Kuhn)."""
        match_r = [-1] * n

        def try_k(u, seen):
            nb = adj[u] & mask
            while nb:
                b = nb & -nb
                v = b.bit_length() - 1
                nb ^= b
                if seen[v]:
                    continue
                seen[v] = True
                if match_r[v] < 0 or try_k(match_r[v], seen):
                    match_r[v] = u
                    return True
            return False

        matching = 0
        m = left
        while m:
            b = m & -m
            m ^= b
            if try_k(b.bit_length() - 1, [False] * n):
                matching += 1
        return mask.bit_count() - matching

    def solve(mask):
        add = 0
        # Isolated vertices and leaves belong to some maximum
        # independent set; taking a leaf removes it and its neighbour.
        while mask:
            m = mask
            acted = False
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                nb = adj[v] & mask
                if nb == 0:
                    add += 1
                    mask &= ~lsb
                    acted = True
                elif nb & (nb - 1) == 0:
                    add += 1
                    mask &= ~(lsb | nb)
                    acted = True
                    break
            if not acted:
                break
        if not mask:
            return add
        # Split off one connected component.
        seed = mask & -mask
        comp = seed
        frontier = seed
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nb |= adj[b.bit_length() - 1]
            frontier = nb & mask & ~comp
            comp |= frontier
        if comp != mask:
            return add + solve(comp) + solve(mask & ~comp)
        # Sparse components may be bipartite: Koenig beats search there.
        size = mask.bit_count()
        degsum = 0
        m = mask
        while m:
            b = m & -m
            m ^= b
            degsum += (adj[b.bit_length() - 1] & mask).bit_count()
        if degsum <= 4 * size:
            left = bipartite_left(mask)
            if left is not None:
                return add + koenig(mask, left)
        return add + mcs(mask)

    return solve(full)


def cover_size(n, adj):
    # A self-loop (outside the brief, handled anyway) forces its vertex
    # into every cover; remove such vertices before the MIS search.
    forced = 0
    rest = (1 << n) - 1
    for v in range(n):
        if (adj[v] >> v) & 1:
            forced += 1
            rest &= ~(1 << v)
    if forced:
        keep = [v for v in range(n) if (rest >> v) & 1]
        pos = {v: i for i, v in enumerate(keep)}
        sub = []
        for v in keep:
            m = adj[v] & rest
            nm = 0
            while m:
                b = m & -m
                m ^= b
                nm |= 1 << pos[b.bit_length() - 1]
            sub.append(nm)
        return forced + len(keep) - mis_size(len(keep), sub)
    return n - mis_size(n, adj)


def solve_batch(data):
    tokens = data.split()
    if not tokens:
        return ""
    nums = iter(map(int, tokens))
    out = []
    for _ in range(next(nums)):
        n = next(nums)
        m = next(nums)
        adj = [0] * n
        for _ in range(m):
            u = next(nums)
            v = next(nums)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join("/input", name), "rb") as fh:
                result = solve_batch(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
