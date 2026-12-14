import os
import sys

BIT = [1 << i for i in range(64)]


def _matching_cover(adj, left_mask, right_mask):
    """Minimum vertex cover of a bipartite graph = maximum matching (Koenig)."""
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    lefts = []
    m = left_mask
    while m:
        lsb = m & -m
        u = lsb.bit_length() - 1
        nb = adj[u] & right_mask
        neigh = []
        while nb:
            b = nb & -nb
            neigh.append(b.bit_length() - 1)
            nb ^= b
        lefts.append((len(neigh), u, neigh))
        m ^= lsb
    lefts.sort()
    match_r = [-1] * 64
    seen = [0] * 64
    stamp = [0]

    def augment(u, neigh):
        for v in neigh:
            if seen[v] == stamp[0]:
                continue
            seen[v] = stamp[0]
            w = match_r[v]
            if w < 0 or augment(w, adj_list[w]):
                match_r[v] = u
                return True
        return False

    adj_list = {u: neigh for _, u, neigh in lefts}
    total = 0
    for _, u, neigh in lefts:
        stamp[0] += 1
        if augment(u, neigh):
            total += 1
    return total


def _max_clique(cadj, mask):
    """Size of a maximum clique in the graph given by cadj, over mask.

    Tomita-style branch and bound: greedy colouring of the candidate set
    gives an upper bound per vertex, candidates are tried in reverse
    colour order.  Used on the complement graph, where a clique is an
    independent set of the original graph.
    """
    # Greedy clique for a starting lower bound.
    p = mask
    greedy = 0
    while p:
        bv, bd = -1, -1
        m = p
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (cadj[v] & p).bit_count()
            if d > bd:
                bv, bd = v, d
            m ^= lsb
        greedy += 1
        p &= cadj[bv]
    best = [greedy]

    def expand(rsize, p):
        if not p:
            if rsize > best[0]:
                best[0] = rsize
            return
        order = []
        bounds = []
        uncolored = p
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                v = avail.bit_length() - 1
                lsb = BIT[v]
                order.append(v)
                bounds.append(color)
                uncolored ^= lsb
                avail &= ~(cadj[v] | lsb)
        while order:
            if rsize + bounds.pop() <= best[0]:
                return
            v = order.pop()
            expand(rsize + 1, p & cadj[v])
            p &= ~BIT[v]

    expand(0, mask)
    return best[0]


def _mis_branch(adj, cadj, mask):
    """Size of a maximum independent set of a sparse graph.

    Branch on a maximum-degree vertex v: v joins the set (its closed
    neighbourhood leaves), or v is excluded.  Vertices of degree at most
    one are always taken.  The bound partitions the remaining vertices
    into cliques of the original graph (a greedy colouring of the
    complement): an independent set meets each clique at most once.
    """
    # Greedy independent set for a starting lower bound.
    rest = mask
    greedy = 0
    while rest:
        bv, bd = -1, 99
        m = rest
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            d = (adj[v] & rest).bit_count()
            if d < bd:
                bv, bd = v, d
            m ^= lsb
        greedy += 1
        rest &= ~(BIT[bv] | adj[bv])
    best = [greedy]
    memo = {}

    def dfs(mask, rsize):
        while True:
            if not mask:
                if rsize > best[0]:
                    best[0] = rsize
                return
            bv, bd, bnb = -1, -1, 0
            leaf = -1
            m = mask
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    leaf = v
                    bnb = nb
                    break
                if d > bd:
                    bv, bd, bnb = v, d, nb
                m ^= lsb
            if leaf >= 0:
                rsize += 1
                mask &= ~(BIT[leaf] | bnb)
                continue
            break
        if rsize + mask.bit_count() <= best[0]:
            return
        seen = memo.get(mask)
        if seen is not None and seen >= rsize:
            return
        memo[mask] = rsize
        # Clique-cover bound, abandoned early once it cannot prune.
        limit = best[0] - rsize
        uncolored = mask
        classes = 0
        while uncolored:
            classes += 1
            if classes > limit:
                break
            avail = uncolored
            while avail:
                v = avail.bit_length() - 1
                lsb = BIT[v]
                uncolored ^= lsb
                avail &= ~(cadj[v] | lsb)
        else:
            return  # bound reached: rsize + classes <= best
        bit = BIT[bv]
        dfs(mask & ~(bit | bnb), rsize + 1)  # v in the set
        dfs(mask ^ bit, rsize)               # v excluded

    dfs(mask, 0)
    return best[0]


def solve_one(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    total = 0
    # Kernelise: a leaf's neighbour belongs to some minimum cover, so take
    # it (counting one) and drop both; repeat as new leaves appear.
    deg = [0] * n
    stack = []
    m = active
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        deg[v] = adj[v].bit_count()
        if deg[v] == 1:
            stack.append(v)
        m ^= lsb
    while stack:
        v = stack.pop()
        if not active & BIT[v] or deg[v] != 1:
            continue
        nb = adj[v] & active
        u = nb.bit_length() - 1
        total += 1
        neigh_u = adj[u] & active
        active &= ~(BIT[u] | BIT[v])
        m = neigh_u
        while m:
            lsb = m & -m
            w = lsb.bit_length() - 1
            if w != v and active & lsb:
                deg[w] -= 1
                if deg[w] == 1:
                    stack.append(w)
                elif deg[w] == 0:
                    active &= ~lsb
            m ^= lsb
    remaining = active
    while remaining:
        # One connected component, 2-coloured level by level with bitsets.
        seed = remaining & -remaining
        comp = 0
        level = seed
        part_a = 0
        part_b = 0
        bipartite = True
        flip = False
        while level:
            if flip:
                part_b |= level
                same = part_b
            else:
                part_a |= level
                same = part_a
            neigh = 0
            m = level
            while m:
                lsb = m & -m
                neigh |= adj[lsb.bit_length() - 1]
                m ^= lsb
            if neigh & same:
                bipartite = False
            comp |= level
            level = neigh & remaining & ~comp
            flip = not flip
        remaining &= ~comp
        size = comp.bit_count()
        if size == 1:
            continue
        if bipartite:
            total += _matching_cover(adj, part_a, part_b)
            continue
        deg2 = 0
        cadj = [0] * n
        m = comp
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            deg2 += (adj[v] & comp).bit_count()
            cadj[v] = comp & ~adj[v] & ~lsb
            m ^= lsb
        if 2 * deg2 <= 7 * size:
            # Sparse: branch on independent sets with a clique-cover bound.
            total += size - _mis_branch(adj, cadj, comp)
        else:
            # Denser: maximum independent set = maximum clique of the
            # complement, whose greedy colouring bound is tight there.
            total += size - _max_clique(cadj, comp)
    return total


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        while pos < end:
            u = nums[pos]
            v = nums[pos + 1]
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
            pos += 2
        out.append(str(solve_one(n, adj)))
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    try:
        for fn in os.listdir(in_dir):
            if fn.endswith(".in"):
                name = fn
                break
    except OSError:
        name = None
    if name is None:
        sys.stdout.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write(solve(data))


if __name__ == "__main__":
    main()
