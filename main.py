import os
import sys

sys.setrecursionlimit(10000)


def alpha_bb(adj, closed, mask):
    """Maximum independent set size inside mask (bitmask branch and bound).

    Reductions: a vertex of degree <= 1 is taken; a degree-2 vertex whose
    neighbours are adjacent is taken; a degree-2 vertex with non-adjacent
    neighbours branches (take it, or take both neighbours); a universal
    vertex is dropped. Otherwise branch on a maximum-degree vertex
    (take it / drop it), pruned by the remaining-vertex bound against a
    greedy incumbent.
    """
    verts = []
    m = mask
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    best = 0
    blocked = 0
    for v in verts:
        if not (blocked >> v) & 1:
            best += 1
            blocked |= closed[v]
    best = [best]

    def f(mask, cur):
        while mask:
            sz = mask.bit_count()
            if cur + sz <= best[0]:
                return
            bv = -1
            bd = -1
            action = 0  # 1 = take sv, 2 = drop sv, 3 = degree-2 branch
            sv = sa = sb = -1
            mm = mask
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    action, sv = 1, v
                    break
                if d == 2:
                    a = (nb & -nb).bit_length() - 1
                    b = (nb ^ (1 << a)).bit_length() - 1
                    if (adj[a] >> b) & 1:
                        action, sv = 1, v
                    else:
                        action, sv, sa, sb = 3, v, a, b
                    break
                if d == sz - 1:
                    action, sv = 2, v
                    break
                if d > bd:
                    bd = d
                    bv = v
            if action == 1:
                cur += 1
                mask &= ~closed[sv]
                continue
            if action == 2:
                mask &= ~(1 << sv)
                continue
            if action == 3:
                f(mask & ~closed[sv], cur + 1)
                f(mask & ~closed[sa] & ~closed[sb], cur + 2)
                return
            f(mask & ~closed[bv], cur + 1)
            mask &= ~(1 << bv)
        if cur > best[0]:
            best[0] = cur

    f(mask, 0)
    return best[0]


def bipartite_vc(n, adj):
    """Minimum vertex cover size if the graph is bipartite, else None.

    Two-colouring by bitset BFS layers (an edge inside one layer means an
    odd cycle); then Koenig's theorem: the answer is the size of a maximum
    matching, found with Kuhn's augmenting-path algorithm.
    """
    color = [-1] * n
    left = []
    for s in range(n):
        if color[s] >= 0:
            continue
        color[s] = 0
        frontier = 1 << s
        seen = frontier
        c = 0
        comp = [s]
        while frontier:
            nb = 0
            t = frontier
            while t:
                lsb = t & -t
                v = lsb.bit_length() - 1
                t ^= lsb
                nb |= adj[v]
            if nb & frontier:
                return None
            new = nb & ~seen
            c ^= 1
            t = new
            while t:
                lsb = t & -t
                v = lsb.bit_length() - 1
                t ^= lsb
                color[v] = c
                comp.append(v)
            seen |= new
            frontier = new
        for v in comp:
            if color[v] == 0:
                left.append(v)
    # match from the smaller colour class
    right_count = n - len(left)
    if len(left) > right_count:
        left = [v for v in range(n) if color[v] == 1]
    match_to = {}
    adj_list = {}
    for v in left:
        lst = []
        mm = adj[v]
        while mm:
            lsb = mm & -mm
            lst.append(lsb.bit_length() - 1)
            mm ^= lsb
        adj_list[v] = lst

    def try_k(v, seen):
        for u in adj_list[v]:
            if u in seen:
                continue
            seen.add(u)
            if u not in match_to or try_k(match_to[u], seen):
                match_to[u] = v
                return True
        return False

    result = 0
    for v in left:
        if try_k(v, set()):
            result += 1
    return result


def solve_one(n, adj):
    closed = [adj[i] | (1 << i) for i in range(n)]
    m = sum(a.bit_count() for a in adj) // 2
    if m <= 6 * n:
        r = bipartite_vc(n, adj)
        if r is not None:
            return r
    # split into connected components; solve each apart
    rest = (1 << n) - 1
    total = 0
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            t = frontier
            while t:
                l = t & -t
                v = l.bit_length() - 1
                t ^= l
                nb |= adj[v]
            frontier = nb & rest & ~comp
            comp |= frontier
        total += comp.bit_count() - alpha_bb(adj, closed, comp)
        rest &= ~comp
    return total


def solve_batch(data):
    it = map(int, data.split())
    t = next(it, 0)
    out = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(solve_one(n, adj)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    names = []
    try:
        names = [name for name in os.listdir(input_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        for name in sorted(names):
            with open(os.path.join(input_dir, name), "rb") as fh:
                data = fh.read()
            result = solve_batch(data)
            out_name = os.path.basename(name)[:-3] + ".out"
            os.environ.setdefault("MAKEFUN_OUTPUT_DIR", "/output")
            with open(
                os.path.join(os.environ["MAKEFUN_OUTPUT_DIR"], out_name), "w"
            ) as fh:
                fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
