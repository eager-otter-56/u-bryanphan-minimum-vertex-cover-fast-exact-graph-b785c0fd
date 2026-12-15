"""Exact minimum vertex cover size for a batch of small undirected graphs.

Reads the single batch file in MAKEFUN_INPUT_DIR (fallback /input) and writes
one integer per graph to the matching file in MAKEFUN_OUTPUT_DIR (fallback
/output), per the competition kit contract.

Method: answer = |V| - alpha(G) summed over connected components, where
alpha is the maximum independent set size.  Sparse components use a
branch-and-bound independent-set search with degree-<=1 reductions,
degree-2 folding and a greedy clique-cover bound; denser components use a
bit-parallel maximum-clique search (greedy colouring bound) on the
complement graph, whose cliques are exactly the independent sets of G.
All adjacency is held in Python-int bitmasks.

Input contract relied on (from the kit brief): T graphs, N <= 40, edges
given as "u v" with u != v; an edge may be listed more than once in either
order, which the bitwise-OR adjacency build absorbs.  Isolated vertices
are skipped outright: they are in no edge, hence in no minimum cover.
"""
import os

# Components whose average degree is at most 4.5 go to the sparse search;
# denser ones go to the complement-clique search.  The crossover was picked
# by sweeping regular graphs by degree: the folding search wins up to
# degree 4, the clique search from degree 5.  Stored doubled (2 * 4.5) so
# the test in cover_size stays in integers: sum of degrees <= 9 * |V|.
SPARSE_DEG2_LIMIT = 9


def alpha_sparse(adj, mask0, n):
    """Maximum independent set size of a sparse component (bitmask mask0)."""
    A = list(adj)
    closed = [A[v] | (1 << v) for v in range(n)]
    best = 0

    # Greedy lower bound: repeatedly take a minimum-degree vertex.
    m = mask0
    while m:
        mm = m
        bv = -1
        bd = 99
        while mm:
            b = mm & -mm
            mm ^= b
            v = b.bit_length() - 1
            d = (A[v] & m).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        m &= ~closed[bv]

    def clique_cover(mask):
        # Partition into cliques of G; alpha <= number of cliques.
        cnt = 0
        while mask:
            cnt += 1
            cand = mask
            while cand:
                b = cand & -cand
                v = b.bit_length() - 1
                mask &= ~b
                cand &= A[v]
        return cnt

    def rec(mask, cnt):
        nonlocal best
        while True:
            if not mask:
                if cnt > best:
                    best = cnt
                return
            if cnt + mask.bit_count() <= best:
                return
            mm = mask
            bv = -1
            bd = -1
            leaf = -1
            deg2 = -1
            deg2nb = 0
            while mm:
                b = mm & -mm
                mm ^= b
                v = b.bit_length() - 1
                d = (A[v] & mask).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d == 2 and deg2 < 0:
                    deg2 = v
                    deg2nb = A[v] & mask
                if d > bd:
                    bd = d
                    bv = v
            if leaf >= 0:
                # A vertex of degree <= 1 is in some maximum independent set.
                cnt += 1
                mask &= ~closed[leaf]
                continue
            if deg2 >= 0:
                a = (deg2nb & -deg2nb).bit_length() - 1
                b2 = (deg2nb ^ (1 << a)).bit_length() - 1
                if not (A[a] >> b2) & 1:
                    # Fold the degree-2 vertex and its two non-adjacent
                    # neighbours into one vertex w: alpha(G) = alpha(G') + 1.
                    # w inherits the neighbours of both a and b2, so taking
                    # w in G' stands for taking a and b2 (and not deg2) in
                    # G, and skipping w stands for taking deg2.  The folded
                    # vertex is appended to A/closed for the recursive call
                    # and removed again afterwards, so sibling branches see
                    # the original adjacency.  (If a and b2 were adjacent,
                    # deg2 would sit in a triangle and folding would be
                    # unsound; that case falls through to branching.)
                    w = len(A)
                    gone = (1 << deg2) | (1 << a) | (1 << b2)
                    nw = (A[a] | A[b2]) & mask & ~gone
                    A.append(nw)
                    closed.append(nw | (1 << w))
                    mm = nw
                    while mm:
                        bb = mm & -mm
                        mm ^= bb
                        u = bb.bit_length() - 1
                        A[u] |= 1 << w
                        closed[u] |= 1 << w
                    rec((mask & ~gone) | (1 << w), cnt + 1)
                    mm = nw
                    while mm:
                        bb = mm & -mm
                        mm ^= bb
                        u = bb.bit_length() - 1
                        A[u] &= ~(1 << w)
                        closed[u] &= ~(1 << w)
                    A.pop()
                    closed.pop()
                    return
            break
        if cnt + clique_cover(mask) <= best:
            return
        rec(mask & ~closed[bv], cnt + 1)
        rec(mask ^ (1 << bv), cnt)

    rec(mask0, 0)
    return best


def alpha_dense(adj, verts):
    """Maximum independent set size via max clique on the complement."""
    k = len(verts)
    cadj = [0] * k
    for i, v in enumerate(verts):
        av = adj[v]
        m = 0
        for j, u in enumerate(verts):
            if i != j and not (av >> u) & 1:
                m |= 1 << j
        cadj[i] = m
    # Greedy clique lower bound, so the colouring bound can prune from the
    # first expand() call instead of only after the first leaf is reached.
    # verts arrive sorted by ascending degree in G, i.e. descending degree
    # in the complement, which is the order a greedy clique wants.
    best = 0
    cand = (1 << k) - 1
    while cand:
        b = cand & -cand
        best += 1
        cand &= cadj[b.bit_length() - 1]

    def expand(depth, P):
        nonlocal best
        # Greedy colouring of P in the complement graph gives, for each
        # vertex in order, an upper bound on any clique through it.
        order = []
        colors = []
        color = 0
        p = P
        while p:
            color += 1
            avail = p
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                p &= ~b
                avail &= ~b
                avail &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = order[i]
            newP = P & cadj[v]
            if newP:
                expand(depth + 1, newP)
            elif depth + 1 > best:
                best = depth + 1
            P &= ~(1 << v)

    expand(0, (1 << k) - 1)
    return best


def cover_size(adj, n):
    seen = 0
    total = 0
    for s in range(n):
        if (seen >> s) & 1 or adj[s] == 0:
            continue
        stack = [s]
        seen |= 1 << s
        mask = 0
        verts = []
        while stack:
            v = stack.pop()
            mask |= 1 << v
            verts.append(v)
            nb = adj[v] & ~seen
            while nb:
                b = nb & -nb
                nb ^= b
                seen |= b
                stack.append(b.bit_length() - 1)
        k = len(verts)
        edges2 = 0
        for v in verts:
            edges2 += adj[v].bit_count()
        if edges2 <= SPARSE_DEG2_LIMIT * k:
            total += k - alpha_sparse(adj, mask, n)
        else:
            # Ascending degree in G = descending degree in the complement,
            # which tightens both the greedy seed and the colouring bound
            # inside alpha_dense.
            verts.sort(key=lambda v: adj[v].bit_count())
            total += k - alpha_dense(adj, verts)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    answers = []
    for _ in range(t):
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
        answers.append(str(cover_size(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
