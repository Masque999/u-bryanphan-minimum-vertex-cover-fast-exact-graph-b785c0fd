import os


def alpha(adj, n, order=None):
    """Size of a maximum independent set.

    Vertices usually arrive sorted by degree, lowest first; a dense
    graph may arrive in its original numbering with that order given
    separately, since renumbering it would cost more than the search.
    The search is a branch and bound over candidate sets held as
    bitmasks: a candidate set is partitioned into cliques of the
    graph, and since an independent set meets each clique in at most
    one vertex, the number of cliques bounds what the set can still
    contribute.
    """
    full = (1 << n) - 1
    non_nbr = [full ^ adj[v] ^ (1 << v) for v in range(n)]

    # Lower bound by scanning low-degree vertices first.
    blocked = 0
    best = 0
    for v in range(n) if order is None else order:
        bit = 1 << v
        if not blocked & bit:
            best += 1
            blocked |= bit | adj[v]

    # Lower bound by repeatedly taking a minimum-degree vertex of what
    # is left.  On dense graphs the scan above is already tight and
    # this quadratic pass would cost more than the search it saves.
    if sum(a.bit_count() for a in adj) <= 16 * n:
        left = full
        taken = 0
        while left:
            pick = -1
            pick_deg = n + 1
            rest = left
            while rest:
                low = rest & -rest
                v = low.bit_length() - 1
                deg = (adj[v] & left).bit_count()
                if deg < pick_deg:
                    pick_deg = deg
                    pick = v
                    if deg <= 1:
                        break
                rest ^= low
            taken += 1
            left &= ~(adj[pick] | (1 << pick))
        if taken > best:
            best = taken

    def partition(mask):
        # Split mask into cliques, greedily: grow one clique by
        # intersecting the candidates with each chosen vertex's
        # neighbourhood, then start the next clique on what remains.
        # Vertices come out grouped by clique, with the clique number
        # of each, so a prefix ending inside clique k can add at most
        # k further vertices to an independent set.
        verts = []
        bounds = []
        clique_no = 1
        rest = mask
        while rest:
            cand = rest
            while cand:
                low = cand & -cand
                v = low.bit_length() - 1
                verts.append(v)
                bounds.append(clique_no)
                rest &= ~low
                cand &= adj[v]
            clique_no += 1
        return verts, bounds

    def expand(size, verts, bounds, mask):
        nonlocal best
        remaining = mask
        for i in range(len(verts) - 1, -1, -1):
            if size + bounds[i] <= best:
                return
            v = verts[i]
            remaining &= ~(1 << v)
            # Beside v, an independent set can only use earlier
            # candidates that are not neighbours of v.
            new_mask = remaining & non_nbr[v]
            if new_mask:
                nv, nb = partition(new_mask)
                if size + 1 + nb[-1] > best:
                    expand(size + 1, nv, nb, new_mask)
            elif size + 1 > best:
                best = size + 1

    verts, bounds = partition(full)
    if bounds[-1] > best:
        expand(0, verts, bounds, full)
    return best


def matching_cover(adj, side_a):
    """Minimum vertex cover of a bipartite graph.  By Koenig's theorem
    it equals a maximum matching, found here by augmenting paths."""
    match_b = {}

    def augment(v, seen):
        nbrs = adj[v]
        while nbrs:
            low = nbrs & -nbrs
            u = low.bit_length() - 1
            nbrs ^= low
            if u in seen:
                continue
            seen.add(u)
            if u not in match_b or augment(match_b[u], seen):
                match_b[u] = v
                return True
        return False

    size = 0
    for v in side_a:
        if augment(v, set()):
            size += 1
    return size


def cover_of(adj_all, n):
    """Minimum vertex cover size of one graph given by neighbour masks."""
    total = 0
    unseen = 0
    for v in range(n):
        if adj_all[v]:
            unseen |= 1 << v
    while unseen:
        # Peel off one connected component level by level, keeping the
        # two colour classes as masks.  An edge inside one class is
        # exactly a neighbour mask meeting that class.
        frontier = unseen & -unseen
        comp_mask = 0
        sides = [0, 0]
        turn = 0
        bipartite = True
        while frontier:
            comp_mask |= frontier
            sides[turn] |= frontier
            unseen &= ~frontier
            nbr_mask = 0
            rest = frontier
            while rest:
                low = rest & -rest
                nbr_mask |= adj_all[low.bit_length() - 1]
                rest ^= low
            if nbr_mask & sides[turn]:
                bipartite = False
            frontier = nbr_mask & unseen
            turn ^= 1
        size = comp_mask.bit_count()
        if size == 2:
            total += 1
            continue
        if bipartite:
            side = sides[0]
            if sides[1].bit_count() < side.bit_count():
                side = sides[1]
            side_a = []
            while side:
                low = side & -side
                side_a.append(low.bit_length() - 1)
                side ^= low
            total += matching_cover(adj_all, side_a)
            continue
        comp = []
        rest = comp_mask
        while rest:
            low = rest & -rest
            comp.append(low.bit_length() - 1)
            rest ^= low
        degree_sum = sum(adj_all[v].bit_count() for v in comp)
        if comp_mask == (1 << n) - 1 and degree_sum > 16 * n:
            # Dense and spanning: search in the original numbering.
            order = sorted(comp, key=lambda v: adj_all[v].bit_count())
            total += n - alpha(adj_all, n, order)
            continue
        # Remap the component to 0..m-1, lowest degree first, so the
        # branch and bound meets its hardest vertices early.
        comp.sort(key=lambda v: adj_all[v].bit_count())
        index = [-1] * n
        for i, v in enumerate(comp):
            index[v] = i
        adj = [0] * size
        for v in comp:
            mask = 0
            nbrs = adj_all[v]
            while nbrs:
                low = nbrs & -nbrs
                mask |= 1 << index[low.bit_length() - 1]
                nbrs ^= low
            adj[index[v]] = mask
        total += size - alpha(adj, size)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 1
    answers = []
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
        answers.append(str(cover_of(adj, n)))
    text = "\n".join(answers) + "\n"
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w") as fh:
        fh.write(text)
    with open(out_path) as fh:
        if fh.read() != text:
            raise SystemExit("output readback mismatch")


if __name__ == "__main__":
    main()
