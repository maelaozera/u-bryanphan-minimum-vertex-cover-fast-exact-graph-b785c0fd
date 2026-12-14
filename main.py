import os
import sys

sys.setrecursionlimit(10000)


def bits_of(mask):
    out = []
    while mask:
        lsb = mask & -mask
        out.append(lsb.bit_length() - 1)
        mask ^= lsb
    return out


def matching_size(left, adj):
    match_r = [-1] * 40
    order = sorted(left, key=lambda v: len(adj[v]))

    def augment(v, seen):
        for to in adj[v]:
            if seen[to]:
                continue
            seen[to] = True
            if match_r[to] < 0 or augment(match_r[to], seen):
                match_r[to] = v
                return True
        return False

    total = 0
    for v in order:
        if augment(v, [False] * 40):
            total += 1
    return total


def bipartite_cover(mask, adj):
    start = mask & -mask
    color = [start, 0]
    seen = start
    frontier = start
    side = 0
    while frontier:
        neigh = 0
        m = frontier
        while m:
            lsb = m & -m
            neigh |= adj[lsb.bit_length() - 1]
            m ^= lsb
        neigh &= mask
        if neigh & color[side]:
            return -1
        new = neigh & ~seen
        color[side ^ 1] |= new
        seen |= new
        frontier = new
        side ^= 1
    if seen != mask:
        return -1
    left_mask = color[0]
    right_mask = color[1]
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    left = bits_of(left_mask)
    lists = {}
    for v in left:
        lists[v] = bits_of(adj[v] & right_mask)
    return matching_size(left, lists)


def branch_cover(mask, adj):
    memo = {}

    def normalize(m):
        union = 0
        x = m
        while x:
            lsb = x & -x
            union |= adj[lsb.bit_length() - 1]
            x ^= lsb
        return m & union

    def matching_lb(m):
        total = 0
        avail = m
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            neigh = adj[v] & avail
            if neigh:
                total += 1
                avail &= ~(lsb | (neigh & -neigh))
            else:
                avail ^= lsb
        return total

    def paths_cycles(m):
        total = 0
        rest = m
        while rest:
            start = rest & -rest
            comp = start
            frontier = start
            while frontier:
                neigh = 0
                x = frontier
                while x:
                    lsb = x & -x
                    neigh |= adj[lsb.bit_length() - 1]
                    x ^= lsb
                frontier = neigh & rest & ~comp
                comp |= frontier
            size = comp.bit_count()
            deg_sum = 0
            x = comp
            while x:
                lsb = x & -x
                deg_sum += (adj[lsb.bit_length() - 1] & comp).bit_count()
                x ^= lsb
            if deg_sum == 2 * size - 2:
                total += size // 2
            else:
                total += (size + 1) // 2
            rest &= ~comp
        return total

    def solve(m):
        m = normalize(m)
        if not m:
            return 0
        hit = memo.get(m)
        if hit is not None:
            return hit
        orig = m
        add = 0
        while True:
            max_deg = -1
            max_v = -1
            leaf_neigh = 0
            tri = 0
            x = m
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                neigh = adj[v] & m
                deg = neigh.bit_count()
                if deg > max_deg:
                    max_deg = deg
                    max_v = v
                    max_neigh = neigh
                if deg == 1:
                    leaf_neigh = neigh
                elif deg == 2 and not tri:
                    a_bit = neigh & -neigh
                    b_bit = neigh ^ a_bit
                    a = a_bit.bit_length() - 1
                    if adj[a] & b_bit:
                        tri = neigh | lsb
                x ^= lsb
            if max_deg <= 2:
                result = add + paths_cycles(m)
                memo[orig] = result
                return result
            if leaf_neigh:
                add += 1
                m = normalize(m & ~leaf_neigh)
                if not m:
                    memo[orig] = add
                    return add
                continue
            if tri:
                add += 2
                m = normalize(m & ~tri)
                if not m:
                    memo[orig] = add
                    return add
                continue
            break
        start = m & -m
        comp = start
        frontier = start
        while frontier:
            neigh = 0
            x = frontier
            while x:
                lsb = x & -x
                neigh |= adj[lsb.bit_length() - 1]
                x ^= lsb
            frontier = neigh & m & ~comp
            comp |= frontier
        if comp != m:
            result = add + solve(comp) + solve(m & ~comp)
            memo[orig] = result
            return result
        v_bit = 1 << max_v
        rest_a = m ^ v_bit
        rest_b = m & ~(v_bit | max_neigh)
        if max_deg >= 5:
            best = 1 + solve(rest_a)
            if max_deg + matching_lb(rest_b) < best:
                cand = max_deg + solve(rest_b)
                if cand < best:
                    best = cand
        else:
            best = max_deg + solve(rest_b)
            if 1 + matching_lb(rest_a) < best:
                cand = 1 + solve(rest_a)
                if cand < best:
                    best = cand
        result = add + best
        memo[orig] = result
        return result

    return solve(mask)


def mis_size(mask, adj):
    memo = {}

    def solve(m):
        if not m:
            return 0
        hit = memo.get(m)
        if hit is not None:
            return hit
        orig = m
        add = 0
        while True:
            max_deg = -1
            max_v = -1
            max_neigh = 0
            take = 0
            x = m
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                neigh = adj[v] & m
                deg = neigh.bit_count()
                if deg > max_deg:
                    max_deg = deg
                    max_v = v
                    max_neigh = neigh
                if deg <= 1 and not take:
                    take = lsb | neigh
                elif deg == 2 and not take:
                    a_bit = neigh & -neigh
                    b_bit = neigh ^ a_bit
                    a = a_bit.bit_length() - 1
                    if adj[a] & b_bit:
                        take = lsb | neigh
                x ^= lsb
            if max_deg <= 2:
                rest = m
                while rest:
                    start = rest & -rest
                    comp = start
                    frontier = start
                    while frontier:
                        neigh = 0
                        y = frontier
                        while y:
                            lsb = y & -y
                            neigh |= adj[lsb.bit_length() - 1]
                            y ^= lsb
                        frontier = neigh & rest & ~comp
                        comp |= frontier
                    size = comp.bit_count()
                    deg_sum = 0
                    y = comp
                    while y:
                        lsb = y & -y
                        deg_sum += (adj[lsb.bit_length() - 1] & comp).bit_count()
                        y ^= lsb
                    if deg_sum == 2 * size - 2:
                        add += (size + 1) // 2
                    else:
                        add += size // 2
                    rest &= ~comp
                memo[orig] = add
                return add
            if take:
                add += 1
                m &= ~take
                if not m:
                    memo[orig] = add
                    return add
                continue
            break
        start = m & -m
        comp = start
        frontier = start
        while frontier:
            neigh = 0
            x = frontier
            while x:
                lsb = x & -x
                neigh |= adj[lsb.bit_length() - 1]
                x ^= lsb
            frontier = neigh & m & ~comp
            comp |= frontier
        if comp != m:
            result = add + solve(comp) + solve(m & ~comp)
            memo[orig] = result
            return result
        v_bit = 1 << max_v
        with_v = 1 + solve(m & ~(v_bit | max_neigh))
        without_v = solve(m ^ v_bit)
        result = add + (with_v if with_v >= without_v else without_v)
        memo[orig] = result
        return result

    return solve(mask)


def clique_alpha(mask, adj):
    verts = bits_of(mask)
    size = len(verts)
    hadj = [0] * size
    for i in range(size):
        grow = adj[verts[i]]
        row = 0
        for j in range(size):
            if i != j and not (grow >> verts[j]) & 1:
                row |= 1 << j
        hadj[i] = row
    order = sorted(range(size), key=lambda i: -hadj[i].bit_count())
    best = 0
    for trial in (order, order[::-1], list(range(size))):
        chosen = 0
        count = 0
        for v in trial:
            if hadj[v] & chosen == chosen:
                chosen |= 1 << v
                count += 1
        if count > best:
            best = count

    def color_sort(cands):
        ordered = []
        colors = []
        rest = cands
        color = 0
        while rest:
            color += 1
            class_mask = 0
            nxt = []
            for v in rest:
                if hadj[v] & class_mask == 0:
                    class_mask |= 1 << v
                    ordered.append(v)
                    colors.append(color)
                else:
                    nxt.append(v)
            rest = nxt
        return ordered, colors

    def expand(depth, cands, colors):
        nonlocal best
        for i in range(len(cands) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = cands[i]
            row = hadj[v]
            new = []
            for u in cands[:i]:
                if (row >> u) & 1:
                    new.append(u)
            if new:
                new_ordered, new_colors = color_sort(new)
                expand(depth + 1, new_ordered, new_colors)
            elif depth + 1 > best:
                best = depth + 1

    cands, colors = color_sort(order)
    expand(0, cands, colors)
    return best


def clique_alpha_fast(mask, adj):
    verts = bits_of(mask)
    verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    size = len(verts)
    hadj = [0] * size
    for i in range(size):
        grow = adj[verts[i]]
        row = 0
        for j in range(size):
            if i != j and not (grow >> verts[j]) & 1:
                row |= 1 << j
        hadj[i] = row
    best = 0
    for trial in (range(size), range(size - 1, -1, -1)):
        chosen = 0
        count = 0
        for v in trial:
            if hadj[v] & chosen == chosen:
                chosen |= 1 << v
                count += 1
        if count > best:
            best = count

    def color_sort(cand_mask):
        ordered = []
        colors = []
        rest = cand_mask
        color = 0
        while rest:
            color += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                ordered.append(v)
                colors.append(color)
                rest ^= lsb
                avail &= ~hadj[v]
                avail &= ~lsb
        return ordered, colors

    def expand(depth, cands, colors):
        nonlocal best
        prefix = 0
        for v in cands:
            prefix |= 1 << v
        for i in range(len(cands) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = cands[i]
            prefix ^= 1 << v
            new_mask = prefix & hadj[v]
            if new_mask:
                new_cands, new_colors = color_sort(new_mask)
                expand(depth + 1, new_cands, new_colors)
            elif depth + 1 > best:
                best = depth + 1

    cands, colors = color_sort((1 << size) - 1)
    expand(0, cands, colors)
    return best


def alpha_clique_cover(mask, adj):
    verts = bits_of(mask)
    best = 0
    trials = (sorted(verts, key=lambda v: (adj[v] & mask).bit_count()), verts)
    for trial in trials:
        chosen = 0
        count = 0
        for v in trial:
            if adj[v] & chosen == 0:
                chosen |= 1 << v
                count += 1
        if count > best:
            best = count

    def cover_bound(m):
        count = 0
        while m:
            count += 1
            lsb = m & -m
            clique = lsb
            cand = adj[lsb.bit_length() - 1] & m
            while cand:
                bit = cand & -cand
                clique |= bit
                cand &= adj[bit.bit_length() - 1]
            m &= ~clique
        return count

    def search(m, depth):
        nonlocal best
        while True:
            if not m:
                if depth > best:
                    best = depth
                return
            if depth + m.bit_count() <= best:
                return
            max_deg = -1
            max_v = -1
            max_neigh = 0
            take = 0
            x = m
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                neigh = adj[v] & m
                deg = neigh.bit_count()
                if deg > max_deg:
                    max_deg = deg
                    max_v = v
                    max_neigh = neigh
                if deg <= 1 and not take:
                    take = lsb | neigh
                x ^= lsb
            if take:
                depth += 1
                m &= ~take
                continue
            break
        if depth + cover_bound(m) <= best:
            return
        v_bit = 1 << max_v
        search(m & ~(v_bit | max_neigh), depth + 1)
        search(m ^ v_bit, depth)

    search(mask, 0)
    return best


def component_cover(mask, adj):
    size = mask.bit_count()
    if size <= 2:
        return size - 1 if size == 2 else 0
    bip = bipartite_cover(mask, adj)
    if bip >= 0:
        return bip
    deg_sum = 0
    min_deg = size
    x = mask
    while x:
        lsb = x & -x
        deg = (adj[lsb.bit_length() - 1] & mask).bit_count()
        deg_sum += deg
        if deg < min_deg:
            min_deg = deg
        x ^= lsb
    if min_deg == size - 1:
        return size - 1
    if deg_sum < 4 * size:
        return size - alpha_clique_cover(mask, adj)
    return size - clique_alpha(mask, adj)


def graph_cover(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    rest = active
    while rest:
        start = rest & -rest
        comp = start
        frontier = start
        while frontier:
            neigh = 0
            x = frontier
            while x:
                lsb = x & -x
                neigh |= adj[lsb.bit_length() - 1]
                x ^= lsb
            frontier = neigh & rest & ~comp
            comp |= frontier
        total += component_cover(comp, adj)
        rest &= ~comp
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = os.listdir(in_dir)
    name = names[0]
    with open(in_dir + "/" + name, "rb") as fh:
        data = fh.read()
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
        answers.append(str(graph_cover(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    try:
        fh = open(out_dir + "/" + out_name, "w")
    except OSError:
        os.makedirs(out_dir, exist_ok=True)
        fh = open(out_dir + "/" + out_name, "w")
    with fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
