import os

BIT = [1 << i for i in range(64)]


def kuhn_tau(adj, left_mask, right_mask, n):
    # Maximum matching size in a bipartite graph (Koenig: equals min vertex cover).
    if left_mask.bit_count() > right_mask.bit_count():
        left_mask, right_mask = right_mask, left_mask
    lefts = []
    m = left_mask
    while m:
        b = m & -m
        nb = adj[b.bit_length() - 1] & right_mask
        lst = []
        while nb:
            bb = nb & -nb
            lst.append(bb.bit_length() - 1)
            nb ^= bb
        lefts.append(lst)
        m ^= b
    match_r = [-1] * n
    seen = [0] * n
    stamp = [0]

    def try_k(u):
        for w in lefts[u]:
            if seen[w] == stamp[0]:
                continue
            seen[w] = stamp[0]
            if match_r[w] < 0 or try_k(match_r[w]):
                match_r[w] = u
                return True
        return False

    cnt = 0
    for u in sorted(range(len(lefts)), key=lambda i: len(lefts[i])):
        stamp[0] += 1
        if try_k(u):
            cnt += 1
    return cnt


def mcs_plain_alpha(adj, alive, n):
    # Max clique in the complement graph (= max independent set), Tomita MCS.
    cadj = [0] * n
    m = alive
    while m:
        b = m & -m
        cadj[b.bit_length() - 1] = alive & ~adj[b.bit_length() - 1] & ~b
        m ^= b
    best = [0]

    def expand(depth, P):
        order = []
        colors = []
        color = 0
        p = P
        while p:
            color += 1
            avail = p
            cls = 0
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                cls |= b
                avail &= ~(b | cadj[v])
            p &= ~cls
        i = len(order) - 1
        while i >= 0:
            if depth + colors[i] <= best[0]:
                return
            v = order[i]
            new_p = P & cadj[v]
            if new_p:
                expand(depth + 1, new_p)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            P &= ~BIT[v]
            i -= 1

    expand(0, alive)
    return best[0]


def degeneracy_order(adj, alive):
    # Vertices ordered so the last ones are removed first when repeatedly
    # deleting a maximum-degree vertex (degeneracy order of the complement).
    verts = []
    deg = {}
    m = alive
    while m:
        b = m & -m
        v = b.bit_length() - 1
        verts.append(v)
        deg[v] = (adj[v] & alive).bit_count()
        m ^= b
    maxd = max(deg.values())
    buckets = [set() for _ in range(maxd + 1)]
    for v in verts:
        buckets[deg[v]].add(v)
    rem = alive
    removal = []
    cur = maxd
    for _ in range(len(verts)):
        while cur >= 0 and not buckets[cur]:
            cur -= 1
        v = buckets[cur].pop()
        removal.append(v)
        rem &= ~BIT[v]
        nb = adj[v] & rem
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            buckets[deg[u]].discard(u)
            deg[u] -= 1
            buckets[deg[u]].add(u)
            nb ^= b
        if cur < maxd:
            cur += 1
            while cur <= maxd and not buckets[cur]:
                cur += 1
            cur -= 1
    removal.reverse()
    return removal


def mcs_ordered_alpha(adj, alive, degen, local):
    if degen:
        verts = degeneracy_order(adj, alive)
    else:
        verts = []
        m = alive
        while m:
            b = m & -m
            verts.append(b.bit_length() - 1)
            m ^= b
        verts.sort(key=lambda v: (adj[v] & alive).bit_count())
    k = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    cadj = [0] * k
    full = (1 << k) - 1
    for i, v in enumerate(verts):
        cm = full & ~BIT[i]
        mm = adj[v] & alive
        while mm:
            b = mm & -mm
            cm &= ~BIT[pos[b.bit_length() - 1]]
            mm ^= b
        cadj[i] = cm
    # Greedy clique lower bound from a few starts.
    best = 0
    best_set = 0
    for s in range(min(k, 6)):
        cand = cadj[s] & ~((1 << (s + 1)) - 1)
        size = 1
        clique = BIT[s]
        while cand:
            b = cand & -cand
            size += 1
            clique |= b
            cand &= cadj[b.bit_length() - 1]
        if size > best:
            best = size
            best_set = clique
    if local:
        # 1-swap local improvement of the greedy clique.
        improved = True
        while improved:
            improved = False
            mm = full & ~best_set
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                nonnb = best_set & ~cadj[v]
                if nonnb == 0:
                    best_set |= b
                    best += 1
                    improved = True
                    break
                if nonnb & (nonnb - 1) == 0:
                    cand_set = (best_set & ~nonnb) | b
                    cand = full & ~cand_set
                    mm2 = cand_set
                    while mm2:
                        bb = mm2 & -mm2
                        cand &= cadj[bb.bit_length() - 1]
                        mm2 ^= bb
                    while cand:
                        bb = cand & -cand
                        cand_set |= bb
                        cand &= cadj[bb.bit_length() - 1]
                    if cand_set.bit_count() > best:
                        best_set = cand_set
                        best = cand_set.bit_count()
                        improved = True
                        break
                mm ^= b
    best = [best]

    def expand(depth, P):
        order = []
        colors = []
        color = 0
        p = P
        while p:
            color += 1
            avail = p
            cls = 0
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                cls |= b
                avail &= ~(b | cadj[v])
            p &= ~cls
        i = len(order) - 1
        while i >= 0:
            if depth + colors[i] <= best[0]:
                return
            v = order[i]
            new_p = P & cadj[v]
            if new_p:
                expand(depth + 1, new_p)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            P &= ~BIT[v]
            i -= 1

    expand(0, full)
    return best[0]


def tau(n, adj):
    deg_sum = 0
    alive = 0
    for v in range(n):
        a = adj[v]
        if a:
            alive |= BIT[v]
            deg_sum += a.bit_count()
    if not alive:
        return 0
    k = alive.bit_count()
    if deg_sum >= 13 * k:
        return k - mcs_plain_alpha(adj, alive, n)
    total = 0
    rest = alive
    while rest:
        # One connected component, 2-coloured on the way.
        seed = rest & -rest
        comp = seed
        color_a = seed
        color_b = 0
        frontier = seed
        rest ^= seed
        bip = True
        cur_is_a = True
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            if cur_is_a:
                if nb & color_a:
                    bip = False
                new = nb & rest
                color_b |= new
            else:
                if nb & color_b:
                    bip = False
                new = nb & rest
                color_a |= new
            comp |= new
            rest &= ~new
            frontier = new
            cur_is_a = not cur_is_a
        ck = comp.bit_count()
        if ck == 1:
            continue
        if bip:
            ds = 0
            m = comp
            while m:
                b = m & -m
                ds += (adj[b.bit_length() - 1] & comp).bit_count()
                m ^= b
            if ds <= 11 * ck:
                total += kuhn_tau(adj, color_a, color_b, n)
            else:
                total += ck - mcs_plain_alpha(adj, comp, n)
        else:
            # Leaf stripping: a leaf's neighbour is in some minimum cover.
            a = comp
            add = 0
            while True:
                progressed = False
                m = a
                while m:
                    b = m & -m
                    m ^= b
                    if not a & b:
                        continue
                    nb = adj[b.bit_length() - 1] & a
                    if nb == 0:
                        a ^= b
                        progressed = True
                    elif nb & (nb - 1) == 0:
                        a &= ~(b | nb)
                        add += 1
                        progressed = True
                if not progressed or not a:
                    break
            total += add
            if a:
                ak = a.bit_count()
                if ak == 1:
                    continue
                # Regular-like sparse cores get the degeneracy ordering.
                dmin = 64
                dmax = 0
                dsum = 0
                m = a
                while m:
                    b = m & -m
                    d = (adj[b.bit_length() - 1] & a).bit_count()
                    dsum += d
                    if d < dmin:
                        dmin = d
                    if d > dmax:
                        dmax = d
                    m ^= b
                degen = dmax - dmin <= 2 and 3 * ak <= dsum <= 10 * ak
                total += ak - mcs_ordered_alpha(adj, a, degen, not degen)
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    out = []
    p = 1
    for _ in range(nums[0]):
        n = nums[p]
        m = nums[p + 1]
        p += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[p]
            v = nums[p + 1]
            p += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        out.append(str(tau(n, adj)))
    stem = name[:-3] if name.endswith(".in") else name
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + stem + ".out", "w") as fh:
        fh.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
