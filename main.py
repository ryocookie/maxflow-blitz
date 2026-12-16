"""Max-Flow Blitz solver.

Reads one test file holding several directed flow networks back to back and
writes the exact integer maximum flow (source 0, sink N-1) of each network,
one per line.

Pipeline per network: bulk integer parsing of the whole file, then one pass
that filters useless edges (zero capacity, self-loops, into the source, out
of the sink), peels direct source->sink capacity, computes the trivial
upper bound min(capacity out of source, capacity into sink), and builds a
flat residual graph (to/cap/nxt linked adjacency, reverse edge = index ^ 1).
Parallel edges are aggregated only for mid-size low-bound networks, where
measurement showed aggregation pays. The solver is chosen by measured
dispatch: recursive Dinic for small dense networks; highest-label
push-relabel (gap heuristic, exact initial heights, periodic global
relabeling, with a work-budget fallback to Dinic) for unit-capacity,
grid-like and wide-source networks; Dinic with reverse level-graph pruning
for the rest. Every solver stops as soon as the flow reaches the upper
bound.
"""

import os
import sys

INF = 1 << 62


def build_arrays(n, nums, base, m):
    """One pass over nums[base:base+3*m] (u v c triples): filter useless
    edges, peel direct source->sink capacity, build flat residual arrays.
    Returns (head, to, cap, nxt, direct, bound, out_deg, unit)."""
    t = n - 1
    head = [-1] * n
    deg = [0] * n
    to = []
    cap = []
    nxt = []
    to_a = to.append
    cap_a = cap.append
    nxt_a = nxt.append
    idx = 0
    direct = 0
    out_s = 0
    in_t = 0
    out_deg = 0
    unit = True
    for j in range(base, base + 3 * m, 3):
        u = nums[j]
        v = nums[j + 1]
        c = nums[j + 2]
        if c > 1:
            unit = False
        if c == 0 or u == v or v == 0 or u == t:
            continue
        if u == 0 and v == t:
            direct += c
            continue
        if u == 0:
            out_s += c
            out_deg += 1
        if v == t:
            in_t += c
        to_a(v)
        cap_a(c)
        nxt_a(head[u])
        head[u] = idx
        to_a(u)
        cap_a(0)
        nxt_a(head[v])
        head[v] = idx + 1
        idx += 2
        deg[u] += 1
        deg[v] += 1
    bound = out_s if out_s < in_t else in_t
    return head, to, cap, nxt, direct, bound, out_deg, unit, deg


def aggregate_arrays(n, to, cap):
    """Rebuild arrays with parallel edges merged (used only where measured)."""
    agg = {}
    get = agg.get
    for e in range(0, len(to), 2):
        k = (to[e ^ 1] << 9) | to[e]
        agg[k] = get(k, 0) + cap[e]
    head = [-1] * n
    deg = [0] * n
    nto = []
    ncap = []
    nnxt = []
    to_a = nto.append
    cap_a = ncap.append
    nxt_a = nnxt.append
    idx = 0
    for k, c in agg.items():
        u = k >> 9
        v = k & 511
        to_a(v)
        cap_a(c)
        nxt_a(head[u])
        head[u] = idx
        to_a(u)
        cap_a(0)
        nxt_a(head[v])
        head[v] = idx + 1
        idx += 2
        deg[u] += 1
        deg[v] += 1
    return head, nto, ncap, nnxt, deg


def dinic_rec(n, head, to, cap, nxt, bound):
    """Dinic with recursive blocking-flow DFS (used for small networks)."""
    t = n - 1
    flow = 0
    level = [0] * n
    it = [0] * n

    def dfs(v, f):
        if v == t:
            return f
        pushed = 0
        e = it[v]
        lv1 = level[v] + 1
        while e != -1:
            if cap[e] and level[to[e]] == lv1:
                lim = f - pushed
                c = cap[e]
                d = dfs(to[e], lim if lim < c else c)
                if d:
                    cap[e] -= d
                    cap[e ^ 1] += d
                    pushed += d
                    if pushed >= f:
                        it[v] = e
                        return pushed
            e = nxt[e]
        it[v] = -1
        return pushed

    while flow < bound:
        level = [-1] * n
        level[0] = 0
        q = [0]
        qi = 0
        lt = -1
        while qi < len(q):
            v = q[qi]
            qi += 1
            if lt != -1 and level[v] >= lt:
                break
            lv = level[v] + 1
            e = head[v]
            while e != -1:
                if cap[e] and level[to[e]] == -1:
                    w = to[e]
                    level[w] = lv
                    if w == t:
                        lt = lv
                    q.append(w)
                e = nxt[e]
        if lt == -1:
            break
        it = head[:]
        flow += dfs(0, bound - flow)
    return flow


def dinic_bi(n, head, to, cap, nxt, bound):
    """Dinic with reverse level-graph pruning: each phase marks the nodes
    that can still reach the sink on a shortest path, then runs a recursive
    blocking-flow DFS with current arcs over the pruned level graph."""
    t = n - 1
    flow = 0
    level = [0] * n
    it = [0] * n
    good = bytearray(n)

    def dfs(v, f):
        if v == t:
            return f
        pushed = 0
        e = it[v]
        lv1 = level[v] + 1
        while e != -1:
            if cap[e] and level[to[e]] == lv1 and good[to[e]]:
                lim = f - pushed
                c = cap[e]
                d = dfs(to[e], lim if lim < c else c)
                if d:
                    cap[e] -= d
                    cap[e ^ 1] += d
                    pushed += d
                    if pushed >= f:
                        it[v] = e
                        return pushed
            e = nxt[e]
        it[v] = -1
        return pushed

    while flow < bound:
        level = [-1] * n
        level[0] = 0
        q = [0]
        q_a = q.append
        qi = 0
        lt = -1
        while qi < len(q):
            v = q[qi]
            qi += 1
            if lt != -1 and level[v] >= lt:
                break
            lv = level[v] + 1
            e = head[v]
            while e != -1:
                if cap[e] and level[to[e]] == -1:
                    w = to[e]
                    level[w] = lv
                    if w == t:
                        lt = lv
                    q_a(w)
                e = nxt[e]
        if lt == -1:
            break
        good = bytearray(n)
        good[t] = 1
        stack = [t]
        while stack:
            x = stack.pop()
            lx = level[x] - 1
            if lx < 0:
                continue
            e = head[x]
            while e != -1:
                if cap[e ^ 1] and level[to[e]] == lx and not good[to[e]]:
                    good[to[e]] = 1
                    stack.append(to[e])
                e = nxt[e]
        it = head[:]
        flow += dfs(0, bound - flow)
    return flow


PR_BUDGET = 60000


def push_relabel(n, head, to, cap, nxt, bound, deg):
    """Highest-label push-relabel with gap heuristic, exact initial heights
    (reverse BFS from the sink) and periodic global relabeling. Returns -1
    when the measured work budget is exceeded (caller falls back to Dinic)."""
    t = n - 1
    height = [0] * n
    excess = [0] * n
    it = head[:]
    hcap = 2 * n + 5
    count = [0] * hcap
    buckets = [[] for _ in range(hcap)]
    inbucket = bytearray(n)
    gr_threshold = 10 * n
    work = 0

    def global_relabel():
        nonlocal work
        work += len(to)
        for i in range(n):
            height[i] = -1
        height[t] = 0
        q = [t]
        qi = 0
        while qi < len(q):
            x = q[qi]
            qi += 1
            hx = height[x] + 1
            e = head[x]
            while e != -1:
                if cap[e ^ 1] and height[to[e]] == -1:
                    height[to[e]] = hx
                    q.append(to[e])
                e = nxt[e]
        for i in range(n):
            if height[i] == -1:
                height[i] = n
        height[0] = n
        for i in range(hcap):
            count[i] = 0
            buckets[i] = []
        for i in range(n):
            count[height[i]] += 1
            inbucket[i] = 0
            it[i] = head[i]
        maxh = -1
        for i in range(n):
            if i != 0 and i != t and excess[i] > 0:
                buckets[height[i]].append(i)
                inbucket[i] = 1
                if height[i] > maxh:
                    maxh = height[i]
        return maxh

    maxh = global_relabel()
    e = head[0]
    while e != -1:
        if cap[e]:
            w = to[e]
            excess[w] += cap[e]
            cap[e ^ 1] += cap[e]
            cap[e] = 0
            if w != t and not inbucket[w]:
                buckets[height[w]].append(w)
                inbucket[w] = 1
                if height[w] > maxh:
                    maxh = height[w]
        e = nxt[e]

    relabels = 0
    while maxh >= 0:
        if excess[t] >= bound:
            break
        if work > PR_BUDGET:
            return -1
        if not buckets[maxh]:
            maxh -= 1
            continue
        v = buckets[maxh].pop()
        inbucket[v] = 0
        while excess[v] > 0:
            work += deg[v]
            e = it[v]
            hv = height[v]
            while e != -1 and excess[v] > 0:
                if cap[e] and hv == height[to[e]] + 1:
                    w = to[e]
                    d = excess[v] if excess[v] < cap[e] else cap[e]
                    cap[e] -= d
                    cap[e ^ 1] += d
                    excess[v] -= d
                    excess[w] += d
                    if w != 0 and w != t and not inbucket[w]:
                        buckets[height[w]].append(w)
                        inbucket[w] = 1
                        if height[w] > maxh:
                            maxh = height[w]
                e = nxt[e]
            it[v] = e
            if excess[v] == 0:
                break
            old = height[v]
            count[old] -= 1
            minh = hcap
            work += deg[v]
            e = head[v]
            while e != -1:
                if cap[e] and height[to[e]] < minh:
                    minh = height[to[e]]
                e = nxt[e]
            height[v] = minh + 1
            count[height[v]] += 1
            it[v] = head[v]
            relabels += 1
            if count[old] == 0 and old < n:
                for i in range(n):
                    if i != 0 and i != t and old < height[i] < n:
                        count[height[i]] -= 1
                        height[i] = n + 1
                        count[n + 1] += 1
                        it[i] = head[i]
                        if excess[i] > 0:
                            buckets[n + 1].append(i)
                            inbucket[i] = 1
                if n + 1 > maxh:
                    maxh = n + 1
            if relabels >= gr_threshold:
                relabels = 0
                maxh = global_relabel()
                break
    return excess[t]


def solve_network(n, nums, base, m):
    head, to, cap, nxt, direct, bound, out_deg, unit, deg = build_arrays(n, nums, base, m)
    if bound == 0:
        return direct
    if 60 < n <= 320 and bound <= 20000 and not unit:
        head, to, cap, nxt, deg = aggregate_arrays(n, to, cap)
    if n <= 60 and not unit:
        return direct + dinic_rec(n, head, to, cap, nxt, bound)
    if unit or (bound <= 4000 and out_deg <= 4) or out_deg >= 100:
        cap0 = cap[:]
        r = push_relabel(n, head, to, cap, nxt, bound, deg)
        if r >= 0:
            return direct + r
        cap[:] = cap0
    return direct + dinic_bi(n, head, to, cap, nxt, bound)


def solve(data):
    nums = list(map(int, data.split()))
    out = []
    i = 0
    total = len(nums)
    while i < total:
        n = nums[i]
        m = nums[i + 1]
        base = i + 2
        out.append(str(solve_network(n, nums, base, m)))
        i = base + 3 * m
    return "\n".join(out) + ("\n" if out else "")


def main():
    names = []
    try:
        names = sorted(x for x in os.listdir("/input") if x.endswith(".in"))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
