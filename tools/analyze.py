"""Quick structural statistics of the three challenge graphs."""
import sys
from collections import Counter
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data"


def load(name):
    edges = [tuple(map(int, l.split())) for l in open(DATA / f"{name}.gr") if l.strip()]
    n = max(max(e) for e in edges) + 1
    adj = [set() for _ in range(n)]
    for u, v in edges:
        if u != v:
            adj[u].add(v)
            adj[v].add(u)
    return n, edges, adj


def core_numbers(adj):
    n = len(adj)
    deg = [len(a) for a in adj]
    core = [0] * n
    alive = [True] * n
    import heapq
    h = [(deg[v], v) for v in range(n)]
    heapq.heapify(h)
    k = 0
    while h:
        d, v = heapq.heappop(h)
        if not alive[v] or d != deg[v]:
            continue
        k = max(k, d)
        core[v] = k
        alive[v] = False
        for u in adj[v]:
            if alive[u]:
                deg[u] -= 1
                heapq.heappush(h, (deg[u], u))
    return core


def min_degree_width(adj):
    """Width of the greedy min-degree elimination ordering (treewidth upper bound)."""
    g = [set(a) for a in adj]
    alive = set(range(len(g)))
    w = 0
    while alive:
        v = min(alive, key=lambda x: len(g[x]))
        nb = g[v]
        w = max(w, len(nb))
        for a in nb:
            g[a] |= nb
            g[a].discard(a)
            g[a].discard(v)
        alive.discard(v)
        g[v] = set()
    return w


for name in (sys.argv[1:] or ["easy", "medium", "hard"]) if __name__ == "__main__" else []:
    n, edges, adj = load(name)
    deg = [len(a) for a in adj]
    dup = len(edges) - sum(deg) // 2
    core = core_numbers(adj)
    print(f"== {name}: n={n} m={sum(deg)//2} (dup/self lines={dup}) "
          f"deg min/avg/max={min(deg)}/{sum(deg)/n:.1f}/{max(deg)} degeneracy={max(core)}")
    dc = Counter(deg)
    print("   deg histogram (lowest):", sorted(dc.items())[:12])
    cc = Counter(core)
    print("   core sizes:", sorted(cc.items())[:15], "..." if len(cc) > 15 else "")
    if n < 1500:
        print("   min-degree width:", min_degree_width(adj))
