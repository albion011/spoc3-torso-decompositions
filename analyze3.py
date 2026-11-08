"""Hard graph: per clique, how many vertices have k external neighbours; easy graph: the 2-core."""
from collections import Counter
from analyze import load, core_numbers

n, _, adj = load("hard")
core = core_numbers(adj)
for k in (299, 399, 499):
    K = {v for v in range(n) if core[v] == k}
    ext = Counter(len(adj[v] - K) for v in K)
    print(f"K{len(K)}: #vertices by external-degree:", sorted(ext.items()))
    other = Counter()
    for v in K:
        for u in adj[v] - K:
            other[core[u] if core[u] > 100 else "sparse"] += 1
    print("     external edges go to:", dict(other))

n, _, adj = load("easy")
core = core_numbers(adj)
C2 = [v for v in range(n) if core[v] == 2]
s = set(C2)
print("easy 2-core degree hist:", sorted(Counter(len(adj[v] & s) for v in C2).items()))
tree = [v for v in range(n) if core[v] == 1]
t = set(tree)
print("easy tree part degree hist:", sorted(Counter(len(adj[v]) for v in tree).items()),
      "attach edges:", [(v, u) for v in tree for u in adj[v] if u in s])
