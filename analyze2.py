"""Deeper structure probe: core shells, near-cliques and how they attach to the rest."""
import sys
from collections import Counter
from analyze import load, core_numbers

name = sys.argv[1]
n, edges, adj = load(name)
core = core_numbers(adj)
print("full core distribution:", sorted(Counter(core).items()))

# group vertices by core value and test density of each shell
by = {}
for v in range(n):
    by.setdefault(core[v], []).append(v)
for k, vs in sorted(by.items()):
    if len(vs) < 20:
        continue
    s = set(vs)
    inner = sum(len(adj[v] & s) for v in vs) // 2
    full = len(vs) * (len(vs) - 1) // 2
    ext = [len(adj[v] - s) for v in vs]
    bnd = set().union(*(adj[v] - s for v in vs))
    print(f"shell core={k:4d} size={len(vs):5d} density={inner/full:.4f} "
          f"ext-nbrs/vertex min/avg/max={min(ext)}/{sum(ext)/len(ext):.2f}/{max(ext)} "
          f"|boundary|={len(bnd)} boundary cores={sorted(Counter(core[b] for b in bnd).items())[:10]}")

# sparse part: vertices with small core; component structure after removing dense shells
dense = {v for v in range(n) if core[v] >= int(sys.argv[2])} if len(sys.argv) > 2 else set()
if dense:
    rest = [v for v in range(n) if v not in dense]
    seen, comps = set(), []
    for s0 in rest:
        if s0 in seen:
            continue
        st, comp = [s0], []
        seen.add(s0)
        while st:
            v = st.pop()
            comp.append(v)
            for u in adj[v]:
                if u not in dense and u not in seen:
                    seen.add(u)
                    st.append(u)
        comps.append(comp)
    print(f"removing {len(dense)} dense vertices -> {len(comps)} components, sizes:",
          sorted((len(c) for c in comps), reverse=True)[:20])
    for c in sorted(comps, key=len, reverse=True)[:5]:
        cs = set(c)
        m = sum(len(adj[v] & cs) for v in c) // 2
        att = set().union(*(adj[v] & dense for v in c))
        print(f"   comp size={len(c)} edges={m} deg hist={sorted(Counter(len(adj[v] & cs) for v in c).items())} "
              f"attached dense vertices={len(att)}")
