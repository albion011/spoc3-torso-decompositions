"""Dissect hard-graph solutions: clique membership of T, S components and their boundaries."""
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analyze import load, core_numbers

n, _, adj = load("hard")
core = core_numbers(adj)
label = {}
for v in range(n):
    label[v] = {299: "A", 399: "B", 499: "C"}.get(core[v], "p")
zero_ext = {v for v in range(n) if label[v] != "p" and all(label[u] == label[v] for u in adj[v])}

best = {}
for f in sys.argv[2:]:
    for line in Path(f).read_text().split("\n"):
        p = line.split()
        if len(p) != n + 3:
            continue
        w, t = int(p[0]), int(p[1])
        if w not in best or t < best[w][0]:
            best[w] = (t, list(map(int, p[2:])))

for w in map(int, sys.argv[1].split(",")):
    t, x = best[w]
    T = set(x[t:-1])
    S = set(range(n)) - T
    cnt = Counter(label[v] for v in T)
    zt = Counter(label[v] for v in T if v in zero_ext)
    # S components
    seen, comps = set(), []
    for s in S:
        if s in seen:
            continue
        st, comp = [s], []
        seen.add(s)
        while st:
            v = st.pop(); comp.append(v)
            for u in adj[v]:
                if u in S and u not in seen:
                    seen.add(u); st.append(u)
        bd = set().union(*(adj[v] & T for v in comp))
        comps.append((len(comp), Counter(label[v] for v in comp), len(bd), Counter(label[b] for b in bd)))
    comps.sort(key=lambda c: -c[0])
    print(f"w={w} t={t} |T|={len(T)}  T by part={dict(cnt)} zero-ext in T={dict(zt)}")
    for c in comps[:6]:
        print(f"    S-comp size={c[0]} parts={dict(c[1])} |boundary|={c[2]} boundary parts={dict(c[3])}")
    print(f"    ... {len(comps)} S components in total")
