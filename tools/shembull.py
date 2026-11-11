"""Shembull mësimor: ideja kryesore e zgjidhësit, hap pas hapi, mbi grafin e vogël të detyrës.

Bën të njëjtat gjëra si kodi C++ (src/elim.hpp), por pa asnjë optimizim, që të lexohet lehtë:
  1. loja e eliminimit      -> shkalla d(v) dhe fqinjët e mëvonshëm N+(v) të çdo kulmi
  2. pema e eliminimit      -> prindi i v = kulmi i N+(v) që eliminohet i pari
  3. rajoni për gjerësinë w -> T = Q + N+(q), ku Q janë pasardhësit e q me shkallë <= w
  4. vektori i vendimit     -> (S, pastaj Q, pastaj N+(q), t = |S|)
Në fund çdo vektor kontrollohet me vlerësuesin zyrtar (tools/verify.py).

përdorimi:  python tools/shembull.py
"""
import numpy as np

from verify import fitness

EDGES = [(0, 1), (0, 2), (1, 6), (2, 8), (3, 8), (3, 9), (4, 5), (4, 6), (4, 7)]
ORDER = [0, 1, 2, 4, 5, 3, 6, 8, 9, 7]          # renditja nga shembulli i detyrës
n = len(ORDER)


def eliminate(order):
    """Loja e eliminimit: kthen shkallët d(v) dhe bashkësitë N+(v)."""
    adj = {v: set() for v in order}
    for u, v in EDGES:
        adj[u].add(v)
        adj[v].add(u)
    deg, later = {}, {}
    for v in order:
        nb = adj.pop(v)                          # fqinjët ende të pa-eliminuar
        deg[v], later[v] = len(nb), nb
        for a in nb:                             # fqinjët bëhen klikë (fill-in)
            adj[a] |= nb - {a}
            adj[a].discard(v)
    return deg, later


def best_region(order, deg, later, w):
    """Torso më e madhe me gjerësi <= w që jep kjo renditje: (T, maja q)."""
    pos = {v: i for i, v in enumerate(order)}
    parent = {v: min(later[v], key=pos.get) if later[v] else None for v in order}
    best, best_q = set(), None
    for q in order:                              # q = maja e rajonit
        if deg[q] > w or (parent[q] is not None and deg[parent[q]] <= w):
            continue                             # maja: prindi i saj nuk hyn në rajon
        Q = {q}
        for v in reversed(order):                # nga prindërit te fëmijët
            if deg[v] <= w and parent[v] in Q:
                Q.add(v)
        T = Q | later[q]
        if len(T) > len(best):
            best, best_q = T, q
    return best, best_q


deg, later = eliminate(ORDER)
print("kulmi  shkalla  N+(v)")
for v in ORDER:
    print(f"{v:5d}  {deg[v]:7d}  {sorted(later[v])}")

graph = np.zeros((n, n), dtype=bool)
for u, v in EDGES:
    graph[u, v] = graph[v, u] = True

print("\n w  |torso|  t  vektori i vendimit")
for w in range(max(deg.values()) + 1):
    T, q = best_region(ORDER, deg, later, w)
    S = [v for v in ORDER if v not in T]
    Q = [v for v in ORDER if v in T and v not in later[q]]
    x = S + Q + [v for v in ORDER if v in later[q]] + [len(S)]
    width, t = fitness(graph, x)                 # kontroll me vlerësuesin zyrtar
    assert width <= w and t == n - len(T), (w, width, t)
    print(f"{w:2d}  {len(T):7d}  {t}  {x}")
