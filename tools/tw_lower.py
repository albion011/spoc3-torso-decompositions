"""Treewidth lower bounds: degeneracy and minor-min-width (MMW / contraction degeneracy).

MMW: repeatedly take a vertex v of minimum degree, record deg(v), and contract v into
its neighbour with the fewest common neighbours. tw(G) >= max recorded degree,
because treewidth does not increase under contraction and tw >= min degree.
usage: python tools/tw_lower.py <easy|medium|hard> [runs]
"""
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def load(name):
    adj = {}
    for line in open(ROOT / "data" / f"{name}.gr"):
        if not line.strip():
            continue
        u, v = map(int, line.split())
        adj.setdefault(u, set()).add(v)
        adj.setdefault(v, set()).add(u)
    return adj


def degeneracy(adj):
    g = {v: set(n) for v, n in adj.items()}
    best = 0
    while g:
        v = min(g, key=lambda x: len(g[x]))
        best = max(best, len(g[v]))
        for u in g[v]:
            g[u].discard(v)
        del g[v]
    return best


def mmw(adj, rng):
    g = {v: set(n) for v, n in adj.items()}
    best = 0
    while len(g) > 1:
        d = min(len(n) for n in g.values())
        cands = [v for v in g if len(g[v]) == d]
        v = rng.choice(cands)
        best = max(best, d)
        if d == 0:
            del g[v]
            continue
        u = min(g[v], key=lambda x: (len(g[x] & g[v]), rng.random()))
        # contract v into u
        for x in g[v]:
            g[x].discard(v)
            if x != u:
                g[x].add(u)
                g[u].add(x)
        g[u].discard(u)
        del g[v]
    return best


if __name__ == "__main__":
    name = sys.argv[1]
    runs = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    adj = load(name)
    print(f"{name}: degeneracy lower bound = {degeneracy(adj)}")
    rng = random.Random(1)
    print(f"{name}: MMW lower bound = {max(mmw(adj, rng) for _ in range(runs))}")
