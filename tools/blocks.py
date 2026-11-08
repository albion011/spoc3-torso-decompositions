"""Biconnected blocks of a graph: size, edges, degree profile, and grid-shape guess."""
import sys
from collections import Counter
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parent.parent
G = nx.read_edgelist(ROOT / "data" / f"{sys.argv[1]}.gr", nodetype=int)
blocks = [b for b in nx.biconnected_components(G) if len(b) > 2]
arts = set(nx.articulation_points(G))
print(f"{len(blocks)} non-trivial blocks; {len(arts)} articulation points")
for b in sorted(blocks, key=len, reverse=True):
    H = G.subgraph(b)
    degs = Counter(dict(H.degree()).values())
    # grid a x b: corners deg 2 (4), sides deg 3 (2(a+b)-8), inner deg 4 ((a-2)(b-2))
    guess = None
    for a in range(2, 60):
        if len(b) % a == 0:
            c = len(b) // a
            if a <= c and H.number_of_edges() == 2 * a * c - a - c and degs.get(2, 0) == 4:
                guess = (a, c)
    cut = sorted(v for v in b if v in arts)
    print(f"block |V|={len(b):4d} |E|={H.number_of_edges():4d} deg={sorted(degs.items())} "
          f"grid={guess} attach={cut[:5]}{'...' if len(cut) > 5 else ''} ({len(cut)} cut vertices)")
