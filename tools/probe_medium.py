"""Structure probe for the medium graph: split off dense cores, inspect the big sparse part."""
from collections import Counter
from pathlib import Path

import networkx as nx

ROOT = Path(__file__).resolve().parent.parent
G = nx.read_edgelist(ROOT / "data" / "medium.gr", nodetype=int)
core = nx.core_number(G)
dense = {v for v in G if core[v] >= 10}
H = G.subgraph([v for v in G if v not in dense]).copy()
comps = sorted(nx.connected_components(H), key=len, reverse=True)
big = G.subgraph(comps[0]).copy()
print("big part:", big.number_of_nodes(), big.number_of_edges())
tri = nx.triangles(big)
print("triangles per vertex (hist):", sorted(Counter(tri.values()).items())[:15])
print("clustering:", round(nx.average_clustering(big), 3))
print("degree hist:", sorted(Counter(d for _, d in big.degree()).items()))
cl = max(len(c) for c in nx.find_cliques(big))
print("clique number of big part:", cl)
# neighbourhood structure of a degree-5 vertex
v = next(x for x, d in big.degree() if d == 5)
print("deg-5 vertex", v, "nbr degrees:", sorted(big.degree(u) for u in big[v]),
      "edges among nbrs:", big.subgraph(big[v]).number_of_edges())
v = next(x for x, d in big.degree() if d == 9)
print("deg-9 vertex", v, "nbr degrees:", sorted(big.degree(u) for u in big[v]),
      "edges among nbrs:", big.subgraph(big[v]).number_of_edges())
print("diameter:", nx.diameter(big))
D = G.subgraph(dense)
print("dense part:", D.number_of_nodes(), D.number_of_edges(), "components:",
      [len(c) for c in nx.connected_components(D)])
print("clique number dense:", max(len(c) for c in nx.find_cliques(D)))
others = comps[1:]
print("other sparse comps:", [len(c) for c in others][:10])
