"""Draw a graph (optionally colouring the torso of a solution).

usage: python tools/plot_graph.py <easy|medium|hard> <out.png> [solutions.txt line_index]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx

ROOT = Path(__file__).resolve().parent.parent
name, out = sys.argv[1], sys.argv[2]
G = nx.read_edgelist(ROOT / "data" / f"{name}.gr", nodetype=int)
torso = set()
if len(sys.argv) > 3:
    line = (ROOT / sys.argv[3]).read_text().split("\n")[int(sys.argv[4])].split()
    x = [int(v) for v in line[2:]]
    perm, t = x[:-1], x[-1]
    torso = set(perm[t:])
pos = nx.kamada_kawai_layout(G) if G.number_of_nodes() < 1500 else nx.spring_layout(G, seed=1)
plt.figure(figsize=(14, 14))
col = ["tab:red" if v in torso else "tab:blue" for v in G.nodes()]
nx.draw_networkx_edges(G, pos, alpha=0.3, width=0.5)
nx.draw_networkx_nodes(G, pos, node_color=col, node_size=8)
plt.axis("off")
plt.tight_layout()
plt.savefig(out, dpi=110)
print("saved", out)
