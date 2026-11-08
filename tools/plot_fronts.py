"""Plot the Pareto fronts (width, t) of the final submissions as hypervolume staircases.

usage: python tools/plot_fronts.py figures/fronts.png
Fitness values are recomputed with the independent verifier (tools/verify.py).
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify import fitness, hypervolume, load_graph  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
for ax, name in zip(axes, ["easy", "medium", "hard"]):
    g = load_graph(name)
    n = g.shape[0]
    vecs = json.loads((ROOT / "submissions" / f"{name}.json").read_text())[0]["decisionVector"]
    pts = sorted(fitness(g, x) for x in vecs)
    xs, ys, best = [0], [n], n
    for w, t in pts:
        xs += [w, w]; ys += [best, min(best, t)]; best = min(best, t)
    xs.append(n if name != "hard" else 520); ys.append(best)
    ax.fill_between(xs, ys, n, step=None, alpha=0.25, label="hypervolume (dominated area)")
    ax.plot(xs, ys, color="tab:blue")
    ax.scatter([p[0] for p in pts], [p[1] for p in pts], color="tab:red", zorder=3, s=18, label="submitted points")
    if name == "hard":
        lb = [sum(max(0, K - (w + 1)) for K in (300, 400, 500)) for w in range(500)]
        ax.plot(range(500), lb, "--", color="gray", label="clique lower bound")
    ax.set_xlim(0, {"easy": 20, "medium": 280, "hard": 520}[name])
    ax.set_ylim(0, n * 1.02)
    ax.set_xlabel("width of torso (objective 1)")
    ax.set_ylabel("threshold t = n - |torso| (objective 2)")
    ax.set_title(f"{name}: n={n}, score={-hypervolume(pts, (n, n)):,}")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
plt.tight_layout()
plt.savefig(sys.argv[1], dpi=120)
print("saved", sys.argv[1])
