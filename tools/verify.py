"""Independent verifier: NumPy port of the official SpOC-3 torso evaluator + 2-D hypervolume.

The official code (official/udp_*.py) needs torch + pygmo; this port reproduces
`graph_torso_udp._perm2fitness` / `fitness` / `combine_scores` line by line on a dense
boolean matrix, so a submission can be checked without those dependencies.

usage:  python tools/verify.py <easy|medium|hard> <submission.json | solutions.txt>
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
MAX_TW = 500
PROBLEM_FILE = {"small-graph": "easy", "medium-graph": "medium", "large-graph": "hard"}


def load_graph(name):
    edges = np.loadtxt(ROOT / "data" / f"{name}.gr", dtype=np.int64).reshape(-1, 2)
    n = int(edges.max()) + 1
    g = np.zeros((n, n), dtype=bool)
    g[edges[:, 0], edges[:, 1]] = True
    g[edges[:, 1], edges[:, 0]] = True
    return g


def fitness(graph, x):
    """Exactly mirrors graph_torso_udp.fitness: returns [max_degree_of_torso, t]."""
    n = graph.shape[0]
    x = np.asarray(x, dtype=np.int32)
    perm, t = x[:-1], int(x[-1])
    if len(set(perm.tolist())) != len(perm):
        return [MAX_TW + 1, n]
    torso = graph.copy()
    max_degree = 0
    for step, v in enumerate(perm):
        nz = np.flatnonzero(torso[v])
        degree = len(nz)
        if step >= t and degree > max_degree:
            max_degree = degree
        if degree > MAX_TW:
            max_degree = MAX_TW + 1
            break
        if degree > 1:  # torch.combinations(nz, 2) -> clique on nz, no self loops
            torso[np.ix_(nz, nz)] = True
            torso[nz, nz] = False
        torso[v, nz] = False
        torso[nz, v] = False
    return [max_degree, t]


def hypervolume(points, ref):
    """Area dominated by `points` (minimisation) inside the box bounded by `ref`."""
    pts = sorted((p for p in points if p[0] < ref[0] and p[1] < ref[1]))
    area, best_t = 0, ref[1]
    for i, (w, t) in enumerate(pts):
        best_t = min(best_t, t)
        nxt = pts[i + 1][0] if i + 1 < len(pts) else ref[0]
        area += (nxt - w) * (ref[1] - best_t)
    return area


def read_vectors(path):
    path = Path(path)
    if path.suffix == ".json":
        sub = json.loads(path.read_text())
        assert isinstance(sub, list) and len(sub) == 1
        entry = sub[0]
        assert entry["challenge"] == "spoc-3-torso-decompositions"
        return entry["problem"], entry["decisionVector"]
    vecs = []
    for line in path.read_text().split("\n"):
        if line.strip():
            vecs.append([int(v) for v in line.split()[2:]])
    return None, vecs


def main():
    name, path = sys.argv[1], sys.argv[2]
    problem, vecs = read_vectors(path)
    if problem is not None:
        assert PROBLEM_FILE[problem] == name, f"problem id {problem} does not match graph {name}"
        assert len(vecs) <= 20, "at most 20 decision vectors allowed"
    graph = load_graph(name)
    n = graph.shape[0]
    pts = []
    for i, x in enumerate(vecs):
        assert len(x) == n + 1, f"vector {i} has length {len(x)}, expected {n + 1}"
        assert sorted(x[:-1]) == list(range(n)), f"vector {i} is not a permutation of 0..n-1"
        assert 0 <= x[-1] <= n - 1, f"vector {i}: threshold out of range"
        f = fitness(graph, x)
        pts.append(f)
        print(f"vector {i:2d}: width={f[0]:4d}  t={f[1]:5d}  torso size={n - f[1]}")
    score = -hypervolume(pts, (n, n))
    print(f"{name}: n={n}  vectors={len(vecs)}  score = {score}")


if __name__ == "__main__":
    main()
