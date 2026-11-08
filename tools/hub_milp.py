"""Exact single-hub model for small widths, solved as a MILP (SciPy / HiGHS).

Hub = vertices with core number >= K (the planted cliques of the hard graph). For width w:
    minimise |S|   s.t.  hub  is contained in  S u X,   N(S) contained in X,   |X| <= w + 1
with binaries s_v (v in S) and x_v (v in X = boundary of S, part of T). Hub-hub edges never
constrain anything, so only periphery vertices and hub vertices touching the periphery are
modelled. The boundary X becomes a clique of the torso, so |X| <= w + 1 is necessary; the
torso's treewidth is certified afterwards by the C++ oracle (`torso certify`).

usage: python tools/hub_milp.py <graph> <K> <out.txt> <w1,w2,...> [time_limit_s]
Writes one line per width: "w v1 v2 ..." listing T.
"""
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from analyze import core_numbers, load  # noqa: E402


def main():
    name, K, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    widths = [int(w) for w in sys.argv[4].split(",")]
    tlim = float(sys.argv[5]) if len(sys.argv) > 5 else 120.0
    n, _, adj = load(name)
    core = core_numbers(adj)
    hub = [core[v] >= K for v in range(n)]
    rel = sorted({v for v in range(n) if not hub[v]} |
                 {u for v in range(n) if not hub[v] for u in adj[v] if hub[u]})
    idx = {v: i for i, v in enumerate(rel)}
    m = len(rel)
    # variable layout: s_i = i, x_i = m + i
    rows, cols, vals, lo, hi = [], [], [], [], []
    r = 0

    def add(coefs, lb, ub):
        nonlocal r
        for c, a in coefs:
            rows.append(r); cols.append(c); vals.append(a)
        lo.append(lb); hi.append(ub)
        r += 1

    for v in rel:
        i = idx[v]
        if hub[v]:
            add([(i, 1), (m + i, 1)], 1, 1)        # hub vertex: S or X
        else:
            add([(i, 1), (m + i, 1)], 0, 1)        # at most one of S, X
    edges = set()
    for v in rel:
        if hub[v]:
            continue
        for u in adj[v]:
            edges.add((min(u, v), max(u, v)))
    for u, v in edges:
        iu, iv = idx[u], idx[v]
        add([(iu, 1), (iv, -1), (m + iv, -1)], -np.inf, 0)   # s_u <= s_v + x_v
        add([(iv, 1), (iu, -1), (m + iu, -1)], -np.inf, 0)   # s_v <= s_u + x_u
    budget_row = r
    add([(m + i, 1) for i in range(m)], 0, 0)               # |X| <= B (ub set per width)
    A = coo_matrix((vals, (rows, cols)), shape=(r, 2 * m)).tocsr()
    c = np.concatenate([np.ones(m), np.zeros(m)])
    print(f"{name}: hub={sum(hub)} modelled vertices={m} edges={len(edges)} rows={r}")
    with open(out, "a") as fo:
        for w in widths:
            hi_w = list(hi)
            hi_w[budget_row] = w + 1
            t0 = time.time()
            res = milp(c, constraints=LinearConstraint(A, lo, hi_w), integrality=np.ones(2 * m),
                       bounds=Bounds(0, 1), options={"time_limit": tlim, "disp": False})
            if res.x is None:
                print(f"w={w}: no solution ({res.message})")
                continue
            s = np.round(res.x[:m]).astype(int)
            S = {rel[i] for i in range(m) if s[i]} | {v for v in range(n) if hub[v] and v not in idx}
            T = [v for v in range(n) if v not in S]
            gap = getattr(res, "mip_gap", float("nan"))
            print(f"w={w}: |S|={len(S)} t={len(S)} |T|={len(T)} gap={gap} {time.time() - t0:.1f}s")
            fo.write(f"{w} " + " ".join(map(str, T)) + "\n")


if __name__ == "__main__":
    main()
