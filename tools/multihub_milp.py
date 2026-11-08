"""Exact multi-hub model for graphs with planted cliques (hard instance), MILP via HiGHS.

S is split into H components S_1..S_H ("hubs"); each has its own boundary X_k = N(S_k),
which becomes a clique of the torso, hence |X_k| <= w + 1. Cliques K of size > w + 1 can
keep at most w + 1 vertices in T. Model (k = hub index):
  s[k,v], x[k,v] in {0,1}:  v in S_k  /  v in X_k (then v is in T)
  sum_k s[k,v] <= 1,   x[k,v] <= 1 - sum_j s[j,v]
  every edge uv not inside a clique:  s[k,u] <= s[k,v] + x[k,v]   (and symmetric)
  clique K, hub k: y[K,k] >= s[k,v] (v in K),  s[k,v] + x[k,v] >= y[K,k]  (v in K)
  zero-external twins of K (adjacent only inside K) are aggregated into integer counts
  |X_k| <= w + 1,   |T n K| <= w + 1,   minimise |S| = sum s
Different hubs are automatically non-adjacent (x[k,v] = 0 when v lies in another hub).
The torso treewidth is certified afterwards (`torso certify`).

usage: python tools/multihub_milp.py <out.txt> <w1,w2,...> [hubs=3] [time_limit_s=300]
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


def build_and_solve(n, adj, cliques, w, H, tlim):
    clique_of = {}
    for ci, K in enumerate(cliques):
        for v in K:
            clique_of[v] = ci
    zero = [sorted(v for v in K if all(clique_of.get(u) == ci for u in adj[v])) for ci, K in enumerate(cliques)]
    zero_set = set(v for z in zero for v in z)
    verts = [v for v in range(n) if v not in zero_set]          # individually modelled
    vid = {v: i for i, v in enumerate(verts)}
    m, C = len(verts), len(cliques)
    # variable layout
    S0 = 0                       # s[k,i] = S0 + k*m + i
    X0 = H * m                   # x[k,i]
    Y0 = 2 * H * m               # y[K,k] = Y0 + K*H + k
    ZS0 = Y0 + C * H             # zs[K,k] (count of zero-ext twins in S_k)
    ZX0 = ZS0 + C * H            # zx[K,k] (count in X_k)
    nv = ZX0 + C * H
    rows, cols, vals, lo, hi = [], [], [], [], []
    r = [0]

    def add(coefs, lb, ub):
        for c, a in coefs:
            rows.append(r[0]); cols.append(c); vals.append(a)
        lo.append(lb); hi.append(ub)
        r[0] += 1

    s = lambda k, v: S0 + k * m + vid[v]
    x = lambda k, v: X0 + k * m + vid[v]
    for v in verts:
        add([(s(k, v), 1) for k in range(H)], 0, 1)
        for k in range(H):
            add([(x(k, v), 1)] + [(s(j, v), 1) for j in range(H)], 0, 1)
    seen = set()
    for u in verts:
        for v in adj[u]:
            if v in zero_set or (u, v) in seen:
                continue
            seen.add((u, v)); seen.add((v, u))
            if u in clique_of and clique_of.get(v) == clique_of[u]:
                continue                                   # handled by clique linking
            for k in range(H):
                add([(s(k, u), 1), (s(k, v), -1), (x(k, v), -1)], -np.inf, 0)
                add([(s(k, v), 1), (s(k, u), -1), (x(k, u), -1)], -np.inf, 0)
    for ci, K in enumerate(cliques):
        Zc = len(zero[ci])
        for k in range(H):
            y = Y0 + ci * H + k
            for v in K:
                if v in zero_set:
                    continue
                add([(y, 1), (s(k, v), -1)], 0, np.inf)               # y >= s
                add([(s(k, v), 1), (x(k, v), 1), (y, -1)], 0, np.inf)  # s + x >= y
            zs, zx = ZS0 + ci * H + k, ZX0 + ci * H + k
            add([(zs, 1), (y, -Zc)], -np.inf, 0)                       # zs <= Zc*y
            add([(zs, 1), (zx, 1), (y, -Zc)], 0, np.inf)               # zs + zx >= Zc*y
        # zero-ext twins: each is in at most one hub / boundary
        add([(ZS0 + ci * H + k, 1) for k in range(H)] + [(ZX0 + ci * H + k, 1) for k in range(H)], 0, Zc)
        # |T n K| <= w+1 :  |K| - sum_k s - sum_k zs <= w+1
        coefs = [(s(k, v), -1) for v in K if v not in zero_set for k in range(H)]
        coefs += [(ZS0 + ci * H + k, -1) for k in range(H)]
        add(coefs, -np.inf, w + 1 - len(K))
    for k in range(H):                                          # |X_k| <= w+1
        add([(x(k, v), 1) for v in verts] + [(ZX0 + ci * H + k, 1) for ci in range(C)], 0, w + 1)
    for k in range(H - 1):                                      # symmetry breaking: |S_k| >= |S_k+1|
        add([(s(k, v), 1) for v in verts] + [(s(k + 1, v), -1) for v in verts]
            + [(ZS0 + ci * H + k, 1) for ci in range(C)] + [(ZS0 + ci * H + k + 1, -1) for ci in range(C)], 0, np.inf)
    A = coo_matrix((vals, (rows, cols)), shape=(r[0], nv)).tocsr()
    c = np.zeros(nv)
    c[S0:S0 + H * m] = 1
    c[ZS0:ZS0 + C * H] = 1
    ub = np.ones(nv)
    for ci in range(C):
        for k in range(H):
            ub[ZS0 + ci * H + k] = ub[ZX0 + ci * H + k] = len(zero[ci])
    t0 = time.time()
    res = milp(c, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nv),
               bounds=Bounds(np.zeros(nv), ub), options={"time_limit": tlim, "disp": False})
    if res.x is None:
        return None, res, time.time() - t0, (nv, r[0])
    sol = np.round(res.x).astype(int)
    S = set()
    for k in range(H):
        for v in verts:
            if sol[s(k, v)]:
                S.add(v)
    # assign concrete zero-ext twins to S according to the counts
    for ci in range(C):
        cnt = sum(sol[ZS0 + ci * H + k] for k in range(H))
        S.update(zero[ci][:cnt])
    T = [v for v in range(n) if v not in S]
    return T, res, time.time() - t0, (nv, r[0])


def main():
    out = sys.argv[1]
    widths = [int(w) for w in sys.argv[2].split(",")]
    H = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    tlim = float(sys.argv[4]) if len(sys.argv) > 4 else 300.0
    n, _, adj = load("hard")
    core = core_numbers(adj)
    cliques = [sorted(v for v in range(n) if core[v] == k) for k in (299, 399, 499)]
    for K in cliques:
        assert all(len(adj[v] & set(K)) == len(K) - 1 for v in K), "not a clique"
    with open(out, "a") as fo:
        for w in widths:
            T, res, dt, size = build_and_solve(n, adj, cliques, w, H, tlim)
            if T is None:
                print(f"w={w}: no solution ({res.message})", flush=True)
                continue
            gap = getattr(res, "mip_gap", float("nan"))
            print(f"w={w}: t={n - len(T)} |T|={len(T)} gap={gap:.3f} vars/rows={size} {dt:.0f}s", flush=True)
            fo.write(f"{w} " + " ".join(map(str, T)) + "\n")


if __name__ == "__main__":
    main()
