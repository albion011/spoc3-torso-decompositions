"""Merge solution files, select the best <= 20 points by exact DP and write the submission.

Solution files contain lines "w t p_1 ... p_n t" (w, t = exact fitness from the solver).
The leaderboard score is -HV of the points w.r.t. reference (n, n); equivalently we
minimise the uncovered area  A = sum_{a=0}^{n-1} min(n, min{t_i : w_i <= a}).

usage: python tools/build_submission.py <easy|medium|hard> <out.json> <solution files...>
"""
import glob
import json
import sys
from pathlib import Path

PROBLEM_ID = {"easy": "small-graph", "medium": "medium-graph", "hard": "large-graph"}
N = {"easy": 1357, "medium": 1399, "hard": 2426}
K = 20


def read_points(files, n):
    best = {}  # w -> (t, vector)
    for f in files:
        for line in Path(f).read_text().split("\n"):
            parts = line.split()
            if len(parts) != n + 3:
                continue
            w, t = int(parts[0]), int(parts[1])
            x = [int(v) for v in parts[2:]]
            if w > 500 or x[-1] != t:
                continue
            if w not in best or t < best[w][0]:
                best[w] = (t, x)
    return best


def select(best, n, k=K):
    """Exact DP over the Pareto staircase: choose <= k points minimising uncovered area."""
    cand, prev = [], n + 1
    for w in sorted(best):
        if best[w][0] < prev:
            cand.append(w)
            prev = best[w][0]
    t = [best[w][0] for w in cand]
    P = len(cand)
    INF = float("inf")
    # f[j][i] = min area over a in [cand[i], n) using j points, the first being cand[i]
    f = [[INF] * P for _ in range(k + 1)]
    nxt = [[-1] * P for _ in range(k + 1)]
    for i in range(P):
        f[1][i] = t[i] * (n - cand[i])
    for j in range(2, k + 1):
        for i in range(P):
            for i2 in range(i + 1, P):
                v = t[i] * (cand[i2] - cand[i]) + f[j - 1][i2]
                if v < f[j][i]:
                    f[j][i], nxt[j][i] = v, i2
    best_area, bj, bi = INF, -1, -1
    for j in range(1, k + 1):
        for i in range(P):
            v = n * cand[i] + f[j][i]
            if v < best_area:
                best_area, bj, bi = v, j, i
    chosen = []
    while bi >= 0 and bj >= 1:
        chosen.append(cand[bi])
        bi, bj = nxt[bj][bi], bj - 1
    return chosen, best_area


def main():
    name, out = sys.argv[1], sys.argv[2]
    files = [f for pat in sys.argv[3:] for f in glob.glob(pat)]
    n = N[name]
    best = read_points(files, n)
    chosen, area = select(best, n)
    vectors = [best[w][1] for w in chosen]
    # same fields as ESA's official submission_helper.py (name/description are expected)
    sub = [{"decisionVector": vectors, "problem": PROBLEM_ID[name],
            "challenge": "spoc-3-torso-decompositions",
            "name": f"torso-{name}", "description": "elimination-tree regions + ILS + min-cut/MILP"}]
    Path(out).write_text(json.dumps(sub, indent=6))
    pts = sorted((w, best[w][0]) for w in chosen)
    print(f"{name}: {len(files)} files, {len(best)} widths; chosen {len(chosen)} points")
    print("points:", pts)
    print(f"predicted score = {-(n * n - area)}")


if __name__ == "__main__":
    main()
