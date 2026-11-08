// Pareto archive over widths and optimal selection of <= 20 points for the hypervolume.
#pragma once
#include "elim.hpp"
#include <map>

// Missing area (n^2 - HV) for reference point (n, n) of a set of points (w, t):
//   sum_{a=0}^{n-1} min(n, min{t_i : w_i <= a}).
static long long missingArea(int n, const std::vector<std::pair<int, int>>& pts) {
    std::vector<int> m(n + 1, n);
    for (auto& p : pts) if (p.first <= n) m[p.first] = std::min(m[p.first], p.second);
    long long s = 0;
    int cur = n;
    for (int a = 0; a < n; a++) { cur = std::min(cur, m[a]); s += cur; }
    return s;
}

// Given best t for every width (t[w], w = 0..W), choose at most K points minimising
// the missing area. Exact DP over the Pareto staircase. Returns chosen widths.
static std::vector<int> selectPoints(int n, const std::vector<int>& t, int K, long long* area) {
    std::vector<int> cand;  // strictly improving widths
    int prev = n + 1;
    for (int w = 0; w < (int)t.size(); w++) if (t[w] < prev) { cand.push_back(w); prev = t[w]; }
    int P = (int)cand.size();
    const long long INF = (long long)4e18;
    // f[j][i]: min area over a in [cand[i], n) with j points, first one = cand[i]
    std::vector<std::vector<long long>> f(K + 1, std::vector<long long>(P, INF));
    std::vector<std::vector<int>> nx(K + 1, std::vector<int>(P, -1));
    for (int i = 0; i < P; i++) f[1][i] = (long long)t[cand[i]] * (n - cand[i]);
    for (int j = 2; j <= K; j++)
        for (int i = 0; i < P; i++)
            for (int i2 = i + 1; i2 < P; i2++) {
                if (f[j - 1][i2] >= INF) continue;
                long long v = (long long)t[cand[i]] * (cand[i2] - cand[i]) + f[j - 1][i2];
                if (v < f[j][i]) { f[j][i] = v; nx[j][i] = i2; }
            }
    long long best = INF; int bj = -1, bi = -1;
    for (int j = 1; j <= K; j++)
        for (int i = 0; i < P; i++) if (f[j][i] < INF) {
            long long v = (long long)n * cand[i] + f[j][i];
            if (v < best) { best = v; bj = j; bi = i; }
        }
    std::vector<int> ws;
    while (bi >= 0 && bj >= 1) { ws.push_back(cand[bi]); bi = nx[bj][bi]; bj--; }
    if (area) *area = best;
    return ws;
}

struct Archive {
    int n = 0, maxW = 0;
    std::vector<int> bestK;                    // best torso size per width
    std::vector<int> sigIdx, topV;             // which ordering / component realises it
    std::vector<std::vector<int>> sigmas;

    void init(int N) {
        n = N; maxW = std::min(N - 1, CAP);
        bestK.assign(maxW + 1, 0);
        sigIdx.assign(maxW + 1, -1);
        topV.assign(maxW + 1, -1);
    }
    // returns number of widths improved
    int offer(const std::vector<int>& sigma, const Curve& c) {
        int imp = 0, idx = -1;
        for (int w = 0; w <= maxW; w++)
            if (c.best[w] > bestK[w]) {
                if (idx < 0) { idx = (int)sigmas.size(); sigmas.push_back(sigma); }
                bestK[w] = c.best[w]; sigIdx[w] = idx; topV[w] = c.bestTop[w]; imp++;
            }
        return imp;
    }
    std::vector<int> tVector() const {
        std::vector<int> t(maxW + 1);
        int run = n;
        for (int w = 0; w <= maxW; w++) { run = std::min(run, n - bestK[w]); t[w] = run; }
        return t;
    }
    long long score(int K = 20) const {
        long long area;
        selectPoints(n, tVector(), K, &area);
        return -((long long)n * n - area);
    }
};
