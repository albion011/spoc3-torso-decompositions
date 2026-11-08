// Elimination game, elimination-tree torso curve and decision-vector construction.
//
// Notation: an ordering sigma eliminates vertices left to right. When v is eliminated
// its still-alive neighbours N+(v) become a clique (fill-in) and deg[v] = |N+(v)|.
// This is exactly the official evaluator (graph_torso_udp._perm2fitness).
#pragma once
#include "graph.hpp"

static const int CAP = 500;  // official max_tw: any degree > CAP makes the vector worthless

struct Elim {
    const Graph& g;
    std::vector<u64> work, alive, nb;
    std::vector<int> pos;
    explicit Elim(const Graph& G) : g(G), work(G.mat.size()), alive(G.W), nb(G.W), pos(G.n) {}

    // Runs the elimination of `order`. Fills deg[] and parent[] (elimination forest,
    // parent = earliest eliminated vertex of N+(v), -1 for roots). If `rec` >= 0 the
    // set N+(rec) is stored in recNb. Returns false iff some degree exceeds `cap`.
    bool run(const std::vector<int>& order, std::vector<int>& deg, std::vector<int>& parent,
             int cap = CAP, int rec = -1, std::vector<int>* recNb = nullptr) {
        const int n = g.n, W = g.W;
        std::copy(g.mat.begin(), g.mat.end(), work.begin());
        std::fill(alive.begin(), alive.end(), ~0ULL);
        if (n % 64) alive[W - 1] = (1ULL << (n % 64)) - 1;
        for (int i = 0; i < n; i++) pos[order[i]] = i;
        deg.assign(n, 0);
        parent.assign(n, -1);
        bool ok = true;
        for (int i = 0; i < n; i++) {
            int v = order[i];
            alive[v >> 6] &= ~(1ULL << (v & 63));
            u64* rv = &work[(size_t)v * W];
            int d = 0;
            for (int k = 0; k < W; k++) { nb[k] = rv[k] & alive[k]; d += popc(nb[k]); }
            deg[v] = d;
            if (d > cap) { ok = false; break; }
            int best = -1, bp = n;
            if (v == rec && recNb) recNb->clear();
            for (int k = 0; k < W; k++)
                for (u64 x = nb[k]; x; x &= x - 1) {
                    int u = k * 64 + ctz(x);
                    if (pos[u] < bp) { bp = pos[u]; best = u; }
                    if (v == rec && recNb) recNb->push_back(u);
                    u64* ru = &work[(size_t)u * W];
                    for (int j = 0; j < W; j++) ru[j] |= nb[j];
                    ru[u >> 6] &= ~(1ULL << (u & 63));
                }
            parent[v] = best;
        }
        return ok;
    }
};

// For every width w: best[w] = max over the maximal connected components Q of the
// sub-forest {v : deg[v] <= w} of |Q| + deg[top(Q)], i.e. the largest torso of width
// <= w obtainable from this elimination tree (re-rooted at top(Q)). bestTop[w] = top(Q).
// Union-find sweep over increasing w, O(n alpha(n)).
struct Curve {
    std::vector<int> best, bestTop;
    std::vector<int> uf, sz, top, cnt, start, byDeg;
    std::vector<int> chStart, chList;

    int find(int x) { while (uf[x] != x) { uf[x] = uf[uf[x]]; x = uf[x]; } return x; }
    // put the set of `lower` under the set of `upper` (upper's top stays the top)
    void unite(int lower, int upper) {
        int a = find(lower), b = find(upper);
        if (a == b) return;
        int t = top[b];
        if (sz[a] > sz[b]) std::swap(a, b);
        uf[a] = b; sz[b] += sz[a]; top[b] = t;
    }

    void compute(const std::vector<int>& deg, const std::vector<int>& parent, int maxW) {
        int n = (int)deg.size();
        best.assign(maxW + 1, 0);
        bestTop.assign(maxW + 1, -1);
        uf.resize(n); sz.resize(n); top.resize(n);
        // children lists (CSR)
        chStart.assign(n + 1, 0);
        for (int v = 0; v < n; v++) if (parent[v] >= 0) chStart[parent[v] + 1]++;
        for (int v = 0; v < n; v++) chStart[v + 1] += chStart[v];
        chList.resize(chStart[n]);
        std::vector<int> fillp(chStart.begin(), chStart.end() - 1);
        for (int v = 0; v < n; v++) if (parent[v] >= 0) chList[fillp[parent[v]]++] = v;
        // bucket vertices by degree
        int D = 0;
        for (int v = 0; v < n; v++) D = std::max(D, deg[v]);
        cnt.assign(D + 2, 0);
        for (int v = 0; v < n; v++) cnt[deg[v] + 1]++;
        for (int d = 0; d <= D; d++) cnt[d + 1] += cnt[d];
        byDeg.resize(n);
        std::vector<int> fp(cnt.begin(), cnt.end() - 1);
        for (int v = 0; v < n; v++) byDeg[fp[deg[v]]++] = v;
        std::vector<char> act(n, 0);
        int runBest = 0, runTop = -1;
        for (int w = 0; w <= maxW; w++) {
            if (w <= D) {
                for (int i = cnt[w]; i < cnt[w + 1]; i++) {
                    int v = byDeg[i];
                    act[v] = 1; uf[v] = v; sz[v] = 1; top[v] = v;
                }
                for (int i = cnt[w]; i < cnt[w + 1]; i++) {
                    int v = byDeg[i];
                    for (int j = chStart[v]; j < chStart[v + 1]; j++)
                        if (act[chList[j]]) unite(chList[j], v);
                    if (parent[v] >= 0 && act[parent[v]]) unite(v, parent[v]);
                }
                for (int i = cnt[w]; i < cnt[w + 1]; i++) {
                    int r = find(byDeg[i]);
                    int val = sz[r] + deg[top[r]];
                    if (val > runBest) { runBest = val; runTop = top[r]; }
                }
            }
            best[w] = std::min(runBest, (int)deg.size());
            bestTop[w] = runTop;
        }
    }
};

// Build the decision vector (permutation + threshold) realising the torso of width <= w
// described by elimination order `sigma` and component top `q`:
//   T = Q u N+(q) where Q = descendants of q reachable through vertices of deg <= w,
//   S = V \ T is eliminated first, then Q in sigma order, then N+(q).
// The S order is sigma-restricted; if that breaks the global cap we fall back to a
// greedy min-degree order inside S (the torso does not depend on the order of S).
struct Builder {
    const Graph& g;
    Elim el;
    explicit Builder(const Graph& G) : g(G), el(G) {}

    // returns true and fills x (n+1 entries) on success
    bool build(const std::vector<int>& sigma, int w, int q, std::vector<int>& x) {
        int n = g.n;
        std::vector<int> deg, par, nq;
        el.run(sigma, deg, par, 1 << 30, q, &nq);   // analysis pass: never abort
        std::vector<std::vector<int>> ch(n);
        for (int v = 0; v < n; v++) if (par[v] >= 0) ch[par[v]].push_back(v);
        std::vector<char> inT(n, 0);
        std::vector<int> st = {q};
        inT[q] = 1;
        while (!st.empty()) {
            int v = st.back(); st.pop_back();
            for (int c : ch[v]) if (deg[c] <= w && !inT[c]) { inT[c] = 1; st.push_back(c); }
        }
        std::vector<int> Q;
        for (int v : sigma) if (inT[v]) Q.push_back(v);
        for (int u : nq) inT[u] = 2;
        std::vector<int> S, Up;
        for (int v : sigma) {
            if (!inT[v]) S.push_back(v);
            else if (inT[v] == 2) Up.push_back(v);
        }
        x.clear();
        x.insert(x.end(), S.begin(), S.end());
        x.insert(x.end(), Q.begin(), Q.end());
        x.insert(x.end(), Up.begin(), Up.end());
        int t = (int)S.size();
        std::vector<int> d2, p2;
        if (!el.run(x, d2, p2, CAP)) {
            // reorder S greedily by minimum current degree (only S vertices eliminated)
            reorderS(S, inT);
            x.clear();
            x.insert(x.end(), S.begin(), S.end());
            x.insert(x.end(), Q.begin(), Q.end());
            x.insert(x.end(), Up.begin(), Up.end());
            if (!el.run(x, d2, p2, CAP)) return false;
        }
        int f = 0;
        for (int i = t; i < n; i++) f = std::max(f, d2[x[i]]);
        if (f > w) return false;
        x.push_back(t);
        return true;
    }

    // min-degree elimination restricted to the vertex set S (bitset implementation)
    void reorderS(std::vector<int>& S, const std::vector<char>& inT) {
        int n = g.n, W = g.W;
        std::vector<u64> work(g.mat), alive(W, 0), nb(W);
        for (int v = 0; v < n; v++) alive[v >> 6] |= 1ULL << (v & 63);
        std::vector<char> left(n, 0);
        for (int v : S) left[v] = 1;
        std::vector<int> out;
        for (size_t it = 0; it < S.size(); it++) {
            int bv = -1, bd = 1 << 30;
            for (int v : S) if (left[v]) {
                const u64* rv = &work[(size_t)v * W];
                int d = 0;
                for (int k = 0; k < W; k++) d += popc(rv[k] & alive[k]);
                if (d < bd) { bd = d; bv = v; }
            }
            int v = bv;
            left[v] = 0;
            out.push_back(v);
            alive[v >> 6] &= ~(1ULL << (v & 63));
            u64* rv = &work[(size_t)v * W];
            for (int k = 0; k < W; k++) nb[k] = rv[k] & alive[k];
            for (int k = 0; k < W; k++)
                for (u64 xx = nb[k]; xx; xx &= xx - 1) {
                    int u = k * 64 + ctz(xx);
                    u64* ru = &work[(size_t)u * W];
                    for (int j = 0; j < W; j++) ru[j] |= nb[j];
                    ru[u >> 6] &= ~(1ULL << (u & 63));
                }
        }
        S = out;
        (void)inT;
    }
};
