// Constructive elimination orderings: randomized min-degree and min-fill.
#pragma once
#include "graph.hpp"

struct Greedy {
    const Graph& g;
    std::vector<u64> work, alive, nb;
    std::vector<int> deg, fill;
    std::vector<char> dead, dirty;
    explicit Greedy(const Graph& G) : g(G) {}

    void init() {
        int n = g.n, W = g.W;
        work = g.mat;
        alive.assign(W, 0);
        nb.assign(W, 0);
        for (int v = 0; v < n; v++) alive[v >> 6] |= 1ULL << (v & 63);
        dead.assign(n, 0);
        deg.resize(n);
        for (int v = 0; v < n; v++) deg[v] = (int)g.adj[v].size();
    }

    int curDeg(int v) {
        const u64* r = &work[(size_t)v * g.W];
        int d = 0;
        for (int k = 0; k < g.W; k++) d += popc(r[k] & alive[k]);
        return d;
    }

    // number of missing edges inside N(v)
    int curFill(int v) {
        int W = g.W;
        const u64* r = &work[(size_t)v * W];
        int d = 0;
        for (int k = 0; k < W; k++) { nb[k] = r[k] & alive[k]; d += popc(nb[k]); }
        long long s = 0;
        for (int k = 0; k < W; k++)
            for (u64 x = nb[k]; x; x &= x - 1) {
                int u = k * 64 + ctz(x);
                const u64* ru = &work[(size_t)u * W];
                int c = 0;
                for (int j = 0; j < W; j++) c += popc(nb[j] & ru[j]);
                s += d - 1 - c;
            }
        return (int)(s / 2);
    }

    // eliminate v; returns its neighbourhood (still alive vertices) in `out`
    void eliminate(int v, std::vector<int>& out) {
        int W = g.W;
        dead[v] = 1;
        alive[v >> 6] &= ~(1ULL << (v & 63));
        u64* rv = &work[(size_t)v * W];
        for (int k = 0; k < W; k++) nb[k] = rv[k] & alive[k];
        out.clear();
        for (int k = 0; k < W; k++)
            for (u64 x = nb[k]; x; x &= x - 1) out.push_back(k * 64 + ctz(x));
        std::vector<u64> nbc(nb);
        for (int u : out) {
            u64* ru = &work[(size_t)u * W];
            for (int j = 0; j < W; j++) ru[j] |= nbc[j];
            ru[u >> 6] &= ~(1ULL << (u & 63));
        }
    }

    // randomized min-degree: pick uniformly among vertices with degree <= min + slack,
    // optionally ties broken by min-fill when useFill is set.
    std::vector<int> minDegree(Rng& rng, int slack = 0, bool useFill = false) {
        init();
        int n = g.n;
        std::vector<int> order, nbv, cand;
        order.reserve(n);
        for (int it = 0; it < n; it++) {
            int mn = 1 << 30;
            for (int v = 0; v < n; v++) if (!dead[v] && deg[v] < mn) mn = deg[v];
            cand.clear();
            for (int v = 0; v < n; v++) if (!dead[v] && deg[v] <= mn + slack) cand.push_back(v);
            int v;
            if (useFill && cand.size() > 1) {
                int bf = 1 << 30;
                std::vector<int> c2;
                for (int c : cand) {
                    int f = curFill(c);
                    if (f < bf) { bf = f; c2.clear(); }
                    if (f == bf) c2.push_back(c);
                }
                v = c2[rng.below((int)c2.size())];
            } else {
                v = cand[rng.below((int)cand.size())];
            }
            order.push_back(v);
            eliminate(v, nbv);
            for (int u : nbv) deg[u] = curDeg(u);
        }
        return order;
    }

    // randomized min-fill (ties random, degree as secondary key); lazy fill updates
    std::vector<int> minFill(Rng& rng, double noise = 0.0) {
        init();
        int n = g.n;
        fill.assign(n, 0);
        for (int v = 0; v < n; v++) fill[v] = curFill(v);
        std::vector<int> order, nbv, cand;
        std::vector<int> mark(n, -1);
        for (int it = 0; it < n; it++) {
            double bestKey = 1e18;
            cand.clear();
            for (int v = 0; v < n; v++) if (!dead[v]) {
                double key = fill[v] + 1e-3 * deg[v];
                if (noise > 0) key *= 1.0 + noise * rng.uni();
                if (key < bestKey - 1e-9) { bestKey = key; cand.clear(); }
                if (key <= bestKey + 1e-9) cand.push_back(v);
            }
            int v = cand[rng.below((int)cand.size())];
            order.push_back(v);
            eliminate(v, nbv);
            // affected: N(v) and their neighbours
            for (int u : nbv) {
                deg[u] = curDeg(u);
                const u64* ru = &work[(size_t)u * g.W];
                for (int k = 0; k < g.W; k++)
                    for (u64 x = ru[k] & alive[k]; x; x &= x - 1) mark[k * 64 + ctz(x)] = it;
                mark[u] = it;
            }
            for (int x = 0; x < n; x++) if (!dead[x] && mark[x] == it) fill[x] = curFill(x);
        }
        return order;
    }
};
