// Hub-cut construction for graphs with a dense "hub" (high core number) and a sparse
// periphery (the hard instance: three planted cliques + tree-like periphery).
//
// For small widths the hub must lie in S, so S = hub + everything the hub reaches, and
// its boundary X (the T-vertices adjacent to S) becomes a clique of the torso: |X| <= w+1.
// We choose a cut set X (hub or periphery vertices) maximising
//     f(X) = |X| + |periphery vertices not reachable from hub \ X in G - X|
// by simulated annealing (each evaluation is a BFS over the periphery only).
// The resulting T is then certified/trimmed by the torso oracle.
#pragma once
#include "graph.hpp"
#include <cmath>

struct HubCut {
    const Graph& g;
    int n;
    std::vector<char> isHub;
    std::vector<int> per;                 // periphery vertices
    std::vector<std::vector<int>> pAdj;   // periphery neighbours of periphery vertex
    std::vector<std::vector<int>> hAdj;   // hub neighbours of periphery vertex
    std::vector<int> cand;                // candidate cut vertices
    std::vector<int> freeHub;             // per periphery vertex: # hub nbrs not in X
    std::vector<char> inX, reached;
    std::vector<int> queue;

    HubCut(const Graph& G, const std::vector<int>& core, int K) : g(G), n(G.n) {
        isHub.assign(n, 0);
        for (int v = 0; v < n; v++) isHub[v] = core[v] >= K;
        pAdj.assign(n, {}); hAdj.assign(n, {});
        std::vector<char> isCand(n, 0);
        for (int v = 0; v < n; v++) if (!isHub[v]) {
            per.push_back(v);
            isCand[v] = 1;
            for (int u : g.adj[v]) {
                if (isHub[u]) { hAdj[v].push_back(u); isCand[u] = 1; }
                else pAdj[v].push_back(u);
            }
        }
        for (int v = 0; v < n; v++) if (isCand[v]) cand.push_back(v);
        inX.assign(n, 0); reached.assign(n, 0); freeHub.assign(n, 0);
    }

    void resetCounts() {
        for (int p : per) {
            int c = 0;
            for (int h : hAdj[p]) if (!inX[h]) c++;
            freeHub[p] = c;
        }
    }
    void toggle(int v) {
        inX[v] ^= 1;
        if (isHub[v]) {
            int d = inX[v] ? -1 : 1;
            for (int u : g.adj[v]) if (!isHub[u]) freeHub[u] += d;
        }
    }
    int value() {
        queue.clear();
        for (int p : per) {
            reached[p] = 0;
            if (!inX[p] && freeHub[p] > 0) { reached[p] = 1; queue.push_back(p); }
        }
        for (size_t h = 0; h < queue.size(); h++)
            for (int u : pAdj[queue[h]]) if (!inX[u] && !reached[u]) { reached[u] = 1; queue.push_back(u); }
        int x = 0;
        for (int v : cand) x += inX[v];
        return x + (int)per.size() - (int)queue.size() - countPerInX();
    }
    int countPerInX() { int c = 0; for (int p : per) c += inX[p]; return c; }

    // ---- parametric minimum cut -------------------------------------------------------
    // Minimise lamDen*|S| + lamNum*|X| subject to hub \subseteq S u X and N(S) \subseteq X.
    // Network: source -> h_in (inf) for hub h; v_in -> v_out (lamNum) = "v in X";
    // v_out -> sink (lamDen) = "v in S"; u_out -> v_in (inf) for every edge with a
    // periphery endpoint (hub-hub edges never constrain anything and are dropped).
    struct Dinic {
        struct E { int to; long long cap; };
        std::vector<E> e; std::vector<std::vector<int>> adj; std::vector<int> lvl, it;
        explicit Dinic(int N) : adj(N), lvl(N), it(N) {}
        void add(int a, int b, long long c) {
            adj[a].push_back((int)e.size()); e.push_back({b, c});
            adj[b].push_back((int)e.size()); e.push_back({a, 0});
        }
        bool bfs(int s, int t) {
            std::fill(lvl.begin(), lvl.end(), -1);
            std::vector<int> q = {s}; lvl[s] = 0;
            for (size_t h = 0; h < q.size(); h++)
                for (int id : adj[q[h]]) if (e[id].cap > 0 && lvl[e[id].to] < 0) { lvl[e[id].to] = lvl[q[h]] + 1; q.push_back(e[id].to); }
            return lvl[t] >= 0;
        }
        long long dfs(int v, int t, long long f) {
            if (v == t) return f;
            for (int& i = it[v]; i < (int)adj[v].size(); i++) {
                E& ed = e[adj[v][i]];
                if (ed.cap > 0 && lvl[ed.to] == lvl[v] + 1) {
                    long long d = dfs(ed.to, t, std::min(f, ed.cap));
                    if (d > 0) { ed.cap -= d; e[adj[v][i] ^ 1].cap += d; return d; }
                }
            }
            return 0;
        }
        long long maxflow(int s, int t) {
            long long f = 0;
            while (bfs(s, t)) { std::fill(it.begin(), it.end(), 0); while (long long d = dfs(s, t, (long long)4e18)) f += d; }
            return f;
        }
    };

    // returns the cut set X (as membership) for lambda = lamNum / lamDen
    std::vector<char> minCut(long long lamNum, long long lamDen) {
        const long long INF = (long long)1e15;
        int N = 2 * n + 2, s = 2 * n, t = 2 * n + 1;
        std::vector<char> rel(n, 0);          // vertices that matter: periphery + hub attachments
        for (int p : per) { rel[p] = 1; for (int h : hAdj[p]) rel[h] = 1; }
        Dinic d(N);
        for (int v = 0; v < n; v++) if (rel[v]) {
            d.add(2 * v, 2 * v + 1, lamNum);
            d.add(2 * v + 1, t, lamDen);
            if (isHub[v]) d.add(s, 2 * v, INF);
        }
        for (int p : per)
            for (int u : g.adj[p]) {            // both directions, each edge seen from p
                d.add(2 * p + 1, 2 * u, INF);
                if (isHub[u]) d.add(2 * u + 1, 2 * p, INF);
            }
        d.maxflow(s, t);
        // source side = reachable in residual graph
        std::vector<char> src(N, 0);
        std::vector<int> q = {s}; src[s] = 1;
        for (size_t h = 0; h < q.size(); h++)
            for (int id : d.adj[q[h]]) if (d.e[id].cap > 0 && !src[d.e[id].to]) { src[d.e[id].to] = 1; q.push_back(d.e[id].to); }
        std::vector<char> X(n, 0);
        for (int v = 0; v < n; v++) if (rel[v] && src[2 * v] && !src[2 * v + 1]) X[v] = 1;
        return X;
    }

    // greedy pruning: drop the X vertex whose removal costs least until |X| <= B
    std::vector<char> prune(std::vector<char> X, int B) {
        inX = X; resetCounts();
        std::vector<int> xs;
        for (int v : cand) if (inX[v]) xs.push_back(v);
        while ((int)xs.size() > B) {
            int bestI = -1, bestV = -1;
            for (int i = 0; i < (int)xs.size(); i++) {
                toggle(xs[i]);
                int val = value();
                toggle(xs[i]);
                if (val > bestV) { bestV = val; bestI = i; }
            }
            toggle(xs[bestI]);
            xs[bestI] = xs.back(); xs.pop_back();
        }
        return inX;
    }

    // simulated annealing over X with |X| <= B, optionally starting from X0; returns T
    std::vector<char> solve(int B, long long iters, Rng& rng, const std::vector<char>* X0 = nullptr,
                            double T0 = 3.0) {
        std::fill(inX.begin(), inX.end(), 0);
        resetCounts();
        std::vector<int> X;
        if (X0) for (int v : cand) if ((*X0)[v] && (int)X.size() < B) { toggle(v); X.push_back(v); }
        int cur = value(), best = cur;
        std::vector<char> bestX(inX);
        double T1 = 0.05;
        for (long long it = 0; it < iters; it++) {
            double temp = T0 * pow(T1 / T0, (double)it / iters);
            int type = rng.below(3);
            int a = -1, b = -1;
            if ((type == 0 || X.empty()) && (int)X.size() < B) {              // add
                a = cand[rng.below((int)cand.size())];
                if (inX[a]) continue;
                toggle(a);
            } else if (type == 1 && !X.empty()) {                             // remove
                b = rng.below((int)X.size());
                toggle(X[b]);
            } else {                                                          // swap
                if (X.empty()) continue;
                a = cand[rng.below((int)cand.size())];
                if (inX[a]) continue;
                b = rng.below((int)X.size());
                toggle(a); toggle(X[b]);
            }
            int nv = value();
            if (nv >= cur || rng.uni() < exp((nv - cur) / temp)) {
                cur = nv;
                if (b >= 0) { X[b] = X.back(); X.pop_back(); }
                if (a >= 0) X.push_back(a);
                if (cur > best) { best = cur; bestX = inX; }
            } else {                                                          // undo
                if (a >= 0) toggle(a);
                if (b >= 0) toggle(X[b]);
            }
        }
        inX = bestX;
        resetCounts();
        value();
        std::vector<char> T(n, 0);
        for (int v : cand) if (inX[v]) T[v] = 1;
        for (int p : per) if (!reached[p]) T[p] = 1;
        return T;
    }
};
