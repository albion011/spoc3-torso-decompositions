// Torso decomposition solver (ESA SpOC 3, GECCO 2024).
//
// usage:
//   torso baseline <graph.gr> <out.txt> <runs> <seed> [kinds-mask]
//         greedy orderings (1 min-degree, 2 min-degree+fill ties, 4 min-fill,
//         8 noisy min-fill, 16 frontier sweep); each gives a full curve via the
//         elimination-tree regions; the best vector per width is written.
//   torso ls       <graph.gr> <out.txt> <sec_per_w> <seed> <wlist> <oracle> [init.txt]
//         iterated local search over the torso set T for each width in wlist
//         (oracle bits: 1 min-degree, 2 sweep, 4 min-fill, 8 periodic min-fill).
//   torso hubcut   <graph.gr> <out.txt> <sa_iters> <seed> <wlist> <coreK>
//         parametric min-cut + simulated annealing for the single-hub model.
//   torso certify  <graph.gr> <Tsets.txt> <out.txt> <seed>
//         turns torso sets ("w v1 v2 ...", e.g. from the MILP) into vectors.
//   torso eval     <graph.gr> <solutions.txt>
//
// Solutions file: one decision vector per line: "w t p_1 ... p_n t".
#include "front.hpp"
#include "heuristics.hpp"
#include "ils.hpp"
#include "hubcut.hpp"
#include <cmath>
#include <functional>
#include <queue>
#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>

static double now() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// exact official fitness of a decision vector: (width of torso, t); width CAP+1 if invalid
static std::pair<int, int> fitness(const Graph& g, Elim& el, const std::vector<int>& x) {
    int n = g.n;
    std::vector<int> perm(x.begin(), x.begin() + n), deg, par;
    int t = x[n];
    std::vector<char> seen(n, 0);
    for (int v : perm) { if (v < 0 || v >= n || seen[v]) return {CAP + 1, n}; seen[v] = 1; }
    if (!el.run(perm, deg, par, CAP)) return {CAP + 1, t};
    int f = 0;
    for (int i = t; i < n; i++) f = std::max(f, deg[perm[i]]);
    return {f, t};
}

// k-core numbers (bucket peeling)
static std::vector<int> coreNumbers(const Graph& g) {
    int n = g.n;
    std::vector<int> deg(n), core(n, 0);
    std::vector<char> done(n, 0);
    std::priority_queue<std::pair<int, int>, std::vector<std::pair<int, int>>, std::greater<std::pair<int, int>>> pq;
    for (int v = 0; v < n; v++) { deg[v] = (int)g.adj[v].size(); pq.push({deg[v], v}); }
    int k = 0;
    while (!pq.empty()) {
        int d = pq.top().first, v = pq.top().second;
        pq.pop();
        if (done[v] || d != deg[v]) continue;
        done[v] = 1;
        k = std::max(k, d);
        core[v] = k;
        for (int u : g.adj[v]) if (!done[u]) { deg[u]--; pq.push({deg[u], u}); }
    }
    return core;
}

// "3-7" -> 3..7, "1,4,9" -> list
static std::vector<int> parseList(const std::string& s) {
    std::vector<int> r;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        size_t d = tok.find('-');
        if (d == std::string::npos) r.push_back(atoi(tok.c_str()));
        else for (int a = atoi(tok.substr(0, d).c_str()); a <= atoi(tok.substr(d + 1).c_str()); a++) r.push_back(a);
    }
    return r;
}

static std::vector<std::vector<int>> readSolutions(const std::string& path, int n) {
    std::vector<std::vector<int>> res;
    std::ifstream fi(path);
    std::string line;
    while (std::getline(fi, line)) {
        std::istringstream ss(line);
        int w, t;
        if (!(ss >> w >> t)) continue;
        std::vector<int> x(n + 1);
        for (auto& v : x) ss >> v;
        res.push_back(x);
    }
    return res;
}

static void writeSolutions(const Graph& g, Archive& ar, const std::string& out) {
    Builder b(g);
    Elim el(g);
    std::ofstream fo(out);
    int written = 0, prevK = 0;
    for (int w = 0; w <= ar.maxW; w++) {
        if (ar.bestK[w] <= prevK || ar.sigIdx[w] < 0) continue;
        std::vector<int> x;
        if (!b.build(ar.sigmas[ar.sigIdx[w]], w, ar.topV[w], x)) {
            fprintf(stderr, "build failed for w=%d\n", w);
            continue;
        }
        auto f = fitness(g, el, x);
        if (f.first > w || f.second != g.n - ar.bestK[w])
            fprintf(stderr, "mismatch w=%d: got (%d,%d) expected t=%d\n", w, f.first, f.second, g.n - ar.bestK[w]);
        prevK = g.n - f.second;
        fo << f.first << " " << f.second;
        for (int v : x) fo << " " << v;
        fo << "\n";
        written++;
    }
    fprintf(stderr, "wrote %d solutions to %s\n", written, out.c_str());
}

static void report(const Archive& ar) {
    long long area;
    auto ws = selectPoints(ar.n, ar.tVector(), 20, &area);
    auto t = ar.tVector();
    int W0 = -1;
    for (int w = 0; w <= ar.maxW; w++) if (t[w] == 0) { W0 = w; break; }
    printf("score %lld  (W0=%d)  points:", -((long long)ar.n * ar.n - area), W0);
    for (int i = (int)ws.size() - 1; i >= 0; i--) printf(" (%d,%d)", ws[i], t[ws[i]]);
    printf("\n");
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "see source for usage\n"); return 1; }
    std::string mode = argv[1];
    Graph g;
    if (!g.load(argv[2])) { fprintf(stderr, "cannot read %s\n", argv[2]); return 1; }
    fprintf(stderr, "graph n=%d m=%d\n", g.n, g.m);

    if (mode == "eval") {
        std::ifstream fi(argv[3]);
        std::string line;
        Elim el(g);
        std::vector<std::pair<int, int>> pts;
        while (std::getline(fi, line)) {
            std::istringstream ss(line);
            int w, t;
            if (!(ss >> w >> t)) continue;
            std::vector<int> x(g.n + 1);
            for (auto& v : x) ss >> v;
            auto f = fitness(g, el, x);
            printf("claimed (%d,%d) -> fitness (%d,%d)\n", w, t, f.first, f.second);
            pts.push_back(f);
        }
        printf("score(all points) = %lld\n", -((long long)g.n * g.n - missingArea(g.n, pts)));
        return 0;
    }

    if (mode == "baseline") {
        std::string out = argv[3];
        int runs = atoi(argv[4]);
        Rng rng(atoll(argv[5]));
        Archive ar; ar.init(g.n);
        Greedy gr(g);
        Elim el(g);
        Curve cv;
        std::vector<int> deg, par;
        double t0 = now();
        int mask = argc > 6 ? atoi(argv[6]) : 31;
        std::vector<int> kinds;
        for (int k = 0; k < 5; k++) if (mask >> k & 1) kinds.push_back(k);
        std::vector<u64> all(g.W, 0);
        for (int v = 0; v < g.n; v++) all[v >> 6] |= 1ULL << (v & 63);
        Sweep sw(g.n, g.W, g.mat.data());
        for (int r = 0; r < runs; r++) {
            int kind = kinds[r % kinds.size()];
            std::vector<int> sigma;
            if (kind == 0) sigma = gr.minDegree(rng, 0, false);
            else if (kind == 1) sigma = gr.minDegree(rng, 0, true);
            else if (kind == 2) sigma = gr.minFill(rng, 0.0);
            else if (kind == 3) sigma = gr.minFill(rng, 0.3);
            else sigma = sw.run(all, rng, rng.below(g.n), 0.5 + 50 * rng.uni());
            bool ok = el.run(sigma, deg, par, CAP);
            int width = 0;
            for (int v = 0; v < g.n; v++) width = std::max(width, deg[v]);
            if (!ok) { printf("run %d kind %d: exceeds cap\n", r, kind); continue; }
            cv.compute(deg, par, ar.maxW);
            int imp = ar.offer(sigma, cv);
            printf("run %d kind %d width %d improved %d  t=%.1fs  ", r, kind, width, imp, now() - t0);
            report(ar);
            fflush(stdout);
        }
        writeSolutions(g, ar, out);
        return 0;
    }
    if (mode == "ls") {
        // torso ls <graph> <out.txt> <sec_per_w> <seed> <wlist> <oracle 1|2|3> [init.txt]
        std::string out = argv[3];
        double secs = atof(argv[4]);
        Rng rng(atoll(argv[5]));
        std::vector<int> ws = parseList(argv[6]);
        int oracle = atoi(argv[7]);
        std::vector<std::vector<int>> init;
        if (argc > 8) init = readSolutions(argv[8], g.n);
        Elim el(g);
        Builder b(g);
        Twins twins(g);
        fprintf(stderr, "twin classes: %d\n", (int)twins.members.size());
        std::vector<std::pair<int, int>> initFit;
        for (auto& x : init) initFit.push_back(fitness(g, el, x));
        std::vector<int> prevX;
        int prevK = 0;
        std::ofstream fo(out, std::ios::app);
        for (int w : ws) {
            // warm start: largest known torso of width <= w, with its certified order
            const std::vector<int>* best = nullptr;
            int bestInit = 0, bt = 0;
            for (size_t i = 0; i < init.size(); i++)
                if (initFit[i].first <= w && g.n - initFit[i].second > bestInit) {
                    bestInit = g.n - initFit[i].second; best = &init[i]; bt = initFit[i].second;
                }
            if (prevK > bestInit) { best = &prevX; bestInit = prevK; bt = g.n - prevK; }
            std::vector<char> T0(g.n, 0);
            std::vector<int> hint;
            if (best) {
                for (int i = bt; i < g.n; i++) { T0[(*best)[i]] = 1; hint.push_back((*best)[i]); }
            } else T0[rng.below(g.n)] = 1;
            // downward seeding: a known solution of a larger width, trimmed to its best region
            // of width <= w, can beat every solution found directly at w
            {
                std::map<int, size_t> widest;   // width -> init solution with the largest torso
                for (size_t i = 0; i < init.size(); i++) {
                    int iw = initFit[i].first;
                    if (iw <= w || iw > w + 80) continue;
                    auto it = widest.find(iw);
                    if (it == widest.end() || initFit[i].second < initFit[it->second].second) widest[iw] = i;
                }
                TorsoLS ev(g);
                ev.oracle = oracle & 7;
                for (auto& kv : widest) {
                    const std::vector<int>& x = init[kv.second];
                    std::vector<int> h(x.begin() + initFit[kv.second].second, x.begin() + g.n), ro;
                    std::vector<char> T(g.n, 0), reg;
                    for (int v : h) T[v] = 1;
                    int k = ev.evaluate(T, w, rng, &reg, &h, &ro);
                    if (k > bestInit) {
                        fprintf(stderr, "w=%d: seeded from width %d -> %d (direct %d)\n", w, kv.first, k, bestInit);
                        bestInit = k; T0 = reg; hint = ro; best = &x;
                    }
                }
            }
            ILS ils(g, twins);
            ils.ev.oracle = oracle & 7;               // 1 min-degree, 2 sweep, 4 min-fill
            if (oracle & 8) ils.minFillPeriod = 10;   // periodic min-fill re-ordering
            if (oracle & 16) {                        // repair the nearest wider solution down to w
                size_t ri = init.size();
                for (size_t i = 0; i < init.size(); i++) {
                    if (initFit[i].first <= w || g.n - initFit[i].second <= bestInit + 20) continue;
                    if (ri == init.size() || initFit[i].first < initFit[ri].first ||
                        (initFit[i].first == initFit[ri].first && initFit[i].second < initFit[ri].second)) ri = i;
                }
                if (ri < init.size()) {
                    const std::vector<int>& x = init[ri];
                    std::vector<int> h(x.begin() + initFit[ri].second, x.begin() + g.n);
                    std::vector<char> T(g.n, 0);
                    for (int v : h) T[v] = 1;
                    ils.repairDown(w, T, h, 4 * (initFit[ri].first - w) + 40, 40, rng);
                    fprintf(stderr, "w=%d: repair from width %d -> %d (direct %d)\n", w, initFit[ri].first, ils.bestK, bestInit);
                    if (ils.bestK > bestInit) { bestInit = ils.bestK; T0 = ils.bestT; hint = ils.bestOrd; best = &x; }
                }
            }
            ils.run(w, T0, best ? &hint : nullptr, secs, rng);
            std::vector<int> x;
            if (!b.build(ils.bestSigma, w, ils.bestTop, x)) { fprintf(stderr, "build failed w=%d\n", w); continue; }
            auto f = fitness(g, el, x);
            printf("w=%d -> fitness (%d,%d)\n", w, f.first, f.second);
            fflush(stdout);
            fo << f.first << " " << f.second;
            for (int v : x) fo << " " << v;
            fo << "\n";
            fo.flush();
            if (f.first <= w) { prevX = x; prevK = g.n - f.second; }
            if (f.first <= CAP) { init.push_back(x); initFit.push_back(f); }   // seed for the next widths
        }
        return 0;
    }
    if (mode == "certify") {
        // torso certify <graph> <Tsets.txt> <out.txt> <seed>   (lines: "w v1 v2 ...")
        std::ifstream fi(argv[3]);
        std::ofstream fo(argv[4], std::ios::app);
        Rng rng(atoll(argv[5]));
        TorsoLS ev(g);
        Builder b(g);
        Elim el(g);
        std::string line;
        while (std::getline(fi, line)) {
            std::istringstream ss(line);
            int w, v;
            if (!(ss >> w)) continue;
            std::vector<char> T(g.n, 0), region;
            int raw = 0;
            while (ss >> v) { T[v] = 1; raw++; }
            int bestK = -1, bestTop = -1;
            std::vector<int> bestSigma;
            for (int rep = 0; rep < 4; rep++) {
                ev.oracle = rep == 0 ? (OR_MINDEG | OR_SWEEP | OR_MINFILL) : OR_BOTH;
                int k = ev.evaluate(T, w, rng, &region);
                if (k > bestK) { bestK = k; bestSigma = ev.sigma(); ev.bestRegion(w, bestTop); }
                if (bestK == raw) break;
            }
            std::vector<int> x;
            if (bestTop < 0 || !b.build(bestSigma, w, bestTop, x)) { printf("w=%d build failed\n", w); continue; }
            auto f = fitness(g, el, x);
            printf("w=%d |T|=%d certified=%d -> fitness (%d,%d)\n", w, raw, bestK, f.first, f.second);
            fflush(stdout);
            fo << f.first << " " << f.second;
            for (int u : x) fo << " " << u;
            fo << "\n";
        }
        return 0;
    }
    if (mode == "hubcut") {
        // torso hubcut <graph> <out.txt> <iters> <seed> <wlist> <coreK>
        std::string out = argv[3];
        long long iters = atoll(argv[4]);
        Rng rng(atoll(argv[5]));
        std::vector<int> ws = parseList(argv[6]);
        int K = atoi(argv[7]);
        std::vector<int> core = coreNumbers(g);
        HubCut hc(g, core, K);
        TorsoLS ev(g);
        ev.oracle = OR_BOTH;
        Builder b(g);
        Elim el(g);
        std::ofstream fo(out, std::ios::app);
        // parametric min-cut sweep: lambda = num/den over a geometric grid
        std::vector<std::vector<char>> seeds;
        std::vector<std::pair<int, int>> seedVal;   // (|X|, value)
        for (double lam = 0.02; lam < 60; lam *= 1.08) {
            std::vector<char> X = hc.minCut((long long)llround(lam * 1000), 1000);
            hc.inX = X; hc.resetCounts();
            int val = hc.value(), sz = 0;
            for (char c : X) sz += c;
            seeds.push_back(X);
            seedVal.push_back({sz, val});
        }
        for (size_t i = 0; i < seeds.size(); i++)
            if (i == 0 || seedVal[i] != seedVal[i - 1]) fprintf(stderr, "mincut: |X|=%d |T|=%d\n", seedVal[i].first, seedVal[i].second);
        for (int w : ws) {
            // seed 1: best hull point within budget; seed 2: smallest hull point above budget, pruned
            int bi = -1, ai = -1;
            for (size_t i = 0; i < seeds.size(); i++) {
                if (seedVal[i].first <= w + 1 && (bi < 0 || seedVal[i].second > seedVal[bi].second)) bi = (int)i;
                if (seedVal[i].first > w + 1 && (ai < 0 || seedVal[i].first < seedVal[ai].first)) ai = (int)i;
            }
            std::vector<char> start;
            int startVal = -1;
            if (bi >= 0) { start = seeds[bi]; startVal = seedVal[bi].second; }
            if (ai >= 0) {
                std::vector<char> p = hc.prune(seeds[ai], w + 1);
                int pv = hc.value();
                if (pv > startVal) { start = p; startVal = pv; }
            }
            std::vector<char> T = hc.solve(w + 1, iters, rng, startVal >= 0 ? &start : nullptr, 0.7), region;
            int raw = 0;
            for (char c : T) raw += c;
            int bestK = -1, bestTop = -1;
            std::vector<int> bestSigma;
            for (int rep = 0; rep < 5; rep++) {
                int k = ev.evaluate(T, w, rng, &region);
                if (k > bestK) { bestK = k; bestSigma = ev.sigma(); ev.bestRegion(w, bestTop); }
            }
            std::vector<int> x;
            if (bestTop < 0 || !b.build(bestSigma, w, bestTop, x)) { printf("w=%d build failed\n", w); continue; }
            auto f = fitness(g, el, x);
            printf("w=%d hubcut |T|=%d certified=%d -> fitness (%d,%d)\n", w, raw, bestK, f.first, f.second);
            fflush(stdout);
            fo << f.first << " " << f.second;
            for (int v : x) fo << " " << v;
            fo << "\n";
        }
        return 0;
    }
    fprintf(stderr, "unknown mode\n");
    return 1;
}
