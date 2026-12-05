// Iterated local search over the torso set T for a fixed width w.
//
// Moves work on true-twin classes (vertices with equal closed neighbourhoods are
// interchangeable, so testing one representative per class is enough):
//   improvement  : promote 1 or all S-members of a class adjacent to T (first improvement)
//   perturbation : demote a few random frontier vertices of T, re-normalise
// Every evaluated T is normalised to the best feasible region (TorsoLS::evaluate).
#pragma once
#include "torso_ls.hpp"
#include <chrono>
#include <map>

static double wallTime() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// true-twin classes: classOf[v], members[c]
struct Twins {
    std::vector<int> classOf;
    std::vector<std::vector<int>> members;
    explicit Twins(const Graph& g) {
        std::map<std::vector<u64>, int> id;
        classOf.resize(g.n);
        for (int v = 0; v < g.n; v++) {
            std::vector<u64> key(g.row(v), g.row(v) + g.W);
            key[v >> 6] |= 1ULL << (v & 63);
            auto it = id.find(key);
            if (it == id.end()) { int c = (int)members.size(); id[key] = c; members.push_back({}); it = id.find(key); }
            classOf[v] = it->second;
            members[it->second].push_back(v);
        }
    }
};

struct ILS {
    const Graph& g;
    const Twins& tw;
    TorsoLS ev;
    int n;
    int bestK = 0, bestTop = -1;
    std::vector<int> bestSigma, bestOrd;
    std::vector<char> bestT;

    double compoundProb = 0.3;   // probability of trying the compound moves per candidate
    int lowDeg = 0;              // "periphery" degree threshold for chunk moves
    int chunkCap = 400;
    int minFillPeriod = 0;       // >0: every this many stuck rounds, try a min-fill re-order

    ILS(const Graph& G, const Twins& T) : g(G), tw(T), ev(G), n(G.n) {
        std::vector<int> d(n);
        for (int v = 0; v < n; v++) d[v] = (int)g.adj[v].size();
        std::nth_element(d.begin(), d.begin() + n / 2, d.end());
        lowDeg = 2 * d[n / 2] + 2;
    }

    // cand |= (S-vertices reachable from v0 through low-degree S-vertices) + their S-neighbours
    bool chunk(int v0, const std::vector<char>& T, std::vector<char>& cand) {
        if ((int)g.adj[v0].size() > lowDeg) return false;
        std::vector<int> q = {v0};
        std::vector<char> seen(n, 0);
        seen[v0] = 1;
        for (size_t h = 0; h < q.size() && (int)q.size() < chunkCap; h++)
            for (int u : g.adj[q[h]])
                if (!T[u] && !seen[u] && (int)g.adj[u].size() <= lowDeg) { seen[u] = 1; q.push_back(u); }
        for (int v : q) {
            cand[v] = 1;
            for (int u : g.adj[v]) cand[u] = 1;
        }
        return true;
    }

    // evaluates T (using `hint` if given); region/regionOrd receive the feasible result
    int evalAndKeep(const std::vector<char>& T, int w, Rng& rng, std::vector<char>& region,
                    const std::vector<int>* hint, std::vector<int>& regionOrd) {
        int k = ev.evaluate(T, w, rng, &region, hint, &regionOrd);
        if (k > bestK) {
            bestK = k;
            bestT = region;
            bestOrd = regionOrd;
            bestSigma = ev.sigma();
            ev.bestRegion(w, bestTop);
        }
        return k;
    }

    // Repair a torso of a larger width down to width w: repeatedly drop the T-vertex (one per
    // twin class, `sample` random candidates on the S-frontier) whose removal leaves the largest
    // feasible region. Keeps the structure of the wider solution, which plain trimming loses.
    void repairDown(int w, std::vector<char> T, std::vector<int> ord, int maxSteps, int sample, Rng& rng) {
        std::vector<char> region, cand;
        std::vector<int> ro;
        for (int step = 0; step < maxSteps; step++) {
            int size = 0;
            for (char c : T) size += c;
            std::vector<int> fr;
            std::vector<char> seen(tw.members.size(), 0);
            for (int v = 0; v < n; v++) if (T[v] && !seen[tw.classOf[v]])
                for (int u : g.adj[v]) if (!T[u]) { fr.push_back(v); seen[tw.classOf[v]] = 1; break; }
            for (int i = (int)fr.size() - 1; i > 0; i--) std::swap(fr[i], fr[rng.below(i + 1)]);
            if ((int)fr.size() > sample) fr.resize(sample);
            // key: largest feasible region, ties broken by the smallest total excess degree
            // (sum of deg - w over the ordering), which still moves when the region is stuck
            int bestK = -1, bestV = -1;
            long long bestEx = 0;
            for (int v : fr) {
                cand = T; cand[v] = 0;
                std::vector<int> h(ord);
                h.erase(std::remove(h.begin(), h.end(), v), h.end());
                int k = evalAndKeep(cand, w, rng, region, &h, ro);
                long long ex = 0;
                for (int u : ev.order) ex += std::max(0, ev.deg[u] - w);
                if (k > bestK || (k == bestK && ex < bestEx)) { bestK = k; bestV = v; bestEx = ex; }
            }
            if (bestV < 0) break;
            if (bestK >= size - 1) break;            // T minus one vertex is (almost) feasible: done
            T[bestV] = 0;
            ord.erase(std::remove(ord.begin(), ord.end(), bestV), ord.end());
        }
    }

    void run(int w, std::vector<char> T, const std::vector<int>* hint0, double seconds, Rng& rng,
             int verbose = 1) {
        double t0 = wallTime();
        std::vector<char> region, cand;
        std::vector<int> ordT, ord2;
        int k = evalAndKeep(T, w, rng, region, hint0, ordT);
        T = region;
        long long it = 0;
        int sinceBest = 0, lastBest = bestK;
        int C = (int)tw.members.size();
        std::vector<int> sCount(C);
        while (wallTime() - t0 < seconds) {
            it++;
            // classes with members in S and adjacent to T
            std::fill(sCount.begin(), sCount.end(), 0);
            for (int v = 0; v < n; v++) if (!T[v]) sCount[tw.classOf[v]]++;
            std::vector<int> fr;
            for (int c = 0; c < C; c++) if (sCount[c] > 0) {
                int rep = tw.members[c][0];
                bool adj = false;
                for (int u : g.adj[rep]) if (T[u]) { adj = true; break; }
                if (!adj) for (int u : tw.members[c]) if (T[u]) { adj = true; break; }
                if (adj) fr.push_back(c);
            }
            for (int i = (int)fr.size() - 1; i > 0; i--) std::swap(fr[i], fr[rng.below(i + 1)]);
            bool improved = false;
            for (int c : fr) {
                // 0: promote one member   1: all S-members of the class
                // 2: the vertex + its S-neighbours   3: its low-degree S-chunk + attachments
                for (int mode = 0; mode < 4 && !improved; mode++) {
                    if (mode == 1 && sCount[c] < 2) continue;
                    if (mode >= 2 && rng.uni() > compoundProb) continue;
                    cand = T;
                    int v0 = -1;
                    for (int v : tw.members[c]) if (!T[v]) { v0 = v; break; }
                    if (mode <= 1) {
                        for (int v : tw.members[c]) if (!cand[v]) { cand[v] = 1; if (mode == 0) break; }
                    } else if (mode == 2) {
                        cand[v0] = 1;
                        for (int u : g.adj[v0]) cand[u] = 1;
                    } else {
                        if (!chunk(v0, T, cand)) continue;
                    }
                    int k2 = evalAndKeep(cand, w, rng, region, &ordT, ord2);
                    if (k2 > k) { k = k2; T = region; ordT = ord2; improved = true; }
                }
                if (improved || wallTime() - t0 > seconds) break;
            }
            if (bestK > lastBest) { lastBest = bestK; sinceBest = 0; }
            if (improved) continue;
            sinceBest++;
            if (minFillPeriod > 0 && sinceBest % minFillPeriod == 1) {
                // re-order the best torso with min-fill: a better order may certify a larger region
                std::vector<char> grown = bestT;
                for (int v = 0; v < n; v++) if (!grown[v])
                    for (int u : g.adj[v]) if (bestT[u] && rng.uni() < 0.5) { grown[v] = 1; break; }
                int saved = ev.oracle;
                ev.oracle |= OR_MINFILL;
                std::vector<int> bo = bestOrd;
                int k2 = evalAndKeep(grown, w, rng, region, &bo, ord2);
                ev.oracle = saved;
                if (k2 > k) { k = k2; T = region; ordT = ord2; continue; }
            }
            if (sinceBest % 5 == 0) { T = bestT; ordT = bestOrd; }
            // perturbation: demote a few frontier classes of T, promote one S class
            std::vector<int> tf;
            for (int v = 0; v < n; v++) if (T[v])
                for (int u : g.adj[v]) if (!T[u]) { tf.push_back(v); break; }
            int kick = 1 + rng.below(std::max(1, std::min(8, (int)tf.size() / 4 + 1)));
            cand = T;
            for (int j = 0; j < kick && !tf.empty(); j++) {
                int v = tf[rng.below((int)tf.size())];
                if (rng.below(2)) { for (int u : tw.members[tw.classOf[v]]) cand[u] = 0; }
                else cand[v] = 0;
            }
            if (!fr.empty()) { int c = fr[rng.below((int)fr.size())]; for (int u : tw.members[c]) cand[u] = 1; }
            k = evalAndKeep(cand, w, rng, region, &ordT, ord2);
            T = region;
            ordT = ord2;
            if (verbose > 1) fprintf(stderr, "  w=%d it=%lld k=%d best=%d\n", w, it, k, bestK);
        }
        if (verbose)
            fprintf(stderr, "w=%d: best k=%d (t=%d) evals=%lld iters=%lld %.1fs\n",
                    w, bestK, n - bestK, ev.evals, it, wallTime() - t0);
    }
};
