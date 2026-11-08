// Torso evaluation for a fixed width w.
//
// State: the torso set T (S = V \ T is eliminated first, in any order).
// torso(T) = G[T] + clique(N(C)) for each connected component C of G[S].
// T is feasible for width w iff tw(torso(T)) <= w. We order the torso with a
// heuristic (min-degree and/or frontier sweep); if its width exceeds w we keep the
// best feasible region of its elimination tree (Q u N+(top(Q)), see elim.hpp), so
// every evaluation returns a feasible T' subset of T together with its ordering.
#pragma once
#include "elim.hpp"
#include "sweep.hpp"

enum Oracle { OR_MINDEG = 1, OR_SWEEP = 2, OR_BOTH = 3, OR_MINFILL = 4 };

struct TorsoLS {
    const Graph& g;
    int n, W;
    std::vector<u64> trow0, trow, nbRec, aliveB, tmp, Sb, Tb, comp, front, nxt;
    std::vector<int> deg, par, order, csz, prio, pos, cur;
    std::vector<char> inT, done;
    long long evals = 0;
    int oracle = OR_MINDEG;

    explicit TorsoLS(const Graph& G) : g(G), n(G.n), W(G.W) {
        trow0.resize((size_t)n * W); trow.resize((size_t)n * W); nbRec.resize((size_t)n * W);
        aliveB.resize(W); tmp.resize(W); Sb.resize(W); Tb.resize(W);
        comp.resize(W); front.resize(W); nxt.resize(W);
        deg.resize(n); par.resize(n); csz.resize(n); prio.resize(n); pos.resize(n); cur.resize(n);
        inT.resize(n); done.resize(n);
    }

    // Build torso rows (trow0) for T (given by inT). Returns max boundary of an S component.
    int buildTorso() {
        std::fill(Sb.begin(), Sb.end(), 0);
        std::fill(Tb.begin(), Tb.end(), 0);
        for (int v = 0; v < n; v++) {
            if (inT[v]) Tb[v >> 6] |= 1ULL << (v & 63);
            else Sb[v >> 6] |= 1ULL << (v & 63);
        }
        for (int v = 0; v < n; v++) {
            u64* r = &trow0[(size_t)v * W];
            if (!inT[v]) { std::fill(r, r + W, 0); continue; }
            const u64* gr = g.row(v);
            for (int k = 0; k < W; k++) r[k] = gr[k] & Tb[k];
        }
        std::vector<u64> rest(Sb);
        int maxB = 0;
        for (int k = 0; k < W; k++)
            while (rest[k]) {
                int s = k * 64 + ctz(rest[k]);
                std::fill(comp.begin(), comp.end(), 0);
                std::fill(front.begin(), front.end(), 0);
                std::fill(tmp.begin(), tmp.end(), 0);       // boundary N(C) in T
                comp[s >> 6] |= 1ULL << (s & 63);
                front[s >> 6] |= 1ULL << (s & 63);
                bool any = true;
                while (any) {
                    std::fill(nxt.begin(), nxt.end(), 0);
                    for (int j = 0; j < W; j++)
                        for (u64 x = front[j]; x; x &= x - 1) {
                            const u64* gr = g.row(j * 64 + ctz(x));
                            for (int i = 0; i < W; i++) nxt[i] |= gr[i];
                        }
                    any = false;
                    for (int i = 0; i < W; i++) {
                        tmp[i] |= nxt[i] & Tb[i];
                        front[i] = nxt[i] & Sb[i] & ~comp[i];
                        comp[i] |= front[i];
                        if (front[i]) any = true;
                    }
                }
                for (int i = 0; i < W; i++) rest[i] &= ~comp[i];
                int b = 0;
                for (int i = 0; i < W; i++) b += popc(tmp[i]);
                maxB = std::max(maxB, b);
                for (int j = 0; j < W; j++)
                    for (u64 x = tmp[j]; x; x &= x - 1) {
                        int u = j * 64 + ctz(x);
                        u64* r = &trow0[(size_t)u * W];
                        for (int i = 0; i < W; i++) r[i] |= tmp[i];
                        r[u >> 6] &= ~(1ULL << (u & 63));
                    }
            }
        return maxB;
    }

    // eliminate vertex v in the working torso trow; records deg/nbRec
    inline void elimVertex(int v, int it) {
        done[v] = 1;
        pos[v] = it;
        aliveB[v >> 6] &= ~(1ULL << (v & 63));
        u64* rv = &trow[(size_t)v * W];
        u64* nr = &nbRec[(size_t)v * W];
        int d = 0;
        for (int k = 0; k < W; k++) { nr[k] = rv[k] & aliveB[k]; d += popc(nr[k]); }
        deg[v] = d;
        for (int k = 0; k < W; k++)
            for (u64 x = nr[k]; x; x &= x - 1) {
                int u = k * 64 + ctz(x);
                u64* ru = &trow[(size_t)u * W];
                for (int j = 0; j < W; j++) ru[j] = (ru[j] | nr[j]) & aliveB[j];
                ru[u >> 6] &= ~(1ULL << (u & 63));
                int du = 0;
                for (int j = 0; j < W; j++) du += popc(ru[j]);
                cur[u] = du;
            }
    }

    void startElim() {
        std::copy(trow0.begin(), trow0.end(), trow.begin());
        std::fill(aliveB.begin(), aliveB.end(), 0);
        for (int v = 0; v < n; v++) {
            done[v] = 0;
            if (inT[v]) {
                aliveB[v >> 6] |= 1ULL << (v & 63);
                const u64* r = &trow[(size_t)v * W];
                int d = 0;
                for (int k = 0; k < W; k++) d += popc(r[k]);
                cur[v] = d;
            }
        }
        order.clear();
    }

    void computeParents() {
        for (int v : order) {
            const u64* nr = &nbRec[(size_t)v * W];
            int best = -1, bp = 1 << 30;
            for (int k = 0; k < W; k++)
                for (u64 x = nr[k]; x; x &= x - 1) {
                    int u = k * 64 + ctz(x);
                    if (pos[u] < bp) { bp = pos[u]; best = u; }
                }
            par[v] = best;
        }
    }

    // greedy min-degree on the torso (ties by prio)
    void minDegreeOrder() {
        startElim();
        int cntT = 0;
        for (int v = 0; v < n; v++) cntT += inT[v];
        for (int it = 0; it < cntT; it++) {
            int bv = -1, bd = 1 << 30, bp = 0;
            for (int v = 0; v < n; v++) if (inT[v] && !done[v]) {
                if (cur[v] < bd || (cur[v] == bd && prio[v] < bp)) { bd = cur[v]; bv = v; bp = prio[v]; }
            }
            order.push_back(bv);
            elimVertex(bv, it);
        }
        computeParents();
    }

    // number of missing edges inside the current neighbourhood of x (working rows)
    int fillOf(int x, std::vector<u64>& nb) {
        const u64* r = &trow[(size_t)x * W];
        int d = 0;
        for (int k = 0; k < W; k++) { nb[k] = r[k] & aliveB[k]; d += popc(nb[k]); }
        long long s = 0;
        for (int k = 0; k < W; k++)
            for (u64 y = nb[k]; y; y &= y - 1) {
                const u64* ru = &trow[(size_t)(k * 64 + ctz(y)) * W];
                int c = 0;
                for (int j = 0; j < W; j++) c += popc(nb[j] & ru[j]);
                s += d - 1 - c;
            }
        return (int)(s / 2);
    }

    // greedy min-fill on the torso (ties: degree, then prio); exact fill updates on N(v) u N(N(v))
    void minFillOrder() {
        startElim();
        std::vector<u64> nb(W), aff(W);
        std::vector<int> fill(n, 0);
        int cntT = 0;
        for (int v = 0; v < n; v++) if (inT[v]) { fill[v] = fillOf(v, nb); cntT++; }
        for (int it = 0; it < cntT; it++) {
            int bv = -1;
            long long bk = (long long)4e18;
            for (int v = 0; v < n; v++) if (inT[v] && !done[v]) {
                long long key = ((long long)fill[v] << 40) | ((long long)cur[v] << 28) | (prio[v] & 0xfffffff);
                if (key < bk) { bk = key; bv = v; }
            }
            // affected set = N(bv) u N(N(bv)) among alive vertices (computed before elimination)
            std::fill(aff.begin(), aff.end(), 0);
            const u64* rv = &trow[(size_t)bv * W];
            for (int k = 0; k < W; k++)
                for (u64 y = rv[k] & aliveB[k]; y; y &= y - 1) {
                    int u = k * 64 + ctz(y);
                    aff[u >> 6] |= 1ULL << (u & 63);
                    const u64* ru = &trow[(size_t)u * W];
                    for (int j = 0; j < W; j++) aff[j] |= ru[j];
                }
            order.push_back(bv);
            elimVertex(bv, it);
            for (int k = 0; k < W; k++)
                for (u64 y = aff[k] & aliveB[k]; y; y &= y - 1) {
                    int u = k * 64 + ctz(y);
                    fill[u] = fillOf(u, nb);
                }
        }
        computeParents();
    }

    // eliminate the torso in a given order
    void fixedOrder(const std::vector<int>& ord) {
        startElim();
        for (int i = 0; i < (int)ord.size(); i++) { order.push_back(ord[i]); elimVertex(ord[i], i); }
        computeParents();
    }

    // Best region for width w in the torso elimination forest: returns size, sets top.
    int bestRegion(int w, int& top) {
        for (int v : order) csz[v] = 0;
        int best = 0; top = -1;
        for (int v : order) {               // children before parents
            if (deg[v] > w) continue;
            csz[v] += 1;
            int p = par[v];
            if (p >= 0 && deg[p] <= w) csz[p] += csz[v];
            else {
                int val = csz[v] + deg[v];
                if (val > best) { best = val; top = v; }
            }
        }
        return best;
    }

    void regionSet(int w, int top, std::vector<char>& outT) {
        outT.assign(n, 0);
        std::vector<std::vector<int>> ch(n);
        for (int v : order) if (par[v] >= 0) ch[par[v]].push_back(v);
        std::vector<int> st = {top};
        outT[top] = 1;
        while (!st.empty()) {
            int v = st.back(); st.pop_back();
            for (int c : ch[v]) if (deg[c] <= w && !outT[c]) { outT[c] = 1; st.push_back(c); }
        }
        const u64* nr = &nbRec[(size_t)top * W];
        for (int k = 0; k < W; k++)
            for (u64 x = nr[k]; x; x &= x - 1) outT[k * 64 + ctz(x)] = 1;
    }

    // Evaluate a T set with the configured oracle(s) and, if given, a hint order (a
    // certified order of a nearby T; vertices new in T are tried at the front and at
    // the back of it). Leaves the winning ordering in `order`/deg/par; if `regionOrd`
    // is given it receives the winning order restricted to the returned region, which
    // is itself a certified order for that region (see Builder in elim.hpp).
    int evaluate(const std::vector<char>& T, int w, Rng& rng, std::vector<char>* region = nullptr,
                 const std::vector<int>* hint = nullptr, std::vector<int>* regionOrd = nullptr) {
        evals++;
        inT = T;
        for (int v = 0; v < n; v++) prio[v] = (int)(rng.next() & 0x7fffffff);
        buildTorso();
        int bestK = -1, top = -1;
        std::vector<int> bestOrd;
        auto tryOrder = [&](const std::vector<int>& ord) {
            fixedOrder(ord);
            int t2, k2 = bestRegion(w, t2);
            if (k2 > bestK) { bestK = k2; top = t2; bestOrd = ord; }
        };
        if (hint) {
            std::vector<char> inH(n, 0);
            std::vector<int> fresh, kept;
            for (int v : *hint) if (inT[v]) { inH[v] = 1; kept.push_back(v); }
            for (int v = 0; v < n; v++) if (inT[v] && !inH[v]) fresh.push_back(v);
            std::vector<int> a(fresh);
            a.insert(a.end(), kept.begin(), kept.end());
            tryOrder(a);
            if (!fresh.empty()) {
                std::vector<int> b(kept);
                b.insert(b.end(), fresh.begin(), fresh.end());
                tryOrder(b);
                // each new vertex just before its first torso neighbour in the hint
                std::vector<double> key(n, 1e18);
                for (int i = 0; i < (int)kept.size(); i++) key[kept[i]] = i;
                for (int f : fresh) {
                    const u64* r = &trow0[(size_t)f * W];
                    double mk = (double)kept.size();
                    for (int k = 0; k < W; k++)
                        for (u64 y = r[k]; y; y &= y - 1) {
                            int u = k * 64 + ctz(y);
                            if (inH[u] && key[u] < mk) mk = key[u];
                        }
                    key[f] = mk - 0.5;
                }
                std::vector<int> c(kept);
                c.insert(c.end(), fresh.begin(), fresh.end());
                std::stable_sort(c.begin(), c.end(), [&](int x, int y) { return key[x] < key[y]; });
                tryOrder(c);
            }
        }
        if (oracle & OR_MINFILL) {
            minFillOrder();
            int t2, k2 = bestRegion(w, t2);
            if (k2 > bestK) { bestK = k2; top = t2; bestOrd = order; }
        }
        if (oracle & OR_SWEEP) {
            Sweep sw(n, W, trow0.data());
            tryOrder(sw.run(Tb, rng));
        }
        if (oracle & OR_MINDEG) {
            minDegreeOrder();
            int t2, k2 = bestRegion(w, t2);
            if (k2 > bestK) { bestK = k2; top = t2; bestOrd = order; }
        }
        if (bestOrd != order) fixedOrder(bestOrd);
        if (region && top >= 0) regionSet(w, top, *region);
        if (regionOrd && region && top >= 0) {
            regionOrd->clear();
            for (int v : order) if ((*region)[v]) regionOrd->push_back(v);
        }
        return bestK;
    }

    // sigma = (S in arbitrary order, then torso elimination order) for the last evaluation
    std::vector<int> sigma() const {
        std::vector<int> s;
        for (int v = 0; v < n; v++) if (!inT[v]) s.push_back(v);
        s.insert(s.end(), order.begin(), order.end());
        return s;
    }
};
