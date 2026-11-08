// Top-down "frontier sweep" ordering (builds the elimination order from the end).
//
// Backward view of the elimination game: let U be the vertices not yet placed (they
// form the prefix of sigma). If v lies in the component C of G[U], then
// deg(v) = |N(C)| — the boundary of its component. So we repeatedly pick, inside each
// component, the vertex that keeps the boundary of the remaining part small (the
// classic vertex-separation greedy); components are processed independently.
// Works on any adjacency bit-matrix restricted to a vertex subset (G or a torso).
#pragma once
#include "graph.hpp"

struct Sweep {
    int n, W;
    const u64* rows;   // adjacency rows (n * W)

    Sweep(int N, int Wd, const u64* R) : n(N), W(Wd), rows(R) {}
    inline const u64* row(int v) const { return rows + (size_t)v * W; }

    // Orders the vertex set `Vb` (bitset). Returns the elimination order (sigma).
    // Pick rule inside a component C with boundary B:
    //   candidates = N(B) n C (or all of C when B is empty, or rootHint first)
    //   key = 1e6 * (growth of |B|) - 1e3 * |N(v) n B| + |N(v) n C| + noise
    std::vector<int> run(const std::vector<u64>& Vb, Rng& rng, int rootHint = -1, double noise = 0.5) {
        struct Comp { std::vector<u64> C, B; };
        std::vector<u64> Ub(Vb);
        std::vector<int> picks;
        std::vector<Comp> st;
        {
            Comp c0; c0.C = Vb; c0.B.assign(W, 0);
            st.push_back(std::move(c0));
        }
        std::vector<u64> F(W), R1(W), rest(W), comp(W), front(W), nxt(W), nb(W);
        while (!st.empty()) {
            Comp c = std::move(st.back());
            st.pop_back();
            int csize = 0;
            for (int k = 0; k < W; k++) csize += popc(c.C[k]);
            if (csize == 0) continue;
            // frontier F = N(B) n C, and R1 = boundary vertices with exactly one neighbour in C
            bool haveB = false;
            std::fill(F.begin(), F.end(), 0);
            std::fill(R1.begin(), R1.end(), 0);
            for (int k = 0; k < W; k++)
                for (u64 x = c.B[k]; x; x &= x - 1) {
                    haveB = true;
                    int b = k * 64 + ctz(x);
                    const u64* rb = row(b);
                    int cnt = 0;
                    for (int j = 0; j < W; j++) { u64 y = rb[j] & c.C[j]; F[j] |= y; cnt += popc(y); }
                    if (cnt == 1) R1[b >> 6] |= 1ULL << (b & 63);
                }
            const std::vector<u64>& cand = haveB ? F : c.C;
            int bestV = -1;
            double bestKey = 1e300;
            if (rootHint >= 0 && (c.C[rootHint >> 6] >> (rootHint & 63) & 1)) bestV = rootHint;
            else
                for (int k = 0; k < W; k++)
                    for (u64 x = cand[k]; x; x &= x - 1) {
                        int v = k * 64 + ctz(x);
                        const u64* r = row(v);
                        int inside = 0, adjB = 0, retire = 0;
                        for (int j = 0; j < W; j++) {
                            inside += popc(r[j] & c.C[j]);
                            adjB += popc(r[j] & c.B[j]);
                            retire += popc(r[j] & R1[j]);
                        }
                        double key = 1e6 * ((inside > 0 ? 1 : 0) - retire) - 1e3 * adjB + inside
                                     + noise * rng.uni();
                        if (key < bestKey) { bestKey = key; bestV = v; }
                    }
            rootHint = -1;
            int v = bestV;
            picks.push_back(v);
            Ub[v >> 6] &= ~(1ULL << (v & 63));
            // split C \ {v} into components; child boundary = N(child) n (B u {v})
            rest = c.C;
            rest[v >> 6] &= ~(1ULL << (v & 63));
            std::vector<u64> Bv(c.B);
            Bv[v >> 6] |= 1ULL << (v & 63);
            for (int k = 0; k < W; k++)
                while (rest[k]) {
                    int s = k * 64 + ctz(rest[k]);
                    std::fill(comp.begin(), comp.end(), 0);
                    std::fill(front.begin(), front.end(), 0);
                    std::fill(nb.begin(), nb.end(), 0);
                    comp[s >> 6] |= 1ULL << (s & 63);
                    front[s >> 6] |= 1ULL << (s & 63);
                    bool any = true;
                    while (any) {
                        std::fill(nxt.begin(), nxt.end(), 0);
                        for (int j = 0; j < W; j++)
                            for (u64 y = front[j]; y; y &= y - 1) {
                                const u64* r = row(j * 64 + ctz(y));
                                for (int i = 0; i < W; i++) nxt[i] |= r[i];
                            }
                        any = false;
                        for (int i = 0; i < W; i++) {
                            nb[i] |= nxt[i];
                            front[i] = nxt[i] & rest[i] & ~comp[i];
                            comp[i] |= front[i];
                            if (front[i]) any = true;
                        }
                    }
                    Comp ch;
                    ch.C = comp;
                    ch.B.resize(W);
                    for (int i = 0; i < W; i++) { ch.B[i] = nb[i] & Bv[i]; rest[i] &= ~comp[i]; }
                    st.push_back(std::move(ch));
                }
        }
        std::reverse(picks.begin(), picks.end());
        return picks;
    }
};
