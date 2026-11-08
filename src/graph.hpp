// Graph storage: adjacency lists + dense adjacency bit-matrix (n <= ~3000).
#pragma once
#define __USE_MINGW_ANSI_STDIO 1
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>

typedef uint64_t u64;

static inline int popc(u64 x) { return __builtin_popcountll(x); }
static inline int ctz(u64 x) { return __builtin_ctzll(x); }

struct Graph {
    int n = 0, m = 0, W = 0;          // W = number of 64-bit words per bitset row
    std::vector<std::vector<int>> adj;
    std::vector<u64> mat;             // n * W words, row v = neighbourhood of v

    const u64* row(int v) const { return &mat[(size_t)v * W]; }

    bool load(const std::string& path) {
        FILE* f = fopen(path.c_str(), "r");
        if (!f) return false;
        std::vector<std::pair<int, int>> e;
        int a, b;
        while (fscanf(f, "%d %d", &a, &b) == 2) e.push_back({a, b});
        fclose(f);
        n = 0;
        for (auto& p : e) n = std::max(n, std::max(p.first, p.second) + 1);
        W = (n + 63) / 64;
        adj.assign(n, {});
        mat.assign((size_t)n * W, 0);
        for (auto& p : e) {
            int u = p.first, v = p.second;
            if (u == v || (mat[(size_t)u * W + v / 64] >> (v % 64) & 1)) continue;
            mat[(size_t)u * W + v / 64] |= 1ULL << (v % 64);
            mat[(size_t)v * W + u / 64] |= 1ULL << (u % 64);
            adj[u].push_back(v);
            adj[v].push_back(u);
            m++;
        }
        return true;
    }
};

// xorshift-based RNG (fast, reproducible)
struct Rng {
    u64 s;
    explicit Rng(u64 seed) : s(seed * 0x9E3779B97F4A7C15ULL + 0x1234567ULL) { next(); }
    u64 next() { s ^= s << 7; s ^= s >> 9; return s; }
    int below(int k) { return (int)(next() % (u64)k); }
    double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};
