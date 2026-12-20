// C4c. Count all directed reachable ordered pairs, including the diagonal.
// Tarjan's algorithm closes strongly connected components from sinks up.
// We keep one bit per original destination, so each SCC union automatically
// includes its correct mass. No coordinates or random numbers are generated here.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace {
struct Closure {
    int n, words, clock, num;
    std::int64_t total;
    std::vector<int> seen, low, label, stack, start, target;
    std::vector<std::uint64_t> sets;

    Closure(int n_, int arcs) :
        n(n_), words((n+63)/64), clock(0), num(0), total(0),
        seen(n), low(n), label(n), start(n+1), target(arcs), sets(n*words) {
        stack.reserve(n);
    }

    void visit(int u) {
        seen[u] = low[u] = clock++;
        stack.push_back(u);
        for (int e=start[u]; e<start[u+1]; ++e) {
            int v = target[e];
            if (seen[v]<0) {
                visit(v);
                low[u] = std::min(low[u],low[v]);
            } else if (label[v]<0) {
                low[u] = std::min(low[u],seen[v]);
            }
        }
        if (low[u] != seen[u]) return;
        int end = static_cast<int>(stack.size());
        int i = end;
        auto *out = sets.data()+num*words;
        std::fill_n(out,words,0);
        do {
            const int v = stack[--i];
            label[v] = num;
            out[v/64] |= std::uint64_t(1)<<(v%64);
        } while (stack[i]!=u);
        for (int k=i; k<end; ++k) {
            const int v = stack[k];
            for (int e=start[v]; e<start[v+1]; ++e) {
                int w = target[e];
                if (out[w/64] & (std::uint64_t(1)<<(w%64))) continue;
                // Any edge to a vertex still active would join this SCC.
                const auto *other = sets.data()+label[w]*words;
                for (int l=0; l<words; ++l) out[l] |= other[l];
            }
        }
        int mass = 0;
        for (int l=0; l<words; ++l) mass += __builtin_popcountll(out[l]);
        total += std::int64_t(mass)*(end-i);
        stack.resize(i);
        ++num;
    }

    std::int64_t solve() {
        clock = num = 0;
        total = 0;
        std::fill(seen.begin(),seen.end(),-1);
        std::fill(label.begin(),label.end(),-1);
        for (int j=0; j<n; ++j) if (seen[j]<0) visit(j);
        return total;
    }
};
} // namespace

extern "C" int reach(int n, int arcs, int rows, int cols,
                     const int* first, const int* dest, const int* degree,
                     const double* mark, const double* budget, std::int64_t* results) {
    if (n<1 || n>8192 || arcs<0 || rows<1 || cols<1 || first[0]!=0 || first[n]!=arcs)
        return 1;
    for (int i=0; i<arcs; ++i)
        if (dest[i]<0 || dest[i]>=n || mark[i]<0 || !std::isfinite(mark[i])) return 2;
    Closure c(n,arcs);
    for (int a=0; a<rows; ++a) {
        for (int b=0; b<cols; ++b) {
            int size = 0;
            for (int u=0; u<n; ++u) {
                c.start[u] = size;
                const int d = degree[a*n+u];
                if (d<0 || first[u]>first[u+1] || d>first[u+1]-first[u]) return 3;
                if (!d) continue;
                double threshold = budget[b]/d;
                for (int e=first[u]; e<first[u]+d; ++e)
                    if (mark[e]<threshold) c.target[size++] = dest[e];
            }
            c.start[n] = size;
            results[a*cols+b] = c.solve();
        }
    }
    return 0;
}
