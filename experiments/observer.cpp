// Sample the number of other vertices connected to vertex 0.
// Rows are neighbors in an undirected range graph. In directed mode search
// backwards, using the potential sender's degree for each incoming arc.
#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

extern "C" int component_sizes(int n, int arcs, const int* start, const int* neighbor,
                               const double* p, int site_mode, std::uint64_t seed,
                               int samples, int* counts) {
    if (n<1 || n>2000000 || arcs<0 || start[0]!=0 || start[n]!=arcs || samples<1) return 1;
    for (int i=0; i<n; ++i)
        if (start[i]>start[i+1] || !(0<=p[i] && p[i]<=1)) return 2;
    for (int i=0; i<arcs; ++i)
        if (neighbor[i]<0 || neighbor[i]>=n) return 3;
    std::mt19937_64 draw(seed);
    std::vector<int> state(n), queue(n);
    for (int trial=1; trial<=samples; ++trial) {
        int stop = 1;
        queue[0] = 0;
        state[0] = trial;
        for (int j=0; j<stop; ++j) {
            const int u = queue[j];
            for (int k=start[u]; k<start[u+1]; ++k) {
                const int v = neighbor[k];
                if (state[v]==trial) continue;
                if (static_cast<double>(draw()>>11)*0x1p-53 < p[v]) {
                    state[v] = trial;
                    queue[stop++] = v;
                } else if (site_mode) {
                    // A closed site stays closed even when approached elsewhere.
                    state[v] = trial;
                }
            }
        }
        ++counts[stop-1]; // exclude the observer
    }
    return 0;
}
