// Independent row checker for [97770048,97840000]/10^8.
// Generate grid.hpp using grid.py. Run the driver to bind the graph by digest.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#include <grid.hpp>

using I = long long;
using Wide = __int128_t;
constexpr int K = 32;
constexpr int N = 4749044;
constexpr I Margin = 2370*T;       // 0.00002370 in units 1/(S T)
static_assert(S == 100000000 && T == 1000000000 && J == 1000);
static_assert(std::size(Slope) == K && std::size(Grid) == Last+1);
using Weights = std::array<std::int32_t, K>;
using Family = std::array<I, K>;
using Parent = std::array<I, Last+1>;
static_assert(sizeof(Weights) == 4*K);

struct Node {
    int n, child[5];
};

struct Counts {
    I evaluations = 0, cells = 0, switches = 0, overlaps = 0, failures = 0;
    I min_leaf = std::numeric_limits<I>::max();
    I max_intercept = 0;
    int first_failure = N;
    void add(const Counts& r) {
        evaluations += r.evaluations;
        cells += r.cells;
        switches += r.switches;
        overlaps += r.overlaps;
        failures += r.failures;
        min_leaf = std::min(min_leaf, r.min_leaf);
        max_intercept = std::max(max_intercept, r.max_intercept);
        first_failure = std::min(first_failure, r.first_failure);
    }
};

void require(bool good, const char* msg) {
    if (!good) throw std::runtime_error(msg);
}

// Upper endpoint for ST W_k(j/J) by sign-aware interval multiplication.
inline I cost(const Family& a, int k, int j) {
    const Bound& g = Grid[j];
    return a[k]*(a[k] < 0 ? g.p_lo : g.p_hi) +
           Slope[k]*(Slope[k] < 0 ? g.f_lo : g.f_hi);
}

int best(const Family& a, int j) {
    I low = cost(a, 0, j);
    int arg = 0;
    for (int k = 1; k < K; ++k) {
        I c = cost(a, k, j);
        if (c < low) { low = c; arg = k; }
    }
    return arg;
}

// Keep using a line as long as it proves both endpoints of the next cell.
// On a failed continuation, rescan both endpoints across all 32 lines.
// If necessary test that the chords of the two winners overlap.
bool family(const Family& a, int m, const Parent& bound, Counts& counts) {
    int start = First[m];
    int k = best(a, start);
    if (cost(a,k,start) > bound[start]) return false;
    counts.cells += Last-start;
    counts.evaluations += Last-start+1;
    for (int j = start+1; j <= Last; ++j) {
        if (cost(a,k,j) <= bound[j]) continue;
        ++counts.switches;
        int l = best(a, j-1);
        k = best(a, j);
        I mr = bound[j] - cost(a,k,j);
        if (mr < 0) return false;
        I ml = bound[j-1] - cost(a,l,j-1);
        if (ml < 0) return false;
        I x = cost(a,k,j-1) - bound[j-1];
        I y = cost(a,l,j) - bound[j];
        if (x <= 0 || y <= 0) continue;
        ++counts.overlaps;
        if (Wide(ml)*mr < Wide(x)*y) return false;
    }
    return true;
}

bool check(int id, const Node& row, const std::vector<Weights>& w, Counts& counts) {
    const Weights& current = w[id];
    for (int k = 0; k < K; ++k) {
        I value = current[k]+Leaf[k];
        if (value < 100) return false;
        counts.min_leaf = std::min(counts.min_leaf, value);
    }
    if (!row.n) return true;

    // Evaluate all 32 parent lines exactly at every node. All values
    // have magnitude below 7*S before multiplication by T.
    Parent limit;
    for (int j = First[row.n]; j <= Last; ++j) {
        int h = 7*S;
        for (int k = 0; k < K; ++k)
            h = std::min(h, current[k]+int(Slope[k]/J)*j);
        limit[j] = I(h)*T - Margin;
    }

    Family full, omitted;
    for (int k = 0; k < K; ++k) {
        // Sort the occurrences including multiplicities and add
        // the positive terms among the largest d-1 for a proper subset.
        int v[5] = {};
        full[k] = omitted[k] = Correction[k];
        for (int c = 0; c < row.n; ++c) {
            int a = w[row.child[c]][k];
            full[k] += a;
            int i = c;
            while (i > 0 && a > v[i-1]) { v[i] = v[i-1]; --i; }
            v[i] = a;
        }
        for (int c = 0; c+1 < row.n; ++c) omitted[k] += std::max(0,v[c]);
        counts.max_intercept = std::max({counts.max_intercept, std::abs(full[k]), omitted[k]});
    }
    if (!family(full, row.n, limit, counts)) return false;
    return row.n < 2 || family(omitted, row.n-1, limit, counts);
}

int main(int argc, char** argv) try {
    require(argc == 3, "usage: rows candidate.txt 97840000.cert");
    std::ifstream f(argv[1]);
    int n = 0;
    require((f >> n) && n == N, "wrong row count");
    std::vector<Node> graph(n);
    std::array<int,6> degrees = {};
    for (Node& r : graph) {
        require((f >> r.n) && 0 <= r.n && r.n <= 5, "bad degree");
        ++degrees[r.n];
        for (int i = 0; i < r.n; ++i) {
            int& v = r.child[i];
            require((f >> v) && 0 <= v && v < n, "bad index");
        }
    }
    f >> std::ws;
    require(f.eof() && !f.bad(), "trailing graph bytes");
    std::ifstream t(argv[2], std::ios::binary);
    std::vector<Weights> w(n);
    require(bool(t.read(reinterpret_cast<char*>(w.data()), n*sizeof(Weights))), "short table");
    require(t.peek() == EOF && t.eof() && !t.bad(), "trailing table bytes");
    I minimum = 4*S, maximum = -4*S;
    for (const auto& row : w) for (I x : row) {
        minimum = std::min(minimum, x);
        maximum = std::max(maximum, x);
    }
    require(-4*S <= minimum && maximum <= 4*S, "coefficient out of bounds");
    Counts total;
    #pragma omp parallel
    {
        Counts local;
        #pragma omp for schedule(static)
        for (int i = 0; i < n; ++i) {
            if (!check(i, graph[i], w, local)) {
                ++local.failures;
                local.first_failure = std::min(local.first_failure, i);
            }
        }
        #pragma omp critical
        total.add(local);
    }
    if (total.failures) {
        std::cerr << "FAILED " << total.failures << " rows, first " << total.first_failure << '\n';
        return 1;
    }
    std::cout << "Band [97770048,97840000] / " << S << '\n';
    std::cout << "Degree counts 0..5";
    for (auto d : degrees) std::cout << ' ' << d;
    std::cout << "\nCoefficient range [" << minimum << ',' << maximum << "] / " << S
              << "\nLargest absolute corrected intercept " << total.max_intercept << " / " << S
              << "\nMinimum leaf lower bound " << total.min_leaf << " / " << S
              << "\nEndpoint tests " << total.evaluations
              << "\nCells " << total.cells
              << "\nReselections " << total.switches
              << "\nTwo-line overlap tests " << total.overlaps
              << "\nChord slack at least " << Margin/T << " / " << S
              << "\nPASS " << n << " rows\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << "ERROR " << error.what() << '\n';
    return 1;
}
