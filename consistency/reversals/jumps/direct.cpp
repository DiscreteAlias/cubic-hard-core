// Standalone check on a graph and heights. All calculations use integers.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using I = int64_t;
using Wide = __int128_t;
constexpr I U = 100000000, W = 1000000000000LL;
constexpr int N = 29255, J = 1388, K = 36;
using Lines = array<I,K>;
using Mesh = array<I,J+1>;
struct Row { int l; vector<int> child; };

I up(Wide x, I y) { return (x+y-1)/y; }
struct Data { I p, lo, hi; };

// At s = j/400 enclose p = 1/(1+exp(s)) and t = -log(1-p).
Data enclose(int j) {
    I a = W, b = W, lo = W, hi = W;
    for (int k = 1; k <= 34; ++k) {
        a = a*j/(400*k);
        b = up(b*j,400*k);
        lo += a;
        hi += b;
    }
    hi += b; // Remaining ratios below 1/2.
    I p = Wide(W)*W/(W+hi), q = up(Wide(W)*W,W+lo);
    assert(0 < p && p <= q && q <= W/2);
    a = b = W;
    lo = hi = 0;
    for (int k = 1; k <= 40; ++k) {
        a = Wide(a)*p/W;
        b = up(Wide(b)*q,W);
        lo += a/k;
        hi += up(b,k);
    }
    hi += b; // Remaining logarithm series at most q^40 in real units.
    assert(0 < lo && lo <= hi && hi < W);
    return {up(q,W/U), lo/(W/U), up(hi,W/U)};
}

int main(int argc, char** argv) {
    const bool tight = argc == 4 && string(argv[3]) == "--tight";
    const bool turns = argc == 4 && string(argv[3]) == "--turns";
    const bool drop = turns || (argc == 4 && string(argv[3]) == "--drop");
    assert(argc == 3 || tight || drop);
    const I inverse = drop ? 100 : 10;
    const I q = turns ? 999400 : drop ? 998400 : tight ? 996994 : 997000, reserve = tight ? 320 : 625;
    ifstream graph(argv[1]), heights(argv[2]);
    int n;
    assert(graph >> n && n == N);
    vector<Row> rows(n);
    for (auto& r : rows) {
        int d;
        assert(graph >> r.l >> d && 0 <= r.l && r.l < 5 && 0 <= d && d <= 5);
        r.child.resize(d);
        for (int& v : r.child) assert(graph >> v && 0 <= v && v < n);
    }
    vector<Lines> h(2*n);
    for (auto& r : h) for (auto& a : r)
        assert(heights >> a && (tight ? -U/10 : -2*U) <= a && a <= 2*U);
    string tail;
    assert(!(graph >> tail) && !(heights >> tail));
    array<Data,J+1> grid;
    for (int j = 0; j <= J; ++j) grid[j] = enclose(j);
    assert(grid[0].hi < 69400000); // 5 log(2) < 3.47

    I masks = 0, low = 0, high = 0, minParent = 100*U;
    for (int s = 0; s < n; ++s) {
        const auto& r = rows[s];
        int legal = 0;
        for (int v : r.child) {
            int bit = 1 << rows[v].l;
            assert(!(legal & bit));
            legal |= bit;
        }
        const bool high3 = !(r.l == 1 && (legal & 1)) && !(r.l == 3 && (legal & 8));

        // At every endpoint bound both parent envelopes using all 36 lines.
        // cap[f][j] is the allowed child sum in units of U before the penalty.
        Mesh cap[2];
        for (int f : {0,1}) for (int j = 0; j <= J; ++j) {
            auto [p,lo,hi] = grid[j];
            I parent = 100*U;
            for (int k = 0; k < K; ++k)
                parent = min(parent,8*h[2*s+f][k] + (k-9)*(k >= 9 ? lo : hi));
            minParent = min(minParent,parent);
            I room = (q/2)*25*parent - reserve*U;
            assert(room > 0);
            cap[f][j] = room/p;
        }
        Mesh allowed[2];
        for (int j = 0; j <= J; ++j) for (int flag : {0,1})
            allowed[flag][j] = min(cap[0][j], (flag ? inverse : 1)*cap[1][j]);

        // Test every subset. Find ANY one child slope meeting both endpoint
        // constraints for both incoming bits. Reuse the last witness if valid.
        for (int y = 1; y < 32; ++y) if ((y & legal) == y) {
            int d = __builtin_popcount(y);
            bool L = d == 4 && r.l != 0;
            bool H = d <= 2 || (d == 3 && high3) || (d == 4 && r.l == 0);
            if (drop) H = H && d < 4;
            if (turns) H = H && r.l != 0;
            ++masks; low += L; high += H;
            Lines sum{};
            for (int v : r.child) if (y & (1 << rows[v].l))
                for (int k = 0; k < K; ++k) sum[k] += h[2*v+L][k];
            const Mesh& bound = allowed[H];
            int k = K-1;
            for (int j = 0; j < J; ++j) {
                for (int attempt = 0;; ++attempt) {
                    if (attempt == K) {
                        cerr << "No witness at row " << s << " mask " << y << " cell " << j << endl;
                        return 1;
                    }
                    I slope = (k-9)*31250LL, here = sum[k] + j*slope;
                    if (here <= bound[j] && here + slope <= bound[j+1]) break;
                    k = k ? k-1 : K-1;
                }
            }
        }
    }
    assert(masks == 506922);
    cout << "Masks " << masks << " low " << low << " high " << high << '\n'
         << "Mask cells " << J*masks << " bit cases " << 2*J*masks << '\n'
         << "Parent lower bound " << minParent << "/" << 8*U << "  Q=" << (turns ? "9994/10000" : drop ? "9984/10000" : tight ? "996994/1000000" : "997/1000") << " PASS\n";
}
