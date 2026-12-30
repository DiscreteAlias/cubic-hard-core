// Independent memory-ten construction and passage inequality audit.
#ifdef NDEBUG
#error Run with assertions enabled.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;

using Point = array<int, 3>;
constexpr Point jump[] = {{1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}};
// Entries are symbols, not direction numbers.
constexpr int order[][5] = {{0,4,2,3,1}, {0,2,4,3,1}, {2,0,4,3,1},
                            {0,3,2,4,1}, {0,3,4,2,1}};

struct Missing {
    Point site[80]; // At most 6 sites per step, at most 12 steps.
    int size = 0;
    bool contains(Point x) const {
        for (int i = 0; i < size; ++i) if (site[i] == x) return true;
        return false;
    }
    void remove(int last, int exit) {
        site[size++] = {0,0,0};
        site[size++] = {-1,0,0};
        for (int j : order[last]) {
            if (j == exit) break;
            site[size++] = jump[j];
        }
    }
    // Translate into the child's frame. Forget unreachable holes immediately.
    void move_to(Missing& dest, int last, int j, int radius) const {
        const Point v = jump[j];
        const int sign = ((32262998 >> (5*last+j)) & 1) ? -1 : 1;
        for (int k = 0; k < size; ++k) {
            auto [x,y,z] = site[k];
            x -= v[0]; y -= v[1]; z -= v[2];
            if (abs(x) + abs(y) + abs(z) > radius) continue;
            if (j == 0) dest.site[dest.size++] = {x,y,z};
            else dest.site[dest.size++] = {v[1]*y + v[2]*z, x, sign*(v[1] ? z : y)};
        }
    }
};

struct Node {
    int last;
    int edge[5] = {};
    int legal = 0;
    bool reset = false;
};
vector<Node> graph{{-1}};
int path[13];
long long forbidden = 0;

void reject(int n) {
    int s = 0;
    for (int k = 0; k < n-1; ++k) {
        int a = path[k];
        if (!graph[s].edge[a]) {
            graph[s].edge[a] = int(graph.size());
            graph.push_back({a});
        }
        s = graph[s].edge[a];
        assert(s > 0);
    }
    int& stop = graph[s].edge[path[n-1]];
    assert(stop == 0);
    stop = -1;
    ++forbidden;
}

void search_words(int n, int left, const Missing& target, Missing& later, bool extra) {
    int last = path[n-1];
    for (int j = 0; j < 5; ++j) {
        if (later.contains(jump[j])) continue;
        path[n] = j;
        if (target.contains(jump[j])) {
            if (!extra || left == 1) reject(n+1);
            continue;
        }
        if (left == 1) continue;
        Missing next, other;
        target.move_to(next,last,j,left-1);
        if (next.size == 0) continue;
        int saved = later.size;
        later.remove(last,j);
        later.move_to(other,last,j,left-1);
        later.size = saved;
        search_words(n+1,left-1,next,other,extra);
    }
}

void construct() {
    graph.reserve(1600000);
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) {
        path[0] = i;
        path[1] = j;
        Missing first, target, later;
        first.remove(i,j);
        first.move_to(target,i,j,10);
        search_words(2,10,target,later,false);
    }
    // A last exit leaves the prior center and five of its neighbors absent.
    Missing other, gone;
    gone.site[gone.size++] = {-1,0,0};
    for (auto v : jump) gone.site[gone.size++] = {-1-v[0],v[1],v[2]};
    path[0] = 1;
    search_words(1,12,gone,other,true);
    cout << "Forbidden words " << forbidden << "  labels " << graph.size()-1 << endl;
    assert(forbidden == 815248 && graph.size() == 1507393);

    // Breadth-first completion by the longest prefix that is a proper suffix.
    vector<int> suffix(graph.size(),0);
    vector<int> fifo;
    for (int j : graph[0].edge) { assert(j > 0); fifo.push_back(j); }
    for (size_t pos = 0; pos < fifo.size(); ++pos) {
        int s = fifo[pos];
        for (int j = 0; j < 5; ++j) {
            int& child = graph[s].edge[j];
            int alt = graph[suffix[s]].edge[j];
            if (child > 0) {
                assert(alt > 0);
                suffix[child] = alt;
                fifo.push_back(child);
            } else if (!child) child = alt;
            if (child > 0) {
                assert(graph[child].last == j);
                graph[s].legal |= 1 << j;
            }
        }
    }
    assert(fifo.size()+1 == graph.size());
    int full = 0, reset = 0;
    for (int s : fifo) {
        if (graph[s].legal != 31) continue;
        bool yes = true;
        for (int t : graph[s].edge) if (graph[t].legal != 31) yes = false;
        if (yes) {
            ++full;
            if (graph[s].last == 0) {
                graph[s].reset = true;
                ++reset;
            }
        }
    }
    cout << "Two legal levels " << full << "  eligible for resets " << reset << endl;
    assert(full == 30666 && reset == 30662);
}

using U = uint64_t;
using Pair = array<U,2>; // waiting, armed
constexpr U cap[] = {0,1715730,2117852,2299808,2403682,2470880};
constexpr U tight = 2332000, penalty = 10000, scale = 10000000;
constexpr U limit = 1000000000000ULL;

enum Kind {high, low, middle};
struct Candidate { Kind kind; int mask; U factor; };
vector<Candidate> candidates[5][32];

void propose(vector<Pair>& w) {
    // Only maximal sets within each type are needed for the iteration.
    // The verification below rechecks every set and both cases of (1,5).
    for (int l = 0; l < 5; ++l) for (int m = 1; m < 32; ++m) {
        int special = l == 1 ? 1 : l == 3 ? 8 : 0;
        auto& list = candidates[l][m];
        for (int y = 31; y; --y) if ((m & y) == y) {
            int d = __builtin_popcount(y);
            auto add = [&](Kind kind, U c) {
                for (auto r : list) if (kind == r.kind && (r.mask & y) == y && r.factor >= c) return;
                list.push_back({kind,y,c});
            };
            if (d == 5 && (l == 1 || l == 2)) add(middle,l == 1 ? tight : cap[5]);
            if (d == 5 && l == 2) continue;
            bool arm = d == 5 || (d == 4 && l != 0) || (d == 3 && (y & special));
            add(arm ? low : high,cap[d]);
        }
    }
    vector<Pair> next(w.size());
    for (int it = 0; it < 38; ++it) {
        for (size_t s = 1; s < graph.size(); ++s) {
            const auto& node = graph[s];
            Pair child[5]{};
            for (int i = 0; i < 5; ++i) if (node.edge[i] > 0) child[i] = w[node.edge[i]];
            if (node.reset) for (int i : {1,2}) child[i][1] = child[i][0];
            U wait = 0, armed = 0;
            for (auto r : candidates[node.last][node.legal]) {
                U a = 0, b = 0;
                for (int y = r.mask; y; y &= y-1) {
                    auto v = child[__builtin_ctz(y)];
                    a += v[0]; b += v[1];
                }
                a *= r.factor; b *= r.factor;
                wait = max(wait, r.kind == low ? b : a);
                armed = max(armed, r.kind == high ? a / penalty : b);
            }
            next[s] = {1 + wait/scale, 1 + armed/scale};
            assert(next[s][0] <= limit && next[s][1] <= limit);
        }
        next.swap(w);
    }
}

void verify(const vector<Pair>& w) {
    U worst = 0, rows = 0, cases = 0, smallest = limit, largest = 0;
    for (size_t s = 1; s < graph.size(); ++s) {
        for (U v : w[s]) {
            assert(0 < v && v <= limit);
            smallest = min(smallest,v);
            largest = max(largest,v);
        }
        const auto& node = graph[s];
        int l = node.last;
        for (int y = 1; y < 32; ++y) {
            if (y & ~node.legal) continue;
            ++rows;
            int d = __builtin_popcount(y);
            bool hi = d <= 2 || (d == 4 && l == 0)
                       || (d == 3 && !(l == 1 && (y & 1)) && !(l == 3 && (y & 8)));
            // variant=1 covers the intermediate (1,5) case with its tighter cap.
            for (int variant = 0; variant <= (l == 1 && d == 5); ++variant) {
                bool keep = variant || (l == 2 && d == 5);
                for (int armed : {0,1}) {
                    ++cases;
                    U sum = 0;
                    for (int j = 0; j < 5; ++j) if ((y >> j) & 1) {
                        bool bit = keep ? armed : !hi;
                        if (node.reset && (j == 1 || j == 2)) bit = false;
                        sum += w[node.edge[j]][bit];
                    }
                    U num = (variant ? tight : cap[d]) * sum;
                    U den = w[s][armed] * (hi && armed ? penalty : 1);
                    // Round upwards to multiples of 10^-7.
                    U bound = (num + den - 1) / den;
                    worst = max(worst,bound);
                    assert(bound <= 9993349);
                }
            }
        }
    }
    assert(rows == 22455479 && cases == 44958294);
    cout << "Subrows " << rows << "  cases " << cases << '\n'
         << "Weight range " << smallest << " to " << largest << '\n'
         << "Largest rounded ratio " << worst << "/" << scale << endl;
}
int main() {
    construct();
    vector<Pair> w(graph.size(), {100000000000ULL,100000000000ULL});
    propose(w);
    verify(w);
}
