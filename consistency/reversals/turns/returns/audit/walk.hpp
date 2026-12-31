#pragma once

#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace walk {
using std::array;
using std::vector;
using Mark = vector<unsigned char>;

inline void check(bool ok, const char *msg) {
    if (!ok) {
        std::cerr << "FAILED " << msg << '\n';
        std::exit(1);
    }
}

constexpr int n = 359225;
constexpr int masks[] = {0, 26, 24, 18, 10};
constexpr char order[][6] = {"04231","02431","20431","03241","03421"};
constexpr int bit(int j) { return 1 << j; }
inline int pop(int s) { return __builtin_popcount(unsigned(s)); }

struct Row {
    int in, allowed;
    array<int,5> next;
};

inline vector<Row> read(const char *name) {
    std::ifstream input(name);
    std::string line;
    check(std::getline(input,line) && line == std::to_string(n), "header");
    vector<Row> rows(n);
    for (Row &r : rows) {
        check(bool(std::getline(input,line)), "short table");
        std::istringstream is(line);
        int d;
        check((is >> r.in >> d) && r.in >= 0 && r.in < 5 && d >= 0 && d <= 5,
              "incoming symbol or degree");
        r.next.fill(-1);
        for (int j = 0; j < d; ++j)
            check((is >> r.next[j]) && r.next[j] >= 0 && r.next[j] < n, "edge");
        check(!(is >> line), "extra entry");
    }
    check(!std::getline(input,line) && input.eof() && rows[0].in == 0, "end or start row");
    for (Row &r : rows) {
        auto dest = r.next;
        r.next.fill(-1);
        r.allowed = 0;
        for (int v : dest) if (v >= 0) {
            int a = rows[v].in;
            check(!(r.allowed & bit(a)), "duplicate outgoing symbol");
            r.allowed |= bit(a);
            r.next[a] = v;
        }
    }
    return rows;
}

// Coordinates of a site in a signed frame. The three columns of axes()
// are the axes at the child expressed at the parent.
using Pt = array<int,3>;
constexpr Pt dirs[] = {{1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}};
inline Pt operator+(Pt p, Pt q) { return {p[0]+q[0],p[1]+q[1],p[2]+q[2]}; }
inline Pt operator-(Pt p, Pt q) { return {p[0]-q[0],p[1]-q[1],p[2]-q[2]}; }
inline Pt operator*(int a, Pt p) { return {a*p[0],a*p[1],a*p[2]}; }
inline int dot(Pt p, Pt q) { return p[0]*q[0]+p[1]*q[1]+p[2]*q[2]; }
inline int radius(Pt p) { return std::abs(p[0])+std::abs(p[1])+std::abs(p[2]); }

struct Frame {
    Pt x, y, z;
    Pt lift(Pt p) const { return x + p[0]*x + p[1]*y + p[2]*z; }
    Pt lower(Pt p) const { Pt q = p-x; return {dot(q,x),dot(q,y),dot(q,z)}; }
};
inline Frame axes(int i, int j) {
    if (j == 0) return {dirs[0],dirs[1],dirs[3]};
    int sign = (32262998 & bit(5*i+j)) ? -1 : 1;
    return {dirs[j],dirs[0],sign * dirs[j <= 2 ? 3 : 1]};
}
inline bool arm(int i, int y) {
    if (i == 0 || pop(y) > 3) return false;
    return pop(y) < 3 || !((i == 1 && (y & bit(0))) || (i == 3 && (y & bit(3))));
}

// Define the marked directions by actual lattice adjacency, not by a
// hole-to-flag table. The returned value indexes masks[].
inline int flag(int i, int y, int j) {
    if (i == 0 || j == 0 || pop(y) != 4) return 0;
    int result = 0;
    for (int a = 0; a < 5; ++a) {
        Pt z = axes(i,j).lift(dirs[a]);
        for (int k = 0; k < 5; ++k)
            if (k != j && (y & bit(k)) && radius(z-dirs[k]) == 1)
                result |= bit(a);
    }
    for (int f = 1; f < 5; ++f) if (result == masks[f]) return f;
    check(false, "unexpected square mask");
    return -1;
}

inline vector<Pt> deletions(int i, int j) {
    vector<Pt> removed = {Pt{},Pt{-1,0,0}};
    for (char c : order[i]) {
        if (c == '0'+j) return removed;
        removed.push_back(dirs[c-'0']);
    }
    check(false, "ordering");
    return {};
}

// Prove that all rejected edges hit absent sites by propagating each
// obligation through every incoming edge. A radius overflow is fatal.
inline void check_absence(const vector<Row>& rows) {
    constexpr int bound = 7, D = 2*bound+1, count = 575;
    auto index = [](Pt p) {
        check(radius(p) <= bound, "missing site outside ball");
        return (p[0]+bound)*D*D + (p[1]+bound)*D + p[2]+bound;
    };
    vector<Pt> ball;
    array<int,D*D*D> code{};
    for (int x = -bound; x <= bound; ++x)
        for (int y = -bound; y <= bound; ++y)
            for (int z = -bound; z <= bound; ++z) {
                Pt p{x,y,z};
                if (radius(p) > bound) continue;
                code[index(p)] = int(ball.size());
                ball.push_back(p);
            }
    check(ball.size() == count, "ball size");
    // -1 means discharged by this edge, -2 means outside the bound.
    int prev[5][5][count];
    for (int i=0; i<5; ++i) for (int j=0; j<5; ++j) {
        auto del = deletions(i,j);
        for (int k=0; k<count; ++k) {
            auto p = axes(i,j).lift(ball[k]);
            prev[i][j][k] = radius(p) > bound ? -2 :
                std::find(del.begin(),del.end(),p) != del.end() ? -1 : code[index(p)];
        }
    }
    vector<vector<int>> reverse(n);
    vector<std::bitset<count>> needs(n);
    std::deque<int> queue;
    int total = 0;
    auto push = [&](int v,int k) {
        check(k >= 0, "missing site radius exceeded");
        if (needs[v].test(k)) return;
        needs[v].set(k);
        queue.push_back(v*count+k);
        ++total;
    };
    for (int v=0; v<n; ++v) for (int j=0; j<5; ++j) {
        int w = rows[v].next[j];
        if (w < 0) push(v,code[index(dirs[j])]);
        else reverse[w].push_back(v);
    }
    int rejected = total;
    while (!queue.empty()) {
        int job = queue.front();
        queue.pop_front();
        int w = job/count;
        for (int v : reverse[w]) {
            int k = prev[rows[v].in][rows[w].in][job%count];
            if (k != -1) push(v,k);
        }
    }
    check(needs[0].none(), "unjustified root obligation");
    std::cout << "rejections " << rejected << " obligations " << total << '\n';
}

inline int size(const Mark& seen) {
    return int(std::count(seen.begin(),seen.end(),1));
}

inline Mark reachable(const vector<Row>& rows, int depth) {
    Mark seen(n);
    seen[0] = 1;
    while (depth-- > 0) {
        Mark tmp(n);
        for (int v=0; v<n; ++v) if (seen[v])
            for (int w : rows[v].next) if (w >= 0) tmp[w] = 1;
        seen.swap(tmp);
    }
    vector<int> queue;
    for (int v=0; v<n; ++v) if (seen[v]) queue.push_back(v);
    for (size_t h=0; h<queue.size(); ++h)
        for (int w : rows[queue[h]].next) if (w >= 0 && !seen[w]) {
            seen[w] = 1;
            queue.push_back(w);
        }
    for (int v=0; v<n; ++v) if (seen[v])
        for (int w : rows[v].next) if (w >= 0)
            check(seen[w], "not forward closed");
    return seen;
}

inline Mark endpoints(const vector<Row>& rows, const Mark& starts) {
    Mark seen(n);
    for (int v=0; v<n; ++v) if (starts[v]) {
        const auto &r = rows[v];
        for (int y=r.allowed; y; y=(y-1)&r.allowed) if (pop(y)==4 && r.in)
            for (int j=1; j<5; ++j) if (y & bit(j)) {
                int marked = masks[flag(r.in,y,j)];
                const auto &s = rows[r.next[j]];
                // A singleton subset at the arm always permits stopping.
                for (int a=0; a<5; ++a)
                    if (marked & s.allowed & bit(a)) seen[s.next[a]] = 1;
            }
    }
    return seen;
}
} // namespace walk
