#pragma once
#include "walk.hpp"

namespace walk {
// Build a subset of endpoints with actual finite induced-region witnesses.
// A word starts with the first non-root vertex, row 0, after choosing the
// first available root child. It records only subsequent symbols.
struct Word {
    int length = 0;
    unsigned char letters[32]{};
    Word plus(int j) const {
        Word w = *this;
        check(length < 32, "word length");
        w.letters[w.length++] = static_cast<unsigned char>(j);
        return w;
    }
};

inline vector<Pt> past(const vector<Row>& rows, int target, const Word& w) {
    vector<Pt> gone{Pt{-1,0,0}};
    auto absent = [&](Pt p) { return std::find(gone.begin(),gone.end(),p)!=gone.end(); };
    int v = 0;
    for (int k=0; k<w.length; ++k) {
        int j = w.letters[k], i = rows[v].in;
        check(!absent(dirs[j]), "unrealizable prefix");
        for (Pt z : deletions(i,j)) gone.push_back(z);
        auto f = axes(i,j);
        for (Pt &z : gone) z = f.lower(z);
        v = rows[v].next[j];
        check(v>=0, "missing prefix edge");
    }
    check(v==target && !absent(Pt{}), "prefix endpoint");
    return gone;
}

struct Shell {
    // Bits name the 18 possible sites at distance two from the source.
    vector<Pt> sites;
    int site[5][5][5];
    Shell() {
        for (int x=-2; x<=2; ++x) for (int y=-2; y<=2; ++y)
            for (int z=-2; z<=2; ++z) if (radius(Pt{x,y,z})==2) sites.push_back({x,y,z});
        check(sites.size()==18, "sphere size");
        for (int i=0; i<5; ++i) for (int j=0; j<5; ++j)
            for (int a=0; a<5; ++a) {
                auto p = axes(i,j).lift(dirs[a]);
                auto it = std::find(sites.begin(),sites.end(),p);
                check(it != sites.end(), "endpoint beyond sphere");
                site[i][j][a] = bit(int(it-sites.begin()));
            }
    }
    // With gone==nullptr, start with every site not explicitly forbidden
    // by a selected arm. Otherwise start from the actual undeleted sphere.
    void collect(const vector<Row>& rows, int v, const vector<Pt>* gone,
                 int live, Mark& result) const {
        int i = rows[v].in;
        if (i==0 || pop(live)<4) return;
        int shell = 0;
        for (int s=0; s<18; ++s)
            if (!gone || std::find(gone->begin(),gone->end(),sites[s])==gone->end()) shell |= bit(s);
        int excluded[5]{}, visible[5]{};
        for (int j=0; j<5; ++j) if (live & bit(j)) {
            for (int a=0; a<5; ++a) if (shell & site[i][j][a]) {
                if (!(rows[rows[v].next[j]].allowed & bit(a))) excluded[j] |= site[i][j][a];
                visible[j] |= site[i][j][a];
            }
            check(!gone || excluded[j]==0, "missing live arm edge");
        }
        // Omit the fifth neighbor (if present) and any unchosen visible sites
        // of arm j. The latter omissions apply to every arm simultaneously.
        for (int y=live; y; y=(y-1)&live) if (pop(y)==4) {
            int common = shell;
            for (int k=0; k<5; ++k) if (y&bit(k)) common &= ~excluded[k];
            for (int j=1; j<5; ++j) if (y & bit(j)) {
                int exits = 0;
                for (int a=0; a<5; ++a) if (common & site[i][j][a]) exits |= bit(a);
                auto &child = rows[rows[v].next[j]];
                for (int keep=exits; keep; keep=(keep-1)&exits) if (arm(j,keep)) {
                    int cut = 0;
                    for (int a=0; a<5; ++a)
                        if ((exits&~keep)&bit(a)) cut |= site[i][j][a];
                    int once = 0, shared = 0, total = 0;
                    for (int k=0; k<5; ++k) if (y & bit(k)) {
                        int m = visible[k] & common & ~cut;
                        shared |= once & m;
                        once |= m;
                        total += pop(m);
                    }
                    if (total < 9 || pop(once) < 6) continue;
                    for (int a=0; a<5; ++a) if ((keep & bit(a)) && (shared & site[i][j][a])) {
                        check(masks[flag(i,y,j)] & bit(a), "unmarked witnessed pair");
                        result[child.next[a]] = 1;
                    }
                }
            }
        }
    }
};

inline Mark examples(const vector<Row>& rows, const Mark& possible, const Mark& starts, int steps) {
    Mark result(n), seen(n);
    vector<Word> words(n);
    vector<int> queue;
    Shell shell;
    auto admissible = [&](int v, const vector<Pt>& gone) {
        int live = 0;
        for (int a=0; a<5; ++a)
            if (std::find(gone.begin(),gone.end(),dirs[a])==gone.end()) live |= bit(a);
        check(!(live & ~rows[v].allowed), "missing live prefix edge");
        return live;
    };
    auto enqueue = [&](int v, Word w) {
        if (!seen[v]) {
            queue.push_back(v);
            seen[v] = 1;
            words[v] = w;
        }
    };
    auto seed = [&](auto&& self, int v, Word w) -> void {
        if (w.length == steps) return enqueue(v,w);
        int live = admissible(v,past(rows,v,w));
        for (int j=0; j<5; ++j) if (live & bit(j)) self(self,rows[v].next[j],w.plus(j));
    };
    seed(seed,0,Word{});
    int maxlen = 0;
    for (size_t k=0; k<queue.size(); ++k) {
        int v = queue[k];
        auto gone = past(rows,v,words[v]);
        int live = admissible(v,gone);
        maxlen = std::max(maxlen,words[v].length);
        shell.collect(rows,v,&gone,live,result);
        for (int j=0; j<5; ++j) if (live & bit(j)) enqueue(rows[v].next[j],words[v].plus(j));
    }
    check(seen==starts, "prefix census mismatch");
    check(result==possible, "upper and witnessed endpoint sets differ");
    std::cout << "witnessed starts " << walk::size(seen) << " maximum extra moves " << maxlen
              << " witnessed endpoints " << walk::size(result) << '\n';
    return result;
}

inline Mark upper_examples(const vector<Row>& rows, const Mark& start) {
    Mark result(n);
    Shell shell;
    for (int v=0; v<n; ++v) if (start[v])
       shell.collect(rows,v,nullptr,rows[v].allowed,result);
    return result;
}

inline Mark census(const vector<Row>& rows, const Mark& starts, const Mark& relaxed,
                   int moves, int expected) {
    auto possible = upper_examples(rows,starts);
    for (int v=0; v<n; ++v) if (possible[v]) check(relaxed[v], "outside relaxed set");
    check(walk::size(possible)==expected, "unexpected endpoint count");
    std::cout << "extra moves >= " << moves << " reachable " << walk::size(starts)
              << " relaxed endpoints " << walk::size(relaxed)
              << " physical upper bound " << walk::size(possible) << std::endl;
    return examples(rows,possible,starts,moves);
}
} // namespace walk
