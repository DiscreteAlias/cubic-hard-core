// A second transfer for B3, B4 and B5. Enumerate the odd vertices and
// sum over even vertices when their neighborhoods close. No cached counts.
#ifdef NDEBUG
#error This transfer requires assertions
#endif
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

using namespace std;
using Site = array<int, 3>;
using Item = pair<unsigned, mpz_class>;

int dist(Site p, Site q = {}) {
    return abs(p[0]-q[0]) + abs(p[1]-q[1]) + abs(p[2]-q[2]);
}

int height(Site p) {
    return p[0]+p[1]+p[2];
}

mpz_class count_branch(int radius, bool root_occupied) {
    // Vacancy removes only the origin. Occupation removes its neighbors too.
    vector<Site> odd, even;
    for (int x=-radius; x<=radius; ++x)
        for (int y=-radius; y<=radius; ++y)
            for (int z=-radius; z<=radius; ++z) {
                Site p{x,y,z};
                if (dist(p)<=radius && dist(p)>int(root_occupied))
                    (dist(p)%2 ? odd : even).push_back(p);
            }
    stable_sort(odd.begin(), odd.end(),
                [](Site p, Site q) { return height(p)<height(q); });

    vector<pair<int,int>> window;
    int isolated=0;
    for (Site x : even) {
        int a=odd.size(), b=-1;
        for (int i=0; i<int(odd.size()); ++i) {
            if (dist(x,odd[i])==1) {
                a=min(a,i);
                b=max(b,i);
            }
        }
        if (b<0) ++isolated;
        window.push_back({a,b});
    }
    // A state records the even sites already blocked on the current cut.
    vector<Item> states{{0,mpz_class(1)<<isolated}};
    for (int i=0; i<int(odd.size()); ++i) {
        vector<int> before, after;
        int solo=0;
        for (int j=0; j<int(even.size()); ++j) {
            auto [l,h]=window[j];
            if (l<i && i<=h) before.push_back(j);
            if (l<=i && i<h) after.push_back(j);
            if (l==i && h==i) ++solo;
        }
        assert(max(before.size(),after.size())<=30);
        unsigned leave=0, neighbors=0;
        // Rebuild bit positions at every cut, in canonical site order.
        unsigned relabel[4][256]={};
        for (int k=0; k<int(before.size()); ++k) {
            auto it=find(after.begin(),after.end(),before[k]);
            if (it==after.end()) {
                leave|=1u<<k;
            } else {
                for (int q=0; q<256; ++q)
                    if ((q>>(k%8))&1) relabel[k/8][q]|=1u<<(it-after.begin());
            }
        }
        for (int k=0; k<int(after.size()); ++k)
            if (dist(odd[i],even[after[k]])==1) neighbors|=1u<<k;

        vector<Item> children;
        children.reserve(2*states.size());
        for (auto& [bits,w] : states) {
            unsigned target=0;
            for (int j=0; j<4; ++j) target|=relabel[j][(bits>>(8*j))&255];
            // Occupying odd[i] forces all departing neighbors vacant.
            children.emplace_back(target|neighbors,w);
            // With odd[i] vacant each unblocked departure has two choices.
            int free_count=__builtin_popcount(leave&~bits)+solo;
            children.emplace_back(target,w<<free_count);
        }
        sort(children.begin(),children.end(),
             [](const Item& a,const Item& b) { return a.first<b.first; });
        states.clear();
        for (const auto& v : children) {
            if (!states.empty() && states.back().first==v.first)
                states.back().second+=v.second;
            else
                states.push_back(v);
        }
    }
    assert(states.size()==1 && states[0].first==0);
    return states[0].second;
}

int main() {
    for (int r=3; r<=5; ++r) {
        auto vacant=count_branch(r,false);
        auto occupied=count_branch(r,true);
        cout<<r<<' '<<occupied<<' '<<occupied+vacant<<'\n';
    }
}
