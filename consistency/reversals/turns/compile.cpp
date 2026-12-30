// Retain the incoming symbol as well as the multiset of successors.
// Check every final row and the square marks in the original coordinate frame.
#include "walks.hpp"
constexpr int K=71,M=18;
template<class T> T sentinel();
#include "refine.h"
int main(){
    for(int l=1;l<=4;l++)for(int h=0;h<5;h++)for(int j=0;j<5;j++)if(j!=h){
        auto child=turn(standard,l,j);
        int z=0;
        for(int a=0;a<5;a++)for(int i=0;i<5;i++)if(i!=h&&i!=j)
            if(step(child,direction(a))==step(standard,direction(i)))z|=1<<a;
        assert(marked[flag(l,j,h)]==(j?z:0));
    }
    words(10,true);
    complete_automaton();
    const int n=int(trie.size());
    assert(n==1507393);
    vector<int> last(n,-1);
    for(const auto& row:trie)for(int j=0;j<5;j++)if(row[j]>=0){
        int v=row[j];
        assert(v>0 && v<n && (last[v]==-1 || last[v]==j));
        last[v]=j;
    }
    for(int i=1;i<n;i++)assert(last[i]>=0);
    int width=1;
    while(width<2*n)width*=2;
    vector<int> ids(n),next(n),index(width);
    int total=1;
    for(;;){
        vector<array<int,6>> keys;
        keys.reserve(2*total);
        fill(index.begin(),index.end(),-1);
        for(int i=0;i<n;i++){
            auto e=key(trie[i],ids);
            array<int,6> r={last[i],e[0],e[1],e[2],e[3],e[4]};
            uint64_t h=0;
            for(int v:r)h=(h+v+3)*11400714819323198485ULL;
            int l=(h^(h>>32))&(width-1);
            while(index[l]!=-1 && keys[index[l]]!=r)l=(l+1)&(width-1);
            if(index[l]<0){index[l]=int(keys.size());keys.push_back(r);}
            next[i]=index[l];
        }
        ids.swap(next);
        if(total==int(keys.size()))break;
        assert(total<int(keys.size()));
        total=int(keys.size());
    }
    vector<int> rep(total,-1);
    for(int i=0;i<n;i++)rep[ids[i]]=i;
    assert(rep[0]==0 && total==359226);
    for(int i=0;i<n;i++){
        int j=rep[ids[i]];
        assert(last[i]==last[j] && key(trie[i],ids)==key(trie[j],ids));
    }
    cout<<total-1<<'\n';
    for(int i:rep)if(i>0){
        cout<<last[i]<<' '<<5-count(trie[i].begin(),trie[i].end(),-1);
        for(int k:trie[i])if(k>0)cout<<' '<<ids[k]-1;
        cout<<'\n';
    }
    cout.flush();
    assert(cout);
    cerr<<"All 80 flags and "<<n-1<<" raw walk labels verified"<<endl;
}
