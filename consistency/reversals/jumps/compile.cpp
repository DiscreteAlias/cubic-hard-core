// Keep the incoming symbol and the multiset of child classes.
#include "walks.hpp"
#include <map>

int main(){
    words(8,true);
    complete_automaton();
    const int n=int(trie.size());
    assert(n==119124);
    vector<int> last(n,-1);
    for(const auto& row:trie) for(int j=0;j<5;j++) if(row[j]>=0){
        int v=row[j];
        assert(v>0 && v<n && (last[v]==-1 || last[v]==j));
        last[v]=j;
    }
    for(int i=1;i<n;i++) assert(last[i]>=0);

    using Key=pair<int,Row>;
    vector<int> ids(n), next(n);
    int total=1;
    while(true){
        map<Key,int> classes;
        for(int i=0;i<n;i++){
            Key k={last[i],key(trie[i],ids)};
            next[i]=classes.emplace(k,int(classes.size())).first->second;
        }
        ids.swap(next);
        if(total==int(classes.size())) break;
        assert(total<int(classes.size()));
        total=int(classes.size());
    }
    // Direct verification includes missing edges and each child multiplicity.
    vector<int> rep(total,-1);
    for(int i=0;i<n;i++) rep[ids[i]]=i;
    assert(rep[0]==0 && total==29256);
    for(int i=0;i<n;i++){
        int j=rep[ids[i]];
        assert(last[i]==last[j] && key(trie[i],ids)==key(trie[j],ids));
    }
    cout<<total-1<<'\n';
    for(int i:rep) if(i>0){
        cout<<last[i]<<' '<<5-count(trie[i].begin(),trie[i].end(),-1);
        for(int k:trie[i]) if(k>0) cout<<' '<<ids[k]-1;
        cout<<'\n';
    }
    cout.flush();
    assert(cout);
    cerr<<"Nonempty classes "<<total-1<<'\n';
}
