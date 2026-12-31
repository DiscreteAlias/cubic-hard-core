#include "rows.hpp"
#include <cmath>
// Only use these routines to propose a transition graph with word labels.
namespace raw {
#include "raw.hpp"
}
constexpr int M=20376419;
constexpr int reached=16056464;
// A leading bit followed by three bits per symbol, including initial context.
void label(int v,U word,Vec& words){
    assert(0<=v && v<M && !words[v] && word<(1ULL<<43));
    words[v]=word;
    for(int a=0;a<5;++a)if(raw::trie[v][a]>0)
        label(raw::trie[v][a],(word<<3)|a,words);
}
bool deleted(U word,int exit){
    static constexpr int order[5][5]={{0,4,2,3,1},{0,2,4,3,1},{2,0,4,3,1},
                                      {0,3,2,4,1},{0,3,4,2,1}};
    Point x=unit(exit);
    while((word>>3)>1){
        int j=word&7;
        word>>=3;
        int i=word&7;
        x=undo(i,j,x);
        if(x==Point{} || x==Point{-1,0,0})return true;
        for(int a:order[i]){
            if(a==j)break;
            if(x==unit(a))return true;
        }
    }
    // A leading 1 really was a move (the initial context is 0).
    // It was last, so the predecessor and its other neighbors are gone.
    if((word&7)!=1 || x==Point{})return false;
    ++x[0];
    return norm(x)<=1;
}
void transition_test(){
    raw::words(12,true);
    assert(int(raw::trie.size())==M);
    Vec words(M);
    label(0,1,words);
    assert(words[1]==8);
    for(U x:words)assert(x);
    raw::complete_automaton();
    int rejected=0;
    for(int v=1;v<M;++v)for(int a=0;a<5;++a){
        int u=raw::trie[v][a];
        if(u<0){
            assert(deleted(words[v],a));
            ++rejected;
        }else{
            assert(0<u && u<M);
            U target=words[u],tag=1ULL<<(63-__builtin_clzll(target));
            U extended=(words[v]<<3)|a;
            assert(extended>=tag && ((extended&(tag-1))|tag)==target);
        }
    }
    cout<<"raw "<<M<<" rejected "<<rejected<<" suffix edges "<<5*(M-1)-rejected<<endl;
}
vector<int> project(const Graph& g){
    vector<int> projection(M,-1),queue;
    queue.reserve(M);
    queue.push_back(1);
    projection[1]=0;
    int edges=0,conflict=0;
    for(size_t k=0;k<queue.size();++k){
        int v=queue[k];
        auto& s=g[projection[v]];
        for(int a=0;a<5;++a){
            int u=raw::trie[v][a];
            if(u<0)continue;
            int j=s.child[a];
            if(j<0){++conflict;continue;}
            if(projection[u]<0){
                projection[u]=j;
                queue.push_back(u);
            }
            assert(projection[u]==j);
            ++edges;
        }
    }
    cout<<"reachable "<<queue.size()<<" mapped edges "<<edges<<" extra memory-ten rejects "<<conflict<<endl;
    assert(int(queue.size())==reached && !conflict);
    return projection;
}
void weights(const Graph& g,const vector<int>& row){
    constexpr U D=1ULL<<31;
    Vec w(M),tmp(M),q(N);
    for(int i=0;i<N;++i){
        q[i]=ceildiv(g[i].p,B/D)+5;
        assert(q[i]<D && q[i]*(B/D)>=g[i].p+delta);
    }
    for(int v=1;v<M;++v)if(row[v]>=0)w[v]=max<U>(1000000,g[row[v]].d);
    for(int r=1;r<=31;++r){
        for(int v=1;v<M;++v)if(row[v]>=0){
            U s=0;
            for(int u:raw::trie[v])if(u>0)s+=w[u];
            U val=ceildiv(Wide(q[row[v]])*s,D);
            assert(val<=4*H);
            tmp[v]=max<U>(1000000,val);
        }
        w.swap(tmp);
    }
    U rounded=0,direct=0,lower=E;
    constexpr U cut=100000000;
    int surviving=0;
    int arg=-1;
    for(int v=1;v<M;++v)if(row[v]>=0){
        U s=0,t=0;
        for(int u:raw::trie[v])if(u>0){
            s+=w[u];
            if(w[u]>cut)t+=w[u];
        }
        U lifted=ceildiv(Wide(q[row[v]])*s,D);
        assert(lifted<=4*H && lifted<=10*w[v]);
        rounded=max(rounded,ceildiv(Wide(lifted)*100000000,w[v]));
        U guard=scaled(Wide(g[row[v]].p+delta)*s,true);
        assert(guard<=lifted);
        U ratio=ceildiv(Wide(guard)*E,w[v]);
        if(w[v]>cut){
            ++surviving;
            U low=scaled(Wide(g[row[v]].p-delta)*t,false);
            assert(low<=guard);
            lower=min(lower,U(Wide(low)*E/w[v]));
        }
        if(ratio>direct)direct=ratio,arg=v;
    }
    cout<<"weight 31 rounded "<<rounded<<" / 100000000 direct "<<direct<<" / "<<E<<" at "<<arg<<endl;
    cout<<"truncated weight supports "<<surviving<<" lower "<<lower<<" / "<<E<<endl;
    assert(rounded==99744247 && direct<=99744245333ULL);
    assert(surviving==15992801 && lower>=99744216872ULL);
}
int main(int argc,char** argv){
    assert(argc==2);
    transition_test();
    auto g=read_graph(argv[1]);
    auto projection=project(g);
    proposals(g);
    certify(g);
    weights(g,projection);
}
