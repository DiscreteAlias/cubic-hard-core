// Root vacant, fixed first-shell spin redundant, outer query with an open gate.
// Compare a forward bitset count with inclusion-exclusion over missed requirements.
#include "../work/mixed.hpp"
#include "patterns.hpp"
using Edge=pair<int,int>;
I countIso(M support,int g,int q){
    M a=support&A.shell[1], y=support&A.shell[2];
    M need=A.walk(a)&A.shell[2]&~y;
    vector<M> sets;
    for(M u=need;u;u&=u-1)sets.push_back(A.adj[lo(u)]);
    int must=(1<<sets.size())-1;
    for(M u:A.gates[q])sets.push_back(u);
    int n=1<<sets.size(),all=n-1;
    assert(n<=1024);
    vector<Edge> edges;
    M found=0;
    for(M t=A.shell[3]&~bit(q);t;){
        M x=A.cycle(lo(t),g);assert((t&x)==x);t^=x;
        int h=-1;
        if(!(A.walk(x)&y)){
           h=0;
           for(int j=0;j<int(sets.size());j++)if(x&sets[j])h|=1<<j;
        }
        edges.push_back({popcount(x),h});
    }
    I weight=0;
    M possible=y&~(A.walk(a)|A.adj[q]);
    // m is the choice of occupied second-shell anchors, so exclude all their outer neighbors.
    for(M m=possible;;m=(m-1)&possible){
        if(A.image(m,g)==m){
           vector<Edge> used;
           int i=0;
           for(M t=A.shell[3]&~bit(q);t;){
              M x=A.cycle(lo(t),g);t^=x;
              if(!(x&A.walk(m)))used.push_back(edges.at(i));
              i++;
           }
           // First method. Track which requirements and which gates have been hit by occupations.
           I dp[8][1024]{};dp[0][0]=1;
           int seen=0;
           for(auto [d,h]:used){
              for(int s=7-d;s>=0;s--)for(int u=0;u<=seen;u++)if(I z=dp[s][u]){
                 dp[s+d][u]+=z;
                 if(h>=0)dp[s+d][u|h]+=z;
              }
              if(h>=0)seen|=h;
           }
           I x=0;
           for(int b=must;b<all;b++)if((b&must)==must)x+=dp[7][b];
           // Second method. Nonempty subsets of open gates and arbitrary missed requirements.
           I other=0;
           for(int mask=must+1;mask<=all;mask++){
              I p[8]={1};
              for(auto [d,h]:used){
                 int w=1+(h>=0&&!(h&mask));
                 for(int s=7;s>=d;s--)p[s]+=w*p[s-d];
              }
              other+=popcount(unsigned(mask))%2?p[7]:-p[7];
           }
           assert(x==other);
           weight+=x;
        }
        if(!m)break;
    }
    return weight*(1+!(y&A.walk(a)));
}
I direct(M m,int g){
    M a=m&A.shell[1],inside=A.walk(a)&A.shell[2]&~m;
    M choose=m&~A.walk(m), ask=m&A.fixed[g]&A.shell[3];
    I ans=0;
    for(M occ=choose;;occ=(occ-1)&choose){
        M o=occ&A.shell[3];
        if(!(inside&~A.walk(o)) && A.image(occ,g)==occ){
           M u=ask&~occ;
           ans+=popcount(u&gates.seed(occ));
        }
        if(!occ)break;
    }
    return ans;
}
int main(){
    map<M,int> kinds; I cls[52]{},lab[52]{},pc[52]{},pl[52]{};
    for(int k=20;k<=51;k++){
       M fixed=pattern(k),group=0;for(int g=0;g<48;g++)if(A.image(fixed,g)==fixed)group|=bit(g);int order=popcount(group);
       for(int g=0;g<48;g++)kinds[A.image(fixed,g)]=k;
       for(M h=group;h;h&=h-1){
         int g=lo(h);
         for(M t=A.shell[3]&A.fixed[g];t;t&=t-1){
             I y=countIso(fixed,g,lo(t));
             cls[k]+=y;
             if(!g)lab[k]+=y*(48/order);
         }
       }
       assert(cls[k]%order==0);cls[k]/=order;
    }
    assert(kinds.size()==918);
    for(string tag:{"replace","spread"}){
        ifstream f("../a11geo/"+tag+".idx",ios::binary);assert(f);
        M m;
        while(f.read((char*)&m,8)){
           M x=m&(A.shell[1]|A.shell[2]);
           if(!kinds.count(x))continue;
           int k=kinds.at(x);
           M G=A.stab(m);int order=popcount(G);
           I y=0;
           for(M h=G;h;h&=h-1){
              int g=lo(h);I w=direct(m,g);
              if(!g)pl[k]+=w*(48/order);
              y+=w;
           }
           assert(y%order==0);pc[k]+=y/order;
        }
        assert(f.eof());
    }
    for(int k=20;k<=51;k++){
       cout<<k<<" classes gross "<<cls[k]<<" prior "<<pc[k]<<" residual "<<cls[k]-pc[k]<<endl;
       cout<<k<<" labels gross "<<lab[k]<<" prior "<<pl[k]<<" residual "<<lab[k]-pl[k]<<endl;
    }
}
