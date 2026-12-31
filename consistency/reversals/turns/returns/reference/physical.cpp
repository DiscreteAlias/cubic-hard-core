#include "state.hpp"
#include <iostream>
#include <cmath>
namespace paths {
#include "walks.hpp"
}
using namespace paths;
int main(int argc,char**argv){
    assert(argc==2);
    auto g=read_table(argv[1]);
    List a(N),h(N);
    propose(g,a,h);test(g,a,h);
    words(12,true);
    assert(trie.size()==20376419);
    cout<<"joint raw "<<trie.size()<<endl;
    complete_automaton();
    int n=trie.size();
    vector<int> proj(n,-1),queue;
    proj[1]=0;queue.push_back(1);
    for(size_t k=0;k<queue.size();k++){
        int i=queue[k],v=proj[i];
        for(int j=0;j<5;j++){
            int u=trie[i][j],r=g[v].dest[j];
            if(u<0 || r<0){trie[i][j]=-1;continue;}
            if(proj[u]<0){proj[u]=r;queue.push_back(u);}
            assert(proj[u]==r);
        }
    }
    assert(queue.size()==16056464);
    cout<<"joint reachable "<<queue.size()<<endl;
    // upward approximation to a+2*10^-9
    constexpr I den=1LL<<31;
    vector<I> q(N),w(n),z(n);
    for(int i=0;i<N;i++)q[i]=(a[i]+B/den-1)/(B/den)+5;
    for(I r:q)assert(0<r && r<den);
    for(int i:queue)w[i]=max(I(1000000),h[proj[i]]);
    for(int k=1;k<=32;k++){
        I top=0;
        #pragma omp parallel for reduction(max:top)
        for(int i=0;i<n;i++)if(proj[i]>=0){
            I s=0;
            for(int j:trie[i])if(j>=0)s+=w[j];
            z[i]=I((Z(q[proj[i]])*s+den-1)/den);
            assert(0<=z[i] && z[i]<=4*H);
            top=max(top,z[i]);
        }
        I worst=0;
        #pragma omp parallel for reduction(max:worst)
        for(int i=0;i<n;i++)if(proj[i]>=0){
            worst=max(worst,I((Z(z[i])*100000000+w[i]-1)/w[i]));
            z[i]=max(z[i],I(1000000));
        }
        if(k==32)assert(worst<=99744300);
        if(k%4==0)cout<<k<<" "<<worst<<" top "<<top<<endl;
        w.swap(z);
    }
}
