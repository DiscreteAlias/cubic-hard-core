#include <sstream>
#include <random>
#include <omp.h>
struct Estimate{double R,v;};
struct Gain{
    double dh,dt;
    int yes=0,no=0;
    double worst=100,low=100,high=-100;
};
struct Table{
    const vector<Row>& T;
    const vector<int>& id;
    const vector<Estimate>& A;
    double rho;
    Estimate get(int j) const {return A[id[j]];}
    U assess(int u,int p,U keep,Gain*g,U*blocked=nullptr)const {
        struct Deltas{double ratio=1,delta=0;};
        Deltas current[63],child[63];U seen=0,ban=0;
        auto r=get(u);
        for(int a=0;a<5;a++) {
            auto&e=E[p][a];
            int v=T[u][a];if(v<0||!(keep&e.start))continue;
            auto V=get(v);
            U changes=0;
            for(int b=0;b<5;b++){
                int w=T[v][b];if(w<0||!(keep&e.t[b].mid))continue;
                auto W=get(w);
                for(int c=0;c<5;c++){
                    U z=e.t[b].mask[1<<c];
                    if(!(z&arriving))continue;
                    int t=T[w][c];
                    if(t<0){ban|=z;continue;}
                    int i=__builtin_ctzll(z);
                    auto L=get(t);
                    if(!(changes&z))child[i]={};
                    changes|=z;
                    double m=W.R*(1+L.R);
                    double factor=(1+W.R)/(1+m);
                    child[i].ratio*=factor;
                    child[i].delta+=factor*(1+L.R)*W.v-m/(1+m)*L.v/rho-W.v;
                }
            }
            seen|=changes;
            for(U Z=changes;Z;Z&=Z-1){
                int i=__builtin_ctzll(Z);auto d=child[i];double m=V.R*d.ratio;
                double factor=(1+V.R)/(1+m);
                current[i].ratio*=factor;
                current[i].delta+=factor*d.ratio*V.v+m/(1+m)*d.delta/rho-V.v;
            }
        }
        if(blocked)*blocked=ban;
        seen&=~ban;
        for(U Z=seen;Z;Z&=Z-1) {
            int i=__builtin_ctzll(Z);auto d=current[i];double m=r.R*d.ratio;
            double factor=(1+r.R)/(1+m);
            g[i].dt=-log(factor);
            g[i].dh=(factor*d.ratio-1)*r.v+m/(1+m)*d.delta/rho;
        }
        return seen;
    }
};
