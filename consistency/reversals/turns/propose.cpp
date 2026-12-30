// Numerical search only. The final check is integral.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
constexpr int K=71,M=18;
template<class T> T sentinel(){return -100;}
double scaled(double a,int k){return a/40+(M-k)*.0625*(k<M?.694:.03);}
#include "refine.h"

int main(){
    constexpr int L=694;
    int n;
    cin>>n;
    assert(n==359225);
    vector<StateRow> edge(n);
    for(auto&r:edge){
        cin>>r.l>>r.d;
        assert(cin && r.d>=0 && r.d<=5);
        for(int j=0;j<r.d;j++){
            cin>>r.child[j];
            assert(cin && r.child[j]>=0 && r.child[j]<n);
        }
    }
    vector<Heights<double>> x(n),y(n);
    double b[K];
    for(int k=0;k<K;k++)b[k]=(k-M)*.0625;
    for(auto&r:x)for(auto&z:r.f)
        for(int k=0;k<K;k++)z.x[k]=.55+max(0.,-.69*b[k]);
    for(int it=0;it<33;it++){
        double s[L+1],p[L+1],t[L+1];
        const int S=it<19?96:it<28?240:L;
        for(int j=0;j<=S;j++){
            s[j]=3.47*j/S;
            p[j]=1./(exp(s[j])+1);
            t[j]=log1p(exp(-s[j]));
        }
        double top=0;
        #pragma omp parallel for reduction(max:top)
        for(int i=0;i<n;i++){
            Line<double> W[F+1];
            lines(edge[i],edge.data(),x.data(),W);
            double val[F+1][L+1]={};
            int flags=edge[i].l?F:1;
            for(int h=0;h<=flags;h++)if(W[h].x[0]>-99){
                int k=K-1;
                for(int j=0;j<S;j++){
                    double mid=(s[j]+s[j+1])/32;
                    while(k>0 && W[h].x[k-1]-W[h].x[k]<=mid)--k;
                    for(int a=j;a<=j+1;a++)
                        val[h][a]=max(val[h][a],W[h].x[k]+s[a]*b[k]);
                }
            }
            for(int z=0;z<flags;z++){
                // Upper concave hull in the parent variable t.
                double h[L+1],u[L+1];
                int m=0;
                for(int j=0;j<=S;j++){
                    double a=p[j]*max(val[0][j],val[z+1][j])+.000012;
                    while(m>=2 && (u[m-2]-u[m-1])*(h[m-1]-t[j])
                            >=(u[m-1]-a)*(h[m-2]-h[m-1]))m--;
                    h[m]=t[j];u[m]=a;m++;
                }
                int r=0;
                for(int k=0;k<K;k++){
                    while(r+1<m && u[r]-u[r+1]<=b[k]*(h[r]-h[r+1]))r++;
                    y[i].f[z].x[k]=u[r]-b[k]*h[r];
                }
                top=max(top,y[i].f[z].x[M]);
            }
            if(flags==1)for(int z=1;z<F;z++)y[i].f[z]=y[i].f[0];
        }
        if(it<25)for(auto&r:y)for(auto&z:r.f)for(double&v:z.x)v*=.65/top;
        x.swap(y);
        cerr<<"Sweep "<<it<<" peak "<<top<<endl;
    }
    ofstream out("proposal.bin",ios::binary);
    for(const auto&r:x)for(const auto&z:r.f){
        int32_t v[K];
        for(int k=0;k<K;k++){
            assert(isfinite(z.x[k]) && abs(z.x[k])<2);
            v[k]=llround(1e8*z.x[k]);
        }
        out.write(reinterpret_cast<char*>(v),sizeof(v));
    }
    out.close();
    assert(out);
}
