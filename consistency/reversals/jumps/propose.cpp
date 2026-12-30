// Floating-point search only. All proposed intercepts face an integer test.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>
#include <string>
using namespace std;
constexpr int K=36, M=9;
constexpr double step=.125;
using Table=array<double,K>;

template<int S>
int generate(bool turns){
    constexpr bool drop=S==360;
    constexpr double penalty=drop?.01:.1, goal=drop?.99998:.998;
    int n;
    cin>>n;
    assert(cin && n==29255);
    vector<vector<int>> ch(n);
    vector<int> label(n);
    for(int i=0;i<n;i++){
        int d;
        cin>>label[i]>>d;
        ch[i].resize(d);
        for(int &k:ch[i]) cin>>k;
    }
    vector<Table> x(n*2), y=x;
    Table slope;
    for(int k=0;k<K;k++){
        slope[k]=(k-M)*step;
        for(auto& row:x) row[k]=.55+max(0.,-.69*slope[k]);
    }
    array<double,S+1> s,p,t;
    for(int j=0;j<=S;j++){
        s[j]=3.47*j/S;
        p[j]=1./(exp(s[j])+1);
        t[j]=log1p(exp(-s[j]));
    }
    for(int it=0;it<(drop?43:36);it++){
        double top=0;
        #pragma omp parallel for reduction(max:top)
        for(int i=0;i<n;i++){
            const int l=label[i], D=int(ch[i].size());
            bool safe=true;
            for(int v:ch[i]) if((l==1 && label[v]==0) || (l==3 && label[v]==3)) safe=false;
            int kind[6]={};
            bool used[3]={};
            for(int d=1;d<=D;d++){
                bool low=d==4 && l!=0;
                bool high=d<=2 || (d==3 && safe) || (d==4 && l==0);
                if(drop && d==4) high=false;
                if(turns && l==0) high=false;
                kind[d]=low?1:high?2:0;
                used[kind[d]]=true;
            }
            // For each degree and bit, sum the d largest intercepts.
            Table W[3];
            for(auto& r:W) r.fill(-100.);
            for(int k=0;k<K;k++){
                for(int f=0;f<=1;f++){
                    double a[5];
                    int m=0;
                    for(int v:ch[i]){
                        double u=x[2*v+f][k];
                        int j=m++;
                        while(j && a[j-1]<u){ a[j]=a[j-1]; j--; }
                        a[j]=u;
                    }
                    double sum=0;
                    for(int d=1;d<=D;d++){
                        sum+=a[d-1];
                        int c=kind[d];
                        if((c==1)==f) W[c][k]=max(W[c][k],sum);
                    }
                }
            }
            double value[2][S+1]={};
            for(int c=0;c<3;c++) if(used[c]){
                int k=K-1;
                for(int j=0;j<=S;j++){
                    while(k>0 && W[c][k-1]-W[c][k]<=s[j]*step) --k;
                    double v=W[c][k]+s[j]*slope[k];
                    value[0][j]=max(value[0][j],v);
                    value[1][j]=max(value[1][j],c==2?penalty*v:v);
                }
            }
            // Upper hull on a coarse grid, with an intercept per slope.
            for(int f=0;f<2;f++){
                double h[S+1],u[S+1];
                int m=0;
                for(int j=0;j<=S;j++){
                    double a=(p[j]*value[f][j]+.00001)/goal;
                    while(m>=2 && (u[m-2]-u[m-1])*(h[m-1]-t[j])
                                  >=(u[m-1]-a)*(h[m-2]-h[m-1])) m--;
                    h[m]=t[j]; u[m]=a; m++;
                }
                int r=0;
                for(int k=0;k<K;k++){
                    while(r+1<m && u[r]-u[r+1]<=slope[k]*(h[r]-h[r+1])) r++;
                    y[2*i+f][k]=u[r]-slope[k]*h[r];
                }
                top=max(top,y[2*i+f][M]);
            }
        }
        if(it<(drop?31:23)) for(auto& row:y) for(double& v:row) v*=.65/top;
        x.swap(y);
    }
    for(auto& row:x){
        for(double v:row){
            assert(isfinite(v) && abs(v)<2);
            cout<<llround(100000000*v)<<' ';
        }
        cout<<'\n';
    }
    cout.flush();
    assert(cout);
    return 0;
}

int main(int argc, char** argv){
    if(argc==1) return generate<150>(false);
    if(argc==2 && string(argv[1])=="--drop") return generate<360>(false);
    if(argc==2 && string(argv[1])=="--turns") return generate<360>(true);
    return 2;
}
