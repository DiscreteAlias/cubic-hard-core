// Floating-point search only. The output has to pass check.cpp.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
constexpr int K=48,M=13,S=694;
constexpr double step=.095, gain=1.00965;
using Table=array<double,K>;

int main() {
    int n;
    cin>>n;
    assert(n==359222);
    vector<vector<int>> edge(n);
    for(auto &r:edge) {
        int d;
        cin>>d;
        assert(cin && 0<=d && d<=5);
        r.resize(d);
        for(int &k:r) { cin>>k; assert(cin && 0<=k && k<n); }
    }
    vector<Table> x(n),y(n);
    Table b;
    for(int j=0;j<K;++j) b[j]=(j-M)*step;
    for(auto &r:x) for(int j=0;j<K;++j) r[j]=.55+max(0.,-.69*b[j]);
    array<double,S+1> s,p,t;
    for(int j=0;j<=S;++j) {
        s[j]=.005*j;
        p[j]=1./(exp(s[j])+1);
        t[j]=log1p(exp(-s[j]));
    }
    for(int it=0;it<32;++it) {
        int stride=it<19 ? 6 : it<24 ? 2 : 1;
        double top=0;
        #pragma omp parallel for reduction(max:top)
        for(int i=0;i<n;++i) {
            Table A={},B={},R,small;
            small.fill(100.);
            for(int k:edge[i]) for(int j=0;j<K;++j) {
                double v=x[k][j];
                A[j]+=v;
                B[j]+=max(0.,v);
                small[j]=min(small[j],max(0.,v));
            }
            for(int j=0;j<K;++j) B[j]-=small[j];

            // Bounds from both adjacent cells, then upper hull in (t,value).
            int a=K-1,c=K-1,old_a=K-1,old_c=K-1;
            double h[S+1],u[S+1];
            int m=0;
            for(int l=0;;l=min(S,l+stride)) {
                int r=min(S,l+stride);
                double mid=.5*(s[l]+s[r]);
                while(a>0 && A[a-1]-A[a]<=step*mid) --a;
                while(c>0 && B[c-1]-B[c]<=step*mid) --c;
                if(!l) { old_a=a; old_c=c; }
                double w=max({0.,A[a]+b[a]*s[l],B[c]+b[c]*s[l],
                              A[old_a]+b[old_a]*s[l],B[old_c]+b[old_c]*s[l]});
                old_a=a;
                old_c=c;
                double z=((edge[i].empty()?0.:w)*p[l]+.000011)*(1./gain);
                while(m>=2 && (u[m-2]-u[m-1])*(h[m-1]-t[l])>=
                              (u[m-1]-z)*(h[m-2]-h[m-1])) --m;
                h[m]=t[l];
                u[m]=z;
                ++m;
                if(l==S) break;
            }
            int l=0;
            for(int j=0;j<K;++j) {
                while(l+1<m && u[l]-u[l+1]<=b[j]*(h[l]-h[l+1])) ++l;
                R[j]=u[l]-b[j]*h[l];
            }
            y[i]=R;
            top=max(top,R[M]);
        }
        if(it<21) for(auto &r:y) for(double &v:r) v*=.65/top;
        x.swap(y);
        if(it%4==3) cerr<<"proposal "<<it+1<<"/32"<<endl;
    }
    ofstream out("weights.txt");
    for(auto &r:x) for(double v:r) out<<llround(1.e8*v)<<'\n';
    out.close();
    assert(out);
}
