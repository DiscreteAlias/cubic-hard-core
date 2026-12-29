// Bound square counts via the total number of grandchildren.
// Pass a digest-checked memory-8 graph with extra words on stdin.
#ifdef NDEBUG
#error Assertions must be active
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using Wide = __int128_t;
using Int = int64_t;
constexpr int cap[] = {0,1715730,2117852,2299808,2403682,2470880};
constexpr Int scale = 1000000000000LL;
struct Row { int d,child[5]; };
vector<Row> graph;

int lower(int d,int k) {
    return max(0,d*(d-1)/2-d/2-(5*d-k)/2);
}

// Unreachable totals have value -1. Each outgoing occurrence can be
// omitted or retained with any degree allowed at its destination.
template<class T> using Value = array<T,6>;
template<class T> using Totals = array<array<T,26>,6>;
template<class T>
Totals<T> maxima(const Row& row,const vector<Value<T>>& w) {
    Totals<T> h;
    for(auto& a:h) a.fill(-1);
    h[0][0]=0;
    for(int a=0;a<row.d;a++) {
        int j=row.child[a];
        for(int d=a;d>=0;d--) {
            for(int k=0;k<=5*d;k++) if(h[d][k]>=0) {
                for(int e=0;e<=graph[j].d;e++)
                    h[d+1][k+e]=max(h[d+1][k+e],h[d][k]+w[j][e]);
            }
        }
    }
    return h;
}

int main() {
    int n;
    assert((cin>>n) && n==29254);
    graph.resize(n);
    for(auto& r:graph) {
        assert((cin>>r.d) && 0<=r.d && r.d<=5);
        for(int a=0;a<r.d;a++) {
            int& j=r.child[a];
            assert((cin>>j) && 0<=j && j<n);
        }
    }
    cin>>ws;
    assert(cin.eof());
    double tilt[9];
    Int num[9]={1},den[9]={1};
    for(int l=0;l<=8;l++) {
        tilt[l]=pow(.96,l);
        if(l) {
            num[l]=24*num[l-1];
            den[l]=25*den[l-1];
        }
    }
    vector<Value<double>> x(n),y(n);
    for(auto& a:x) a.fill(1);
    for(int r=0;r<38;r++) {
        double mx=0;
        #pragma omp parallel for reduction(max:mx)
        for(int i=0;i<n;i++) {
            auto h=maxima(graph[i],x);
            for(int d=0;d<=graph[i].d;d++) {
                double best=0;
                for(int k=0;k<=5*d;k++)
                    best=max(best,h[d][k]*tilt[lower(d,k)]);
                y[i][d]=best*(cap[d]/1.e7);
                mx=max(mx,y[i][d]);
            }
        }
        for(auto& a:y) for(double& z:a) z=z/mx+1e-10;
        x.swap(y);
    }
    vector<Value<Int>> w(n);
    for(int i=0;i<n;i++) for(int d=0;d<=graph[i].d;d++) {
        assert(0<x[i][d] && x[i][d]<2);
        w[i][d]=llround(scale*x[i][d]);
        assert(w[i][d]>0 && w[i][d]<=2*scale);
    }
    Int tests=0;
    for(int i=0;i<n;i++) {
        auto h=maxima(graph[i],w);
        for(int d=0;d<=graph[i].d;d++) for(int k=0;k<=5*d;k++) {
            if(h[d][k]<0) continue;
            int l=lower(d,k);
            assert(l<=8);
            Wide left=Wide(cap[d])*num[l]*h[d][k]*100000;
            Wide right=Wide(10000000)*den[l]*87987*w[i][d];
            assert(left<=right);
            ++tests;
        }
    }
    cout<<"squares t=24/25 Q=87987/100000 rows="<<n
        <<" reachable degree/grandchild tests="<<tests<<" PASS\n";
}
