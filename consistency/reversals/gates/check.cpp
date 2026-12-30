// All tests of the proposed slopes and intercepts use only integers.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
using I=int64_t;
constexpr int K=48, M=13, L=694;
constexpr I unit=100000000, q=10100; // Q=q/10000
using Table=array<I,K>;

int main() {
    ifstream grid("grid.txt"),in("weights.txt");
    I pu[L+1],tl[L+1];
    for(int j=0;j<=L;++j) {
        grid>>pu[j]>>tl[j];
        assert(grid && pu[j]>0 && pu[j]<=unit && tl[j]>0 && tl[j]<unit);
        if(j) assert(tl[j-1]>tl[j]);
    }
    int n;
    cin>>n;
    assert(cin && n==359222);
    vector<vector<int>> edge(n);
    vector<Table> x(n);
    for(int i=0;i<n;++i) {
        int d;
        cin>>d;
        assert(cin && 0<=d && d<=5);
        edge[i].resize(d);
        for(int &k:edge[i]) { cin>>k; assert(cin && 0<=k && k<n); }
        for(I &a:x[i]) { in>>a; assert(in && -2*unit<=a && a<=2*unit); }
    }
    int extra;
    assert(!(cin>>extra) && !(in>>extra));
    vector<int> changed(n);
    bool strict=false;
    for(int round=0;round<80;++round) {
        vector<int> next(n);
        int count=0;
        I minfull=unit, maxheight=0, maxline=-unit, deficit=-unit*10000;
        for(int i=0;i<n;++i) {
            if(round>0 && !strict) {
                bool active=false;
                for(int k:edge[i]) if(changed[k]) active=true;
                if(!active) continue;
            }
            for(I v:x[i]) assert(-2*unit<=v && v<=2*unit);
            Table A={},B={},small,repair=x[i];
            small.fill(2*unit);
            bool full=edge[i].size()==5;
            for(int k:edge[i]) {
                if(edge[k].size()!=5) full=false;
                for(int j=0;j<K;++j) {
                    A[j]+=x[k][j];
                    I pos=max(I(0),x[k][j]);
                    B[j]+=pos;
                    small[j]=min(small[j],pos);
                }
            }
            for(int j=0;j<K;++j) B[j]-=small[j];
            if(full) {
                ++count;
                for(int j=0;j<K;++j) for(I t:{596,616})
                    minfull=min(minfull,x[i][j]+19*(j-M)*t*500);
            }
            maxheight=max(maxheight,x[i][M]);
            maxline=max(maxline,x[i][M+30]);

            // Lower convex hull of (line index, intercept), in increasing order.
            int hull[K],size=0;
            auto &r=x[i];
            for(int k=0;k<K;++k) {
                while(size>=2) {
                    int a=hull[size-2],b=hull[size-1];
                    if((r[b]-r[a])*(k-b)<(r[k]-r[b])*(b-a)) break;
                    --size;
                }
                hull[size++]=k;
            }
            int a=K-1,b=K-1,pos=0;
            I last=0;
            for(int l=0;l<=L;++l) {
                // Pick one child slope per case for the entire cell. Any works.
                I mid=23750*(2*l+1); // .095 times midpoint, scaled
                while(a>0 && A[a-1]-A[a]<=mid) --a;
                while(b>0 && B[b-1]-B[b]<=mid) --b;
                auto value=[&](int j) {
                    if(edge[i].empty()) return I(0);
                    return max({I(0), A[a]+I(47500)*(a-M)*j, B[b]+I(47500)*(b-M)*j});
                };
                I w=max(last,value(l));
                last=value(l+1);
                // p upward, curvature reserve 0.000008
                I upper=(pu[l]*w+unit-1)/unit+800;
                auto line=[&](int j) { return 200*r[j]+19*(j-M)*tl[l]; };
                while(pos+1<size && line(hull[pos+1])<=line(hull[pos])) ++pos;
                // At most two grid units of t error times 3.23.
                I lower=line(hull[pos])/200-8;
                deficit=max(deficit,10000*upper-q*lower);
                if(!strict && 10000*upper>q*lower) {
                    I target=(10000*upper+q-1)/q+16;
                    for(int j=0;j<K;++j)
                        repair[j]=max(repair[j],target-19*(j-M)*tl[l]/200);
                }
            }
            if(!strict && repair!=r) {
                next[i]=1;
                r=repair;
            }
        }
        if(!strict) {
            int repairs=std::count(next.begin(),next.end(),1);
            cerr<<"repair "<<round<<" rows "<<repairs<<endl;
            strict=repairs==0;
            changed.swap(next);
            continue;
        }
        cout<<"rows="<<n<<" full="<<count<<" cells="<<I(L)*n
            <<" minfull="<<minfull<<" maxheight="<<maxheight<<" maxline="<<maxline
            <<" deficit="<<deficit<<endl;
        assert(count>0 && minfull>=20000000 && maxheight<=66000000 && maxline<=0);
        assert(deficit<=0);
        cout<<"Uniform weight and Q="<<q<<"/10000 PASS"<<endl;
        return 0;
    }
    assert(false);
}
