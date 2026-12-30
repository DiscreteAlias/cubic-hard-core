// Exact conditional optimization on the two turns after a straight step.
#ifdef NDEBUG
#error Assertions must be active.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Pt = array<int,3>;
using Sites = vector<Pt>;
using I = int64_t;
constexpr int H = 8192, G = 4096;
struct Counts {
    I n=0, d=0;
    void operator+=(Counts y){ n+=y.n; d+=y.d; }
    bool operator<(Counts y) const { return __int128(n)*y.d < __int128(y.n)*d; }
};

int norm(Pt p, Pt q = {0,0,0}){
    return abs(p[0]-q[0])+abs(p[1]-q[1])+abs(p[2]-q[2]);
}
int near(Pt p, const Sites& s){
    int m=0;
    for(int i=0;i<int(s.size());i++) if(norm(p,s[i])==1) m |= 1<<i;
    return m;
}

void zeta(Counts* f,int n){
    for(int k=1;k<n;k*=2)
        for(int b=0;b<n;b+=2*k)
            for(int i=b;i<b+k;i++) f[i+k]+=f[i];
}

void optimize(int turn){
    // Points are in the source frame. D uses the child symbol order.
    int y = turn==1 ? 1 : -1;
    Sites D={{0,2*y,0},{1,y,0},{-1,y,0},{0,y,-1},{0,y,1}};
    Sites R,U,W;
    for(int x=-2;x<=2;x++) for(int j=-2;j<=2;j++) for(int z=-2;z<=2;z++){
        Pt p{x,j,z};
        if(norm(p)==2 && x!=-2 && find(D.begin(),D.end(),p)==D.end()) R.push_back(p);
    }
    for(int x=-3;x<=3;x++) for(int j=-3;j<=3;j++) for(int z=-3;z<=3;z++){
        Pt p{x,j,z};
        if(norm(p)!=3) continue;
        if(near(p,D)) U.push_back(p);
        else if(near(p,R)) W.push_back(p);
    }
    assert(R.size()==12 && U.size()==13 && W.size()==24);
    vector<int> db(H),rb(H);
    for(int i=1;i<H;i++){
        Pt v=U[__builtin_ctz(i)];
        db[i]=db[i&(i-1)] | near(v,D);
        rb[i]=rb[i&(i-1)] | near(v,R);
    }
    vector<int> wb(1<<24);
    for(int j=0;j<24;j++){
        int m=near(W[j],R);
        for(int i=0;i<(1<<j);i++) wb[i+(1<<j)]=wb[i]|m;
    }
    // Sum the center and its five neighbors for each blocked mask.
    Counts star[32];
    for(int block=0;block<32;block++){
        for(int m=0;m<32;m++) if(!(m&block)){
            int v=turn==1 ?
                -174476-602664*bool(m&4)+607393*bool(m&16)-267370*((m&9)==9) :
                -200206+994072*bool(m&2)-483356*bool(m&8);
            int k=(m==0?2:1);
            star[block]+=Counts{k*v,k};
        }
    }
    // After exit 1 only the child center survives from the first shell.
    // After exit 2 the choices also include Y and Z.
    int cases = turn==1 ? 1 : 4;
    int dropD[4]={},dropR[4]={};
    for(int j=1;j<cases;j++){
        for(int k=0;k<2;k++) if(j>>k&1){
            Pt p=k==0 ? Pt{0,1,0} : Pt{0,0,1};
            dropD[j]|=near(p,D);
            dropR[j]|=near(p,R);
        }
    }
    // Rows indexed by available R, columns by available U.
    vector<Counts> table(G*H);
    for(int r=0;r<G;r++){
        Counts* row=&table[r*H];
        for(int f=0;f<H;f++) for(int j=0;j<cases;j++){
            I k=I(1)<<__builtin_popcount(r & ~(rb[f]|dropR[j]));
            Counts v=star[db[f]|dropD[j]];
            row[f]+=Counts{k*v.n,k*v.d};
        }
        zeta(row,H);
    }
    cout<<"turn "<<turn<<endl;
    vector<Counts> data(1<<24);
    // Include the full case (h=12) for comparison.
    for(int h=0;h<=12;h++){
        int a=(G-1)&~(1<<h);
        vector<Counts> upper(H,{-2000000,1});
        for(int r=a;;r=(r-1)&a){
            for(int u=0;u<H;u++) upper[u]=max(upper[u],table[r*H+u]);
            if(!r)break;
        }
        vector<int> order(H);
        iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int i,int j){return upper[j]<upper[i];});
        Counts best{-2000000,1};
        int count=0,bu=-1,bt=-1;
        for(int u:order){
            if(!(best<upper[u])) break;
            ++count;
            // Bound every partial sum before signed 64-bit addition.
            Counts small[G];
            for(int r=a;;r=(r-1)&a){
                Counts v=table[r*H+u];
                assert(v.d>0 && v.d<(I(1)<<39) && abs(v.n)<(I(1)<<39));
                small[r]=v;
                if(!r)break;
            }
            for(int i=0;i<(1<<24);i++) data[i]=small[a & ~wb[i]];
            zeta(data.data(),1<<24);
            for(int i=0;i<(1<<24);i++) if(best<data[i]){
                best=data[i]; bu=u; bt=i;
            }
        }
        assert(best.n>0);
        I g=gcd(best.n,best.d);
        cout<<h;
        if(h<12)for(int j:R[h])cout<<" "<<j;
        else cout<<" 0 0 0";
        cout<<" "<<best.n/g<<" "<<best.d/g<<" "<<bu<<" "<<bt<<" "<<count<<endl;
    }
}
int main(){
    optimize(1);
    optimize(2);
}
