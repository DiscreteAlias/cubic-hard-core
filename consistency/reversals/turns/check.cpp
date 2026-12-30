// The final sweep reads the entire table without modifying it.
#ifdef NDEBUG
#error assertions required
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using I=int64_t;
constexpr int K=71,M=18,S=694;
constexpr I U=100000000, Q=9994; // Q / 10000
template<class T> T sentinel(){return -100*U;}
I scaled(I a,int k){
    assert(0<a && a<=2*U);
    return (a+39)/40+I(M-k)*(k<M?4337500:187500);
}
#include "refine.h"

struct Grid {I p[S+1],t[S+1];};

// Choose a bound on each cell and use it at both endpoints.
void endpoints(const Line<I>& w,I a[]){
    if(w.x[0]==sentinel<I>())return;
    int k=K-1;
    for(int j=0;j<S;j++){
        while(k && w.x[k-1]-w.x[k]<=15625*(2*j+1))--k;
        for(int l=j;l<=j+1;l++)
            a[l]=max(a[l],w.x[k]+I(31250)*(k-M)*l);
    }
}

I test(const Grid& grid,const StateRow& row,const StateRow* data,
       const Heights<I>* h,Heights<I>& fixed,bool strict){
    Line<I> W[F+1];
    lines(row,data,h,W);
    I shared[S+1]={};
    endpoints(W[0],shared);
    I deficit=-U*1000000;
    for(int f=0;f<F;f++){
        I a[S+1]={};
        endpoints(W[f+1],a);
        auto& repair=fixed.f[f].x;
        auto& v=h[&row-data].f[f].x;
        int hull[K],n=0;
        for(int k=0;k<K;k++){
            while(n>=2){
                int l=hull[n-2],r=hull[n-1];
                if((v[r]-v[l])*(k-r)<(v[k]-v[r])*(r-l))break;
                --n;
            }
            hull[n++]=k;
        }
        int z=0;
        for(int j=0;j<=S;j++){
            I p=grid.p[j],t=grid.t[j],w=max(shared[j],a[j]);
            assert(w<=23*U);
            I upper=(p*w+U-1)/U+800;
            auto line=[&](int k){return v[k]*16+(k-M)*t;};
            while(z+1<n && line(hull[z+1])<=line(hull[z]))z++;
            I lower=line(hull[z])-36;
            I gap=160000*upper-Q*lower;
            deficit=max(deficit,gap);
            if(!strict && gap>0){
                I goal=(160000*upper+Q-1)/Q+64;
                for(int k=0;k<K;k++)
                    repair[k]=max(repair[k],(goal-(k-M)*t+15)/16);
            }
        }
    }
    return deficit;
}

int main(){
    int n;
    cin>>n;
    assert(cin && n==359225);
    ifstream file("proposal.bin",ios::binary),g("grid.txt");
    Grid grid;
    for(int j=0;j<=S;j++){
        I &p=grid.p[j],&t=grid.t[j];
        g>>p>>t;
        assert(g && p>0 && p<=U && t>0 && t<U && (!j || t<grid.t[j-1]));
    }
    vector<StateRow> data(n);
    vector<Heights<I>> x(n),y(n);
    I masks=0;
    for(int i=0;i<n;i++){
        auto&r=data[i];
        cin>>r.l>>r.d;
        assert(cin && r.l>=0 && r.l<5 && r.d>=0 && r.d<=5);
        masks+=(1<<r.d)-1;
        for(int j=0;j<r.d;j++){
            cin>>r.child[j];
            assert(cin && r.child[j]>=0 && r.child[j]<n);
        }
        for(auto&z:x[i].f){
            int32_t tmp[K];
            file.read(reinterpret_cast<char*>(tmp),sizeof(tmp));
            assert(file);
            copy(tmp,tmp+K,z.x);
        }
    }
    for(const auto&r:data){
        int seen=0;
        for(int j=0;j<r.d;j++){
            int b=1<<data[r.child[j]].l;
            assert(!(seen&b));
            seen|=b;
        }
    }
    string tail;
    assert(!(cin>>tail) && !(g>>tail) && file.peek()==EOF);
    vector<char> changed(n,1);
    bool strict=false;
    for(int it=0;it<30;it++){
        int count=0;
        I loss=-U*1000000;
        vector<char> next(n,0);
        #pragma omp parallel for
        for(int i=0;i<n;i++)
            for(const auto&z:x[i].f)for(I a:z.x)
                assert(-2*U<=a && a<=2*U && z.x[M]>0);
        #pragma omp parallel for reduction(+:count) reduction(max:loss)
        for(int i=0;i<n;i++){
            const auto& r=data[i];
            y[i]=x[i];
            if(!strict && it){
                bool active=false;
                for(int j=0;j<r.d;j++)active|=changed[r.child[j]];
                if(!active)continue;
            }
            I gap=test(grid,r,data.data(),x.data(),y[i],strict);
            loss=max(loss,gap);
            if(gap>0){count++;next[i]=1;}
        }
        if(strict){
            assert(!count && loss<=0);
            // The two small cores have incoming 3 and exits 0,2,3,4.
            // Linearity in t suffices to bound the whole closed interval.
            int sources=0,wide=0;
            I minimum=100*U,peak=0,second=-100*U,slack=100*U;
            for(int i=0;i<n;i++){
                auto& r=data[i];
                int mask=0;
                for(int j=0;j<r.d;j++)mask|=1<<data[r.child[j]].l;
                bool eligible=r.l==3 && (mask&29)==29;
                sources+=eligible;
                bool four=r.l!=0 && r.d>=4;
                wide+=four;
                for(const auto& z:x[i].f){
                    peak=max(peak,z.x[M]);
                    second=max(second,z.x[32]);
                    if(eligible)for(int k=0;k<K;k++)for(I t:{13000000,15000000})
                        minimum=min(minimum,16*z.x[k]+(k-M)*t);
                    // Lower line 0.85 t - 0.024 on [0.060,0.096].
                    if(four)for(int k=0;k<K;k++)for(I t:{6000000,9600000})
                        slack=min(slack,16*z.x[k]+(k-M)*t-16*(85*t/100-2400000));
                }
            }
            assert(sources==22430 && minimum>=16*10000000 && peak<=65000000);
            cout<<"Core rows "<<sources<<" lower "<<minimum<<"/1600000000"
                <<" global upper "<<peak<<"/100000000"<<endl;
            assert(wide==166913 && slack>=0 && second<=40000000);
            cout<<"Four-child candidates "<<wide<<" slack "<<slack<<"/1600000000"
                <<" line 32 intercept "<<second<<"/100000000"<<endl;
            // Example in single.md, with zero-based walk rows.
            auto step_to=[&](int i,int l){
                const auto& r=data[i];
                for(int j=0;j<r.d;j++)
                    if(data[r.child[j]].l==l)return r.child[j];
                return -1;
            };
            int v=0;
            assert(data[v].l==0);
            for(char c:string("10103404143")){
                v=step_to(v,c-'0');
                assert(v>=0);
            }
            assert(v==228934 && data[v].d==4 && step_to(v,2)<0);
            int i=step_to(v,3),f=flag(3,3,2);
            assert(i==11788 && data[i].d==1 && f==3 && (marked[f]&16));
            int corner=step_to(i,4);
            assert(corner==9429);
            I arm=x[i].f[f].x[M],floor=100*U;
            for(int k=0;k<K;k++)for(I t:{22000000,29000000})
                floor=min(floor,16*x[corner].f[0].x[k]+(k-M)*t);
            assert(arm<=560000 && floor>=16*41000000 && 3*floor>30*7*16*arm);
            cout<<"Singleton ceiling "<<arm<<"/100000000 corner floor "
                <<floor<<"/1600000000"<<endl;
            cout<<"Walk rows "<<n<<" nonempty subsets "<<masks<<'\n'
                <<"Flags "<<F<<" cells "<<I(n)*F*S<<" max deficit "<<loss<<'\n'
                <<"beta=1/40 Q="<<Q<<"/10000 PASS"<<endl;
            return 0;
        }
        cerr<<"sweep "<<it<<" failing rows "<<count<<" deficit "<<loss<<endl;
        strict=!count;
        changed.swap(next);
        x.swap(y);
    }
    assert(false);
}
