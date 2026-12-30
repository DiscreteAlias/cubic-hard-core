// A read-only sweep is mandatory after all integer adjustments.
#ifdef NDEBUG
#error Assertions must be active.
#endif
#include <algorithm>
#include <array>
#include <iostream>
#include <cassert>
#include <fstream>
#include <cstdint>
#include <vector>
#include <string>
using namespace std;
using I=int64_t;
constexpr int K=36, M=9, S=694, U=100000000;
using Line=array<I,K>;
int main(int argc, char** argv){
    string test=argc==2?argv[1]:"";
    bool turns=test=="--turns";
    bool drop=turns || test=="--drop";
    assert(argc==1 || (argc==2 && drop));
    const I Q=turns?9994:drop?9984:9970;
    const I inverse=drop?100:10;
    int n;cin>>n;assert(cin);
    assert(n==29255);
    vector<vector<int>>ch(n);vector<int> lab(n);
    for(int i=0;i<n;i++){
        int d;cin>>lab[i]>>d;assert(cin&&0<=d&&d<=5&&lab[i]>=0&&lab[i]<5);
        ch[i].resize(d);
        for(int&k:ch[i]){cin>>k;assert(cin&&k>=0&&k<n);}
    }
    vector<Line>x(n*2);
    ifstream in("proposal.txt");
    for(auto& r:x)for(I& v:r){
        in>>v;
        assert(in&&-2*U<=v&&v<=2*U);
    }
    ifstream grid("grid.txt");
    I p[S+1],t[S+1];
    for(int j=0;j<=S;j++){
        grid>>p[j]>>t[j];
        assert(grid&&0<p[j]&&p[j]<=U&&0<t[j]&&t[j]<U);
    }
    vector<bool>changed(n,true);
    bool strict=false;
    for(int trial=0;trial<80;trial++){
        vector<bool> next(n);
        int num=0;
        I loss=-I(U)*10000;
        for(int i=0;i<n;i++){
            if(trial&&!strict){
                bool active=false;for(int c:ch[i])active|=changed[c];
                if(!active)continue;
            }
            for(int f=0;f<2;f++)for(I v:x[2*i+f])assert(-2*U<=v&&v<=2*U);
            int l=lab[i],D=ch[i].size();
            bool high3=true;
            for(int v:ch[i])if((l==1&&lab[v]==0)||(l==3&&lab[v]==3))high3=false;
            Line B[3];for(auto&r:B)r.fill(-20LL*U);
            bool present[3]={};
            // c=0 neutral, c=1 low, c=2 high. Include every nonempty subset.
            for(int mask=1;mask<(1<<D);mask++){
                int d=__builtin_popcount(mask);
                int c=0;
                if(d==4&&l!=0)c=1;
                if(d<=2||(d==3&&high3)||(d==4&&l==0))c=2;
                if(c==2 && ((drop && d==4) || (turns && l==0))) c=0;
                present[c]=true;
                Line sum{};
                for(int j=0;j<D;j++)if(mask&(1<<j)){
                    auto &r=x[2*ch[i][j]+(c==1)];
                    for(int k=0;k<K;k++)sum[k]+=r[k];
                }
                for(int k=0;k<K;k++)B[c][k]=max(B[c][k],sum[k]);
            }
            // Hold each selected slope fixed over the entire cell.
            I a[2][S+1]={};
            for(int c=0;c<3;c++)if(present[c]){
                int k=K-1;
                for(int j=0;j<S;j++){
                    while(k&&B[c][k-1]-B[c][k]<=31250*(2*j+1))--k;
                    for(int e=j;e<=j+1;e++){
                        I b=B[c][k]+62500*(k-M)*e;
                        a[0][e]=max(a[0][e],b);
                        a[1][e]=max(a[1][e],c==2?(b+inverse-1)/inverse:b);
                    }
                }
            }
            for(int f=0;f<2;f++){
                Line &r=x[2*i+f],save=r;
                for(int j=0;j<=S;j++){
                    // Test every parent slope with t rounded against its sign.
                    I v=(p[j]*a[f][j]+U-1)/U+800;
                    I lo=I(100)*U;
                    for(I k=0;k<K;k++)lo=min(lo,8*r[k]+(k-M)*(t[j]+(k<M?2:0)));
                    I deficit=80000*v-Q*lo;
                    loss=max(loss,deficit);
                    if(!strict&&deficit>0){
                        I need=(80000*v+Q-1)/Q+16;
                        for(I k=0;k<K;k++)
                            r[k]=max(r[k],(need-(k-M)*(t[j]+(k<M?2:0))+7)/8);
                    }
                }
                for(I v:r)assert(-2*U<=v&&v<=2*U);
                if(r!=save)next[i]=true;
            }
            num+=next[i];
        }
        if(strict){
            cerr<<"strict states "<<n*2<<" cells "<<2LL*n*S<<" Q "<<Q<<" deficit "<<loss<<endl;
            assert(num==0 && loss<=0);
            for(const auto& r:x){
                for(I v:r)cout<<v<<' ';
                cout<<'\n';
            }
            cout.flush();
            assert(cout);
            return 0;
        }
        cerr<<trial<<" changed "<<num<<" deficit "<<loss<<endl;
        strict=num==0;changed.swap(next);
    }
    assert(false);
}
