#include "transfer.hpp"
#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
using P=array<int,3>;
int R,n; vector<P>S;map<P,int> indexof;
int ntrans;
U T[60][8][256];
void init(){
 for(int r=1;r<=R;r++)for(int i=-r;i<=r;i++)for(int j=-r;j<=r;j++)for(int k=-r;k<=r;k++)if(abs(i)+abs(j)+abs(k)==r){
  P p={i,j,k}; indexof[p]=S.size(); S.push_back(p);
 }
 n=S.size();assert(n<=63);P a={0,1,2};
 for(int k=0;k<6;k++){
  for(int i=0;i<=n;i++){P p={};if(i<n)p=S[i];for(int j=0;j<3;j++)p[j]-=S[k][j]; if(indexof.count(p))T[k][i/8][1<<(i%8)]=1ULL<<indexof[p];}
 }
 ntrans=6;
 do{
  for(int m=0;m<8;m++){
   for(int i=0;i<=n;i++){P p={};if(i<n)for(int j=0;j<3;j++)p[j]=(m>>j&1?-1:1)*S[i][a[j]]; if(indexof.count(p))T[ntrans][i/8][1<<(i%8)]=1ULL<<indexof[p];}
   ntrans++;
  }
 }while(next_permutation(a.begin(),a.end()));
 for(int k=0;k<ntrans;k++)for(int i=0;i<8;i++)for(int j=1;j<256;j++)T[k][i][j]=T[k][i][j&-j]|T[k][i][j&(j-1)];
}
inline U transform(int k,U x){ auto t=T[k]; return t[0][x&255]|t[1][x>>8&255]|t[2][x>>16&255]|t[3][x>>24&255]|t[4][x>>32&255]|t[5][x>>40&255]|t[6][x>>48&255]|t[7][x>>56]; }
inline U canon(U x){U y=x;for(int k=7;k<ntrans;k++) y=min(y,transform(k,x)); return y;}
vector<U> states;
unordered_map<U,int>ID;
int insertstate(U x){auto it=ID.find(x);if(it!=ID.end())return it->second; x=canon(x);auto [jt,flag]=ID.emplace(x,states.size());if(flag)states.push_back(x); return jt->second;}
// Any translation-invariant positive weight on the radius-three region
// must work in particular for its completions with shell four full.
struct Moves{vector<int> dest;int active;};
int main(){
 R=3;init();assert(n==62);
 vector<Moves> M;
 insertstate(0);
 uint64_t choices=0;
 for(size_t i=0;i<states.size();i++) {
    U h=states[i];
    int bits=(~h)&63;
    Moves moves;moves.active=bits;
    for(int y=(-bits)&bits;y;y=(y-bits)&bits){
        U gone=h|(U(1)<<n)|U(bits^y);
        for(int j=0;j<6;j++)if((y>>j)&1){
           moves.dest.push_back(insertstate(transform(j,gone)));choices++;
        }
    }
    M.push_back(move(moves));
 }
 int m=states.size();cout<<"types "<<m<<" ordered subset moves "<<choices<<endl;
 vector<mpz_class> occ(m),tot(m);
 #pragma omp parallel for schedule(dynamic,8)
 for(int i=0;i<m;i++){
    set<p> H;
    for(int j=0;j<n;j++) if((states[i]>>j)&1)H.insert({S[j][0],S[j][1],S[j][2]});
    tot[i]=count_is(4,H);H.insert({0,0,0});
    occ[i]=tot[i]-count_is(4,H);
    assert(0<occ[i] && occ[i]<tot[i]);
    if(i%2000==0)cerr<<"computed "<<i<<" cpu "<<clock()*1./CLOCKS_PER_SEC<<endl;
 }
 using I=long;
 auto opt=[&](const Moves& moves,const vector<I>& w){
    I v[64]{};int bits=moves.active;
    size_t k=0;
    for(int y=(-bits)&bits;y;y=(y-bits)&bits){
       v[y]=1000000000000L;
       for(int j=0;j<6;j++)if(y>>j&1){
          int c=moves.dest.at(k++);
          v[y]=min(v[y],v[y^(1<<j)]+w[c]);
       }
    }
    assert(k==moves.dest.size());return v[bits];
 };
 vector<I>w(m,1000000000),v(m);
 for(int pass=0;pass<50;pass++){
    vector<double> f(m);double mx=0;
    for(int i=0;i<m;i++){
       f[i]=occ[i].get_d()/tot[i].get_d()*opt(M[i],w);
       mx=max(mx,f[i]);
    }
    for(int i=0;i<m;i++)w[i]=llround(1e9*f[i]/mx);
 }
 mpq_class low(10);
 int live=0;
 ofstream table("local3.tsv");for(int i=0;i<m;i++)table<<states[i]<<" "<<occ[i]<<" "<<tot[i]<<" "<<w[i]<<"\n"; table.close();assert(table);
 for(int i=0;i<m;i++){
    assert(0<=w[i] && w[i]<=1000000000);
    auto t=opt(M[i],w);
    assert(occ[i]*t>=tot[i]*w[i]);
    if(w[i]){
        mpq_class a(occ[i]*t,tot[i]*w[i]);a.canonicalize();low=min(low,a);live++;
    }
 }
 cout<<"nonzero "<<live<<" least factor "<<setprecision(12)<<low.get_d()<<" exact "<<low<<endl;
 assert(live>0&&low>=1);
 cout<<"NO RADIUS-THREE LOCAL POTENTIAL VERIFIED"<<endl;
}
