// Optional heuristic for witness.py. Every accepted example is rechecked
// independently using exact integers. This search gives no upper bound.
// g++ -std=c++17 -O3 -march=native search.cpp -o propose
// ./propose 3 300       # seed, restarts, optional required U bits
// Output fields: omitted R index, U W H, score V p, five child
// probabilities, two shell-five indices (zero means absent).
// Coordinates for R, U, W, H and shell five are printed to stderr.
#include <cstdlib>
#include <array>
#include <vector>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <random>
using namespace std;
using Pt=array<int,3>;
using V=vector<Pt>;
int dist(Pt a, Pt b={}) {return abs(a[0]-b[0])+abs(a[1]-b[1])+abs(a[2]-b[2]);}
int mask(Pt x,const V &v){
 int m=0;for(int i=0;i<(int)v.size();i++) if(dist(x,v[i])==1)m|=1<<i;return m;
}
V T5; int n5[128]; V D={{0,-2,0},{1,-1,0},{-1,-1,0},{0,-1,-1},{0,-1,1}},R,U,W,H,B;
int wb[4096],ex[4096],zq[4096],rb[4096],Q,db[8192],ub[8192],hb[8192],hw[32];
using A=array<double,8>;
A tab[2][32];
struct G{int h,u,w,t,f1,f2;};
struct S {double c,V,p;double pi[5];};
S calc(G g) {
 double a[8]={};
 double rtab[128][2]={};
 // Only the seven sites B in R touch U. Group R by their occupations
 // and by availability of Z, then sum over subsets of available B.
 int r0=4095^(1<<g.h);
 for(int r=r0;;r=(r-1)&r0){
   rtab[rb[r]][zq[r]]+=double(1u<<(ex[r]+__builtin_popcount(g.w&~wb[r])));
   if(!r)break;
 }
 for(int i=1;i<128;i*=2)
   for(int j=0;j<128;j+=2*i)for(int k=j;k<j+i;k++)
    for(int l=0;l<2;l++)rtab[k+i][l]+=rtab[k][l];
 for(int u=g.u;;u=(u-1)&g.u){
   int j=db[u];auto rr=rtab[ub[u]];
   int h=g.t&~hb[u];int j1=h&~n5[g.f1],j2=h&~n5[g.f2];
   auto p=[](int v){return 1u<<__builtin_popcount(v);};
   // Either unused shell-five slot doubles all counts, leaving ratios fixed.
   double t=p(h)+p(j1)+p(j2)+p(j1&j2);
   for(int i=0;i<8;i++)a[i]+=t*(rr[0]*tab[0][j][i]+rr[1]*tab[1][j][i]);
   if(!u)break;
 }
 S s{};
 s.V=-200206.+(994072.*a[6]-483356.*a[7])/(a[0]+a[5]);
 s.p=double(a[5])/(a[0]+a[5]);
 for(int i=0;i<5;i++) {
   s.pi[i]=1.-double(a[i+1])/a[i];
   s.c+=s.p*s.pi[i];
 }
 return s;
}
void setup(){
 for(int a=-2;a<=2;a++)for(int b=-2;b<=2;b++)for(int c=-2;c<=2;c++){
    Pt p{a,b,c};if(dist(p)==2&&a!=-2&&find(D.begin(),D.end(),p)==D.end())R.push_back(p);
 }
 for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)for(int c=-3;c<=3;c++){
    Pt p{a,b,c};if(dist(p)!=3) continue;
    if(mask(p,D))U.push_back(p);else if(mask(p,R))W.push_back(p);
 }
 for(auto p:R)if(mask(p,U))B.push_back(p);
 for(int a=-4;a<=4;a++)for(int b=-4;b<=4;b++)for(int c=-4;c<=4;c++){
    Pt p{a,b,c};if(dist(p)!=4||!mask(p,U))continue;
    hw[H.size()]=mask(p,W);H.push_back(p);
 }
 assert(R.size()==12&&U.size()==13&&W.size()==24&&H.size()==25&&B.size()==7);
 T5.push_back({});
 for(int a=-5;a<=5;a++)for(int b=-5;b<=5;b++)for(int c=-5;c<=5;c++){
 Pt p{a,b,c};if(dist(p)!=5||!mask(p,H))continue;n5[T5.size()]=mask(p,H);T5.push_back(p);
 }
 for(auto v:{R,U,W,H,T5}){int i=0;for(auto p:v)cerr<<i++<<": "<<p[0]<<","<<p[1]<<","<<p[2]<<" | ";cerr<<"\n";}
 Pt y{0,1,0},z{0,0,1};
 int Y=mask(y,R), Z=mask(z,R); Q=mask(z,D);
 for(int r=0;r<4096;r++){
   ex[r]=!(Y&r); zq[r]=!(Z&r);
   if(r){int t=r&(r-1);auto p=R[__builtin_ctz(r)];wb[r]=wb[t]|mask(p,W);
     rb[r]=rb[t];auto it=find(B.begin(),B.end(),p);if(it!=B.end())rb[r]|=1<<(it-B.begin());}
 }
 ub[0]=127;
 for(int u=1;u<8192;u++){
   auto v=U[__builtin_ctz(u)];int t=u&(u-1);
   db[u]=db[t]|mask(v,D);ub[u]=ub[t]&~mask(v,B);hb[u]=hb[t]|mask(v,H);
 }
 for(int m=0;m<32;m++){
   for(int d=0;d<32;d++) if(!(d&m))for(int q=0;q<2;q++){
     int t=1<<(q&&!(Q&m));
     auto &a=tab[q][d];
     // Prefix masks for the ordered exits 2,0,4,3,1.
     int prefix[]={0,4,5,21,29,31};for(int j=0;j<=5;j++) if(!(m&prefix[j]))a[j]+=t;
     if(m&2)a[6]+=t;
     if(m&8)a[7]+=t;
   }
 }
}
double best=0.;
void logsol(G g,S s){
 if(s.V<0||s.c<=best)return;
 best=s.c;
 cout<<g.h<<" "<<g.u<<" "<<g.w<<" "<<g.t<<" "<<fixed<<setprecision(12)<<s.c<<" "<<s.V<<" "<<s.p;for(auto v:s.pi)cout<<" "<<v;
 cout<<" "<<g.f1<<" "<<g.f2<<endl;
}
// Restrict proposals to H and W sets with no edges between them.
void fix(G &g,int required){
 g.u|=required;
 g.t&=hb[g.u];
 for(int i=g.t;i;i&=i-1)g.w&=~hw[__builtin_ctz(i)];
}
int main(int argc,char**argv) {
 setup();
 mt19937 rng(argc>1?atoi(argv[1]):42);
 int n=argc>2?atoi(argv[2]):100;
 int required=argc>3?atoi(argv[3]):0;
 if(required<0 || required>=8192 || n<1) return 2;
 if(required<0 || required>=8192 || n<0)return 2;
 for(int run=0;run<n;run++) {
   // Two starting masks came from a preliminary shell-four search.
   // Every third restart uses fresh random masks.
   G g{int(rng()%12),int(rng()%8192),int(rng()%(1<<24)),int(rng()%(1<<25))};
   if(run%3==0)g={3,4078,9249835,8823808};else if(run%3==1)g={3,8191,350665,29786712};
   fix(g,required);S s=calc(g);logsol(g,s);
   for(int z=0;z<1800;z++){
     G next=g;
     int m=1+(rng()%100<20)+(rng()%100<10);
     while(m-->0){
       int j=rng()%83;
       if(j<18)next.u^=1<<(rng()%13);else if(j<42) next.w^=1<<(j-18);else if(j<50)next.h=rng()%12;else if(j<75)next.t^=1<<(j-50);
       else{
         int a=rng()%T5.size();
         if(next.t)while(a&&!(n5[a]&next.t))a=rng()%T5.size();
         if(a==next.f1||a==next.f2)a=0;
         (j<79?next.f1:next.f2)=a;
       }
     }
     fix(next,required);
     S t=calc(next);logsol(next,t);
     double temp=(run%3==2?.003:.00015)*exp(-z*.004);
     auto val=[](S s){return s.c+min(0.,s.V*1e-7);};
     if(val(t)>=val(s)||exp((val(t)-val(s))/temp)>double(rng())/rng.max()) {s=t;g=next;}
   }
 }
}
