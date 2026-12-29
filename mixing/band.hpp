// Floating-point search only. See CHECKER.md for the bounds proved separately.
#pragma once
#include <bits/stdc++.h>
#include<omp.h>
using namespace std;
struct Row{int d,ch[5];};
vector<Row>B;
#ifdef ZERO
constexpr int K=32,H=0;
constexpr double delta=.12;
#else
constexpr int K=32,H=9;
constexpr double delta=.17;
#endif
double lambda=.97770048,lambda_low=.97770048;
float leaf_v[K],adjust[K];
using V=array<float,K>;
constexpr int L=160;
float b[K],p[L+1],s[L+1],t[L+1];
int lo[6];
void setup(){
 double M=log1p(lambda);
 for(int k=0;k<K;k++){
  b[k]=delta*(k-H);leaf_v[k]=-b[k]*log1p(b[k]>0?lambda_low:lambda);
#ifdef ZERO
  adjust[k]=0;
#else
  adjust[k]=min(b[k],0.f)*log(lambda_low/lambda);
#endif
 }
 for(int i=1;i<=L;i++){
  double h=M*i/L;
  t[i]=h;s[i]=log(lambda/expm1(h));p[i]=-expm1(-h);
 }
 for(int d=0;d<=5;d++)lo[d]=max(1,int(floor(L*log1p(lambda_low/pow(1+lambda,d))/M)));
}
// For fixed intercepts, sample the lower envelope in the parent message.
// Insert approximate slope changes and maximize against all dual slopes.
template<bool sharpen>
inline void transformW(const V& a,V& d,int deg){
 int hull[K]; int top=0;
 for(int k=0;k<K;k++){
  while(top>=2){int i=hull[top-2],j=hull[top-1]; if((a[j]-a[i])*(k-j)<(a[k]-a[j])*(j-i))break;top--;}
  hull[top++]=k;
 }
 int m=0;float x[L+K+1],z[L+K+1];
 auto push=[&](float a,float b){
  while(m>=2&&(z[m-1]-z[m-2])*(a-x[m-1])<=(b-z[m-1])*(x[m-1]-x[m-2]))m--;
  x[m]=a;z[m]=b;m++;
 };
 int j=0,j0=lo[deg];
 for(int i=j0;i<=L;i++){
  float h=s[i];
  while(j+1<top&&a[hull[j+1]]+b[hull[j+1]]*h<a[hull[j]]+b[hull[j]]*h){
   int l=hull[j],r=hull[j+1];
   if(sharpen&&i>j0){
    float turn=(a[l]-a[r])/(b[r]-b[l]),u=turn-h,f=p[i],g=1.f-f;
    float tx=t[i]-u*f*(1-u*g*.5f);
    float px=f-u*f*g*(1-u*(1-2*f)*.5f);
    if(tx>x[m-1]+5e-7f&&tx<t[i]-5e-7f)push(tx,px*(a[l]+b[l]*turn));
   }
   j++;
  }
  int k=hull[j];float y=p[i]*(a[k]+b[k]*h);
  push(t[i],y);
 }
 int u=0;
 for(int k=K-1;k>=0;k--){
  while(u+1<m&&z[u+1]-b[k]*x[u+1]>z[u]-b[k]*x[u])u++;
  d[k]=max(d[k],z[u]-b[k]*x[u]);
 }
}
// Partition the possibilities into a leaf, all listed children,
// and at least one omitted child.
template<bool sharpen>
inline void step(const Row& r,const vector<V>& x,V& d){
 V yes={},hole={},small;small.fill(1e6);
 for(int k=0;k<K;k++){d[k]=leaf_v[k];yes[k]=hole[k]=adjust[k];}
 for(int j=0;j<r.d;j++){
  const auto& z=x[r.ch[j]];
  for(int k=0;k<K;k++){
   yes[k]+=z[k];float p=max(0.f,z[k]);hole[k]+=p;small[k]=min(small[k],p);
  }
 }
 if(r.d>0)transformW<sharpen>(yes,d,r.d);
 if(r.d>1){
  for(int k=0;k<K;k++)hole[k]-=small[k];
  transformW<sharpen>(hole,d,r.d-1);
 }
}
void load(const char*path){
 ifstream in(path);int n;in>>n;assert(in&&n>0);B.resize(n);
 for(auto& r:B){in>>r.d;assert(r.d>=0&&r.d<=5);
  for(int j=0;j<r.d;j++){in>>r.ch[j];assert(in&&r.ch[j]>=0&&r.ch[j]<n);}
 }
}
vector<V> search_weights(int iters){
 int N=B.size();vector<V> x(N),y(N);V init;
 for(int k=0;k<K;k++)init[k]=1.f/(1+max(0.f,b[k]))-min(0.f,b[k])*.34f;
 fill(x.begin(),x.end(),init);
 for(int it=0;it<iters;it++){
  float maxy=0,minsl=1;
  #pragma omp parallel for reduction(max:maxy) reduction(min:minsl)
  for(int i=0;i<N;i++){
   auto& d=y[i];step<true>(B[i],x,d);maxy=max(maxy,d[H]);
   for(int k=0;k<K;k++)minsl=min(minsl,x[i][k]-d[k]);
  }
  cerr<<it+1<<" max "<<setprecision(10)<<maxy<<" minsl "<<minsl<<" CPU "<<clock()/1e6<<" s"<<endl;
  if(minsl>0.000091f)break;
  float shift=1-maxy;
  #pragma omp parallel for
  for(int i=0;i<N;i++)for(int k=0;k<K;k++)y[i][k]+=shift*(.35f+.65f*max(0.f,y[i][k]));
  x.swap(y);
 }
 return x;
}
