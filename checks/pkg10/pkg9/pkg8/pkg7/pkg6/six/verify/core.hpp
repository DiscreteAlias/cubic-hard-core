#pragma once
#include<array>
#include<vector>
#include<iostream>
#include<fstream>
#include<cassert>
#include<algorithm>
#include<cstdint>
#include<bit>
#include<cmath>
#include<cstdio>
#include<string>
#include<omp.h>
using namespace std;
using U=uint64_t;using I=int64_t;using Site=array<int,3>;using Ring=array<unsigned char,8>;
struct Mass{I l,h,a,b;};struct Row{U code,m;Mass v[2];};
constexpr I unit=10000000000000000LL;
constexpr int prevsize=155846, full=prevsize+1310491;
int dist(Site x,Site y={}){int t=0;for(int i=0;i<3;i++)t+=abs(x[i]-y[i]);return t;}
template<class T>vector<T> readfile(const string&name){
 ifstream f(name,ios::ate|ios::binary); assert(f);
 size_t s=f.tellg();assert(s%sizeof(T)==0);
 f.seekg(0);vector<T> v(s/sizeof(T));f.read((char*)v.data(),s);assert(f);return v;
}
struct Tables{
 vector<Site> V;
 U bit[63],nbr[63]{},root=1ull<<62;
 int sign[63];
 array<array<U,63>,48> sym;
 vector<Row> data;
 vector<int> reverse;
 int C[63][8]{},off[8]{};
 vector<Ring> supports;
 Tables(){
 for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++)if(dist({x,y,z})>0&&dist({x,y,z})<=3)V.push_back({x,y,z});
 V.push_back({});assert(V.size()==63);
 for(int i=0;i<63;i++)bit[i]=U(1)<<i,sign[i]=dist(V[i])%2?-1:1;
 for(int i=0;i<63;i++)for(int j=0;j<63;j++)if(dist(V[i],V[j])==1)nbr[i]|=bit[j];
 Site p{0,1,2};int h=0;
 do{for(int x:{1,-1})for(int y:{1,-1})for(int z:{1,-1}){
 for(int i=0;i<=62;i++){
 auto u=V[i];Site w={x*u[p[0]],y*u[p[1]],z*u[p[2]]};
 int b=find(V.begin(),V.end(),w)-V.begin();assert(b<63);sym[h][i]=bit[b];}++h;
 }}while(next_permutation(p.begin(),p.end()));
 assert(h==48);
 for(int j=0;j<=62;j++){C[j][0]=1;if(j)for(int i=1;i<8;i++)C[j][i]=C[j-1][i-1]+C[j-1][i];}
 for(int i=1;i<8;i++)off[i]=off[i-1]+C[62][i-1];
 }
 U image(U s,int k)const{U t=0;for(;s;s&=s-1)t|=sym[k][countr_zero(s)];return t;}
 int rank(U v)const{
 int b=0,z=0;for(;v;v&=v-1)z+=C[countr_zero(v)][++b];
 return off[b]+z;
 }
 void load(string name){
 supports=readfile<Ring>("scratch/rep.bin");
 auto six=readfile<array<int,7>>("../pkg5/five/verify/rep.bin");
 data=readfile<Row>("scratch/"+name+".bin");
 auto more=readfile<array<Mass,2>>("scratch/"+name+".six");
 assert(data.size()==prevsize&&six.size()==more.size()&&prevsize+six.size()==full);
 data.resize(full);
 for(int i=0;i<six.size();i++){
 auto v=six[i];auto &r=data[prevsize+i];
 for(int j=0;j<6;j++)r.code|=bit[v[j]];
 r.m=v[6];r.v[0]=more[i][0];r.v[1]=more[i][1];}
 reverse.assign(off[7],-1);
 #pragma omp parallel for schedule(static)
 for(int i=0;i<full;i++){
 auto r=data[i];int sum=0;
 for(int j=0;j<48;j++){
 int t=rank(image(r.code,j));auto &k=reverse[t];
 if(k<0)k=i,sum++;else assert(k==i);
 }
 assert(sum==r.m);}
 assert(find(reverse.begin(),reverse.end(),-1)==reverse.end());
 cerr<<"ready "<<supports.size()<<" supports, "<<reverse.size()<<" lookup entries"<<endl;
 }
 struct Meta{U mask[128],blocked[128];int id[128];};
 void index(Ring a,Meta& z)const{
 z.mask[0]=z.blocked[0]=0;int rk[128]{};z.id[0]=0;
 for(int h=0;h<7;h++){
 int x=a[h],b=1<<h;
 for(int i=0;i<b;i++){
 z.mask[b+i]=z.mask[i]|bit[x];z.blocked[b+i]=z.blocked[i]|nbr[x];
 rk[b+i]=rk[i]+C[x][1+popcount((unsigned)i)];}}
 for(unsigned i=0;i<127;i++)z.id[i]=reverse[off[popcount(i)]+rk[i]];
 }
};

