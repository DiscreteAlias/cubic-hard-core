#pragma once
#include <array>
#include <vector>
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <string>
#include <fstream>
#include <iostream>
#include <set>
#include <map>
#include <numeric>
#include <tuple>
using namespace std;
using V=array<int,3>;
using M=uint64_t;
using I=int64_t;
inline M bit(int i){return M(1)<<i;}
inline int lo(M x){assert(x);return countr_zero(x);}
inline M least(M x){return x&-x;}
inline M hiOrder(int i){return bit(62-i);}
inline int tax(V v){return abs(v[0])+abs(v[1])+abs(v[2]);}
inline V add(V x,V y){return V{x[0]+y[0],x[1]+y[1],x[2]+y[2]};}
inline const M root=M(1)<<62, full=root-1, live=root*2-1;
struct Lattice{
 V pt[63];map<V,int> idx;
 M shell[4]{},adj[63]{},fixed[48]{},s[48][63]{},reversed[63][48]{};
 int act[48][63]{};
 alignas(64) M revTable[6][2048][48], adjTable[6][2048];
 vector<M> gates[63];
 Lattice(){
   vector<V> steps;
   for(int i=0;i<3;++i)for(int k:{-1,1}){V t{};t[i]=k;steps.push_back(t);}
   set<V> ball{{}};
   for(int n=0;n<3;n++){auto t=ball;for(auto p:t)for(auto d:steps)ball.insert(add(p,d));}
   assert(ball.size()==63);ball.erase(V{});int j=0;
   for(V p:ball){pt[j]=p;shell[tax(p)]|=bit(j);idx[p]=j++;}
   pt[62]={};idx[V{}]=62;shell[0]=root;
   for(int i=0;i<63;i++)for(auto d:steps){
     V t=add(pt[i],d);
     if(idx.count(t))adj[i]|=bit(idx.at(t));
     else{
       M a=0;
       for(V u:steps)if(idx.count(add(t,u)))a|=bit(idx.at(add(t,u)));
       assert(a&bit(i));gates[i].push_back(a);
     }
   }
   V p{0,1,2};int g=0;
   do{for(int f=0;f<8;f++){
      for(int i=0;i<63;i++){
         V a=pt[i],b{};
         for(int k=0;k<3;k++)b[p[k]]=(f&(1<<k)?-1:1)*a[k];
         int q=act[g][i]=idx.at(b);s[g][i]=bit(q);reversed[i][g]=hiOrder(q);
         if(q==i)fixed[g]|=bit(i);
      }
      g++;
   }}while(next_permutation(p.begin(),p.end()));
   assert(g==48&&fixed[0]==live);
   for(int k=0;k<6;k++)for(int v=1;v<1<<11;v++){
     int i=k*11+lo(v);if(i>=63)continue;
     int t=v&(v-1);adjTable[k][v]=adjTable[k][t]|adj[i];
     for(int h=0;h<48;h++)revTable[k][v][h]=revTable[k][t][h]|reversed[i][h];
   }
 }
 M walk(M x)const{
    M y=0;for(int k=0;k<6;k++,x>>=11)y|=adjTable[k][x&2047];return y;
 }
 M image(M a,int h)const{
   M y=0;for(;a;a&=a-1)y|=s[h][lo(a)];return y;
 }
 M reverse(M a)const{
    M y=0;for(int k=0;k<6;k++,a>>=11)y|=revTable[k][a&2047][0];return y;
 }
 void images(M a,M* out)const{
    for(int g=0;g<48;g++){
      M y=0,v=a;for(int k=0;k<6;k++,v>>=11)y|=revTable[k][v&2047][g];out[g]=y;
    }
 }
 M canonical(M a)const{
    alignas(64) M z[48];images(a,z);
    return reverse(*max_element(z,z+48));
 }
 M stab(M a)const{
    alignas(64) M z[48];images(a,z);
    M t=0;for(int h=0;h<48;h++){assert(z[h]<=z[0]);if(z[h]==z[0])t|=bit(h);}return t;
 }
 M cycle(int i,int h)const{
    M x=0;int j=i;do{x|=bit(j);j=act[h][j];}while(j!=i);return x;
 }
};
inline const Lattice A;
