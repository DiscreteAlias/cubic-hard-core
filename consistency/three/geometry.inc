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
