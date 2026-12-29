// Independent lexicographic construction on the 38 odd sites at distance 3.
#pragma once
#include <array>
#include <cstdint>
#include <bit>
#include <vector>
#include <cassert>
#include <algorithm>
#include <cstdlib>
namespace outer {
using namespace std;
using Word=uint64_t;
constexpr unsigned counts[12]={1,3,28,218,1716,10898,58855,265758,1025575,3408346,9872937,25107562};
struct Canonical {
    Word L=0,reps=0,sym[62][48]{},early[62][48]{},inv[62][48]{};
    unsigned char act[62][48]{},ord[62]{};
    Canonical(){
        vector<array<int,3>> v;
        for(int a=-3;a<=3;a++)for(int b=-3;b<=3;b++)for(int c=-3;c<=3;c++){
           int d=abs(a)+abs(b)+abs(c);if(!d||d>3)continue;
           int i=int(v.size());v.push_back({a,b,c});
           if(d==3){ord[i]=popcount(L);L|=Word(1)<<i;}
        }
        assert(popcount(L)==38);
        array<int,3> p={0,1,2};int h=0;
        do{for(int s:{1,-1})for(int t:{1,-1})for(int u:{1,-1}){
           for(int i=0;i<62;i++){
              auto a=v[i];array<int,3> q={s*a[p[0]],t*a[p[1]],u*a[p[2]]};
              int j=find(v.begin(),v.end(),q)-v.begin();assert(j<62);
              sym[i][h]=Word(1)<<j;act[i][h]=j;inv[j][h]=Word(1)<<i;
              for(int k=j+1;k<62;k++)early[k][h]|=Word(1)<<i;
           }
           h++;
        }}while(next_permutation(p.begin(),p.end()));
        for(Word w=L;w;w&=w-1){
           int j=countr_zero(w);if(j==*min_element(act[j],act[j]+48))reps|=Word(1)<<j;
        }
        assert(popcount(reps)==3);
    }
    template<class F>void visit(F &handle,int cap,int n,Word m,const Word *img,Word choices)const{
        handle(m,n);
        if(n==cap)return;
        for(;choices;choices&=choices-1){
           int i=countr_zero(choices);Word a=m|(Word(1)<<i);
           if(n+1==cap){handle(a,n+1);continue;}
           Word tail=L&~((Word(2)<<i)-1),next[48];
           next[0]=a;
           for(int g=1;g<48;g++){
              Word b=next[g]=img[g]|sym[i][g];if(!tail)continue;
              if(a==b){
                  for(Word x=tail;x;x&=x-1){
                      int j=countr_zero(x);
                      if(act[j][g]<j)tail^=Word(1)<<j;
                  }
              }else{
                  int k=countr_zero(a^b);assert(a&(Word(1)<<k));
                  tail&=~early[k][g];
                  Word d=inv[k][g];
                  if(tail&d){
                     Word y=a|d,z=b|(Word(1)<<k);
                     if(y!=z&&((Word(1)<<countr_zero(y^z))&z))tail^=d;
                  }
              }
           }
           visit(handle,cap,n+1,a,next,tail);
        }
    }
    template<class F>void scan(int cap,F handle)const{
        assert(0<=cap&&cap<=11);
        Word img[48]{};
        visit(handle,cap,0,0,img,reps);
    }
};
}
