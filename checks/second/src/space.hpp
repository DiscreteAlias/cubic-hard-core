#pragma once
#include "../prior/outer.hpp"
#include <bits/stdc++.h>
namespace one {
using namespace std;
using Word=uint64_t;
struct Space : outer::Canonical {
    int kind, anchor=-1, other=-1;
    Word inside=0,bad=0;
    int group[48], ng=0;
    unsigned long long sizes[11]{},order[12]{};
    bool reduced;
    explicit Space(int k,bool compatible=true,bool mixed=false):kind(k),reduced(compatible){
        assert(k==0||(k>=2&&k<=12));
        int left[13]={-1,-1,3,8,3,3,3,3,3,8,8,8,8};
        int right[13]={-1,-1,-1,-1,58,21,8,45,24,53,16,35,11};
        anchor=left[k];other=right[k];
        if(k)inside=Word(1)<<anchor;
        if(k>=4)inside|=Word(1)<<other;
        int n=0;
        using Pt=array<int,3>;
        Pt sites[62];
        for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++){
            int d=abs(x)+abs(y)+abs(z);if(!d||d>3)continue;
            sites[n++]={x,y,z};
        }
        assert(n==62&&(!mixed||k>=4));
        for(int i:{anchor,other})if(i>=0){
           auto a=sites[i];assert(abs(a[0])+abs(a[1])+abs(a[2])==2);
           for(Word r=L;r;r&=r-1){
               int t=countr_zero(r);auto b=sites[t];
               if(abs(a[0]-b[0])+abs(a[1]-b[1])+abs(a[2]-b[2])==1)bad|=Word(1)<<t;
           }
        }
        if(reduced)L&=~bad;
        for(int g=0;g<48;g++)if(!k||((inside>>act[anchor][g]&1)&&(other<0||(inside>>act[other][g]&1))))group[ng++]=g;
        int stabilizer[13]={48,0,8,4,16,4,2,2,2,8,4,2,2};
        assert(ng==stabilizer[k]&&group[0]==0);
        reps=0;
        for(Word w=L;w;w&=w-1){
            int j=countr_zero(w),low=j;
            for(int p=0;p<ng;p++)low=min(low,int(act[j][group[p]]));
            if(low==j)reps|=Word(1)<<j;
        }
        for(int i=0;i<ng;i++){
            Word w=L;unsigned long long c[11]={1};
            while(w){
                int j=countr_zero(w),s=j,r=0;
                do{
                    assert((w>>j)&1);w^=Word(1)<<j;r++;j=act[j][group[i]];
                }while(j!=s);
                for(int t=10;t>=r;t--)c[t]+=c[t-r];
            }
            for(int t=0;t<=10;t++)sizes[t]+=c[t];
        }
        for(int t=0;t<=10;t++){
            assert(sizes[t]%ng==0);sizes[t]/=ng;
            order[t+1]=order[t]+sizes[t];
        }
        assert(order[11]<INT_MAX);
    }
    template<class F>void step(F& fn,int limit,int n,Word x,const Word *im,Word todo)const{
       fn(n,x);
       if(n==limit)return;
       for(;todo;todo&=todo-1){
           int i=countr_zero(todo);Word a=x|(Word(1)<<i);
           if(n+1==limit){fn(n+1,a);continue;}
           Word tail=L&~((Word(2)<<i)-1),next[48];next[0]=a;
           for(int u=1;u<ng;u++){
              int g=group[u];
              Word b=next[u]=im[u]|sym[i][g];if(!tail)continue;
              if(a==b){
                  for(Word r=tail;r;r&=r-1){
                      int j=countr_zero(r);
                      if(act[j][g]<j)tail^=Word(1)<<j;
                  }
              }else{
                  int j=countr_zero(a^b);assert(a&(Word(1)<<j));
                  tail&=~early[j][g];
                  Word d=inv[j][g];
                  if(tail&d){
                     Word s=a|d,t=b|(Word(1)<<j);
                     if(s!=t&&((Word(1)<<countr_zero(s^t))&t))tail^=d;
                  }
              }
           }
           if(tail)step(fn,limit,n+1,a,next,tail);
           else fn(n+1,a);
       }
    }
    template<class F>void each(int limit,F fn)const{
       Word im[48]{};step(fn,limit,0,0,im,reps);
    }
};
inline string name(int k){return "work/domain"+to_string(k);}
}
