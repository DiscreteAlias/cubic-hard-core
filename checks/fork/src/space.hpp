#pragma once
#include "../prior/outer.hpp"
#include <bits/stdc++.h>
namespace one {
using namespace std;
using Word=uint64_t;
struct Space : outer::Canonical {
    int kind, anchor=-1, other=-1, third=-1;
    Word inside=0,bad=0;
    int group[48], ng=0;
    unsigned long long sizes[11]{},order[12]{};
    bool reduced;
    explicit Space(int k,bool compatible=true):kind(k),reduced(compatible){
        assert(k>=0&&k<52&&k!=19);
        // one first site, followed by up to two second sites.
        int left[]={-1,12,12,12,-1,-1,49,25,49,30,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12,12};
        int right[]={-1,-1,49,25,-1,-1,-1,-1,-1,-1,3,3,3,3,3,8,8,8,8,-1,3,8,8,3,3,8,3,3,8,8,8,8,8,8,8,8,21,21,21,21,21,45,21,21,21,24,24,24,45,45,24,24};
        int middle[]={-1,-1,-1,-1,3,8,3,3,8,8,58,21,8,45,24,53,16,35,11,-1,8,11,16,21,58,21,24,45,29,40,58,24,45,35,48,53,29,40,58,24,45,58,35,48,53,58,26,45,48,53,37,50};
        anchor=left[k];other=right[k];third=middle[k];
        using Pt=array<int,3>;
        Pt pts[62];int n=0;
        for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++){
            int d=abs(x)+abs(y)+abs(z);
            if(d&&d<=3)pts[n++]={x,y,z};
        }
        assert(n==62);
        for(int i:{anchor,other,third})if(i>=0)inside|=Word(1)<<i;
        for(int e:{other,third})if(e>=0)for(Word w=L;w;w&=w-1){
            int i=countr_zero(w),t=0;
            for(int j=0;j<3;j++)t+=abs(pts[i][j]-pts[e][j]);
            if(t==1)bad|=Word(1)<<i;
        }
        auto dist=[&](int i,int j){
            int v=0;for(int t=0;t<3;t++)v+=abs(pts[i][t]-pts[j][t]);return v;
        };
        if(reduced){
            for(int i:{anchor,other,third})for(int j:{anchor,other,third})
                if(i>=0&&i<j)assert(dist(i,j)>1);
            L&=~bad;
        }
        assert(k<20||popcount(inside)==3);
        for(int g=0;g<48;g++){
            Word img=0;
            for(Word x=inside;x;x&=x-1)img|=sym[countr_zero(x)][g];
            if(img==inside)group[ng++]=g;
        }
        int stab[]={48,8,16,4,8,4,8,2,2,2,16,4,2,2,2,8,4,2,2,48,2,2,4,2,8,2,2,2,1,2,2,1,2,1,1,2,2,4,2,1,2,2,1,1,2,2,2,1,2,4,4,1};assert(ng==stab[k]);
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
                for(int t=8;t>=r;t--)c[t]+=c[t-r];
            }
            for(int t=0;t<=8;t++)sizes[t]+=c[t];
        }
        for(int t=0;t<=8;t++){
            assert(sizes[t]%ng==0);sizes[t]/=ng;
            order[t+1]=order[t]+sizes[t];
        }
        assert(order[9]<INT_MAX);
    }
    vector<Word> masks() const {
        vector<Word> m(order[9]);
        unsigned cnt[9]{};
        each(8,[&](int t,Word w){
            unsigned j=order[t]+cnt[t]++;
            assert(j<order[t+1]);
            if(j>order[t]){
                auto old=m[j-1];
                assert(old!=w && (old&(Word(1)<<countr_zero(old^w))));
            }
            m[j]=w;
        });
        for(int i=0;i<9;i++)assert(cnt[i]==sizes[i]);
        return m;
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
