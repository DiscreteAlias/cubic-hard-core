#pragma once
#define FILL_LINK
#include "../prior/fill.cpp"
#undef main
#include "space.hpp"
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>
namespace fast {
using Plane=array<Orientation,4>;
using Angles=array<unsigned,6>;
alignas(64) Plane partial[3][8192];
alignas(64) Angles angles[2][16384];
one::Space *S;
int marker;
const State *keys;
void prepare(int k){
    S=new one::Space(k);marker=k;
    setup(".");init();
    int file=open((one::name(k)+".masks").c_str(),O_RDONLY);
    struct stat st{};assert(file>=0&&!fstat(file,&st)&&st.st_size==8*S->order[10]);
    keys=(const State*)mmap(NULL,st.st_size,PROT_READ,MAP_SHARED,file,0);assert(keys!=MAP_FAILED);
    for(int r=0;r<3;r++)for(int b=0;b<8192;b++){
        State u=_pdep_u64(State(b)<<(13*r),S->L);
        if(!r)u|=S->inside;
        for(int h=0;h<4;h++){
            Orientation z;
            for(State v=u;v;v&=v-1){
                int i=countr_zero(v);
                z.p|=P[h][i];z.n|=D[h][i];z.f|=forcec[h][i];z.v|=excl[h][i];
            }
            partial[r][b][h]=z;
        }
    }
    for(int r=0;r<2;r++)for(int b=1;b<16384;b++)for(int q=0;q<6;q++)
        angles[r][b][q]=angles[r][b&(b-1)][q]|posMask[q][14*r+countr_zero(unsigned(b))];
}
inline pair<unsigned,int> rotate(unsigned v){
    auto &a=angles[0][v&16383],&b=angles[1][v>>14];
    int k=0;unsigned best=v;
    for(int s=1;s<6;s++)if(auto t=a[s]|b[s];t<best){best=t;k=s;}
    return {best,k};
}
struct Form {unsigned left,right,fix,open;int tag;};
inline Form form(State s){
    unsigned long long v=_pext_u64(s,S->L);
    auto &a=partial[0][v&8191],&b=partial[1][(v>>13)&8191],&c=partial[2][v>>26];
    int cost=INT_MAX;Orientation best;
    for(int h=0;h<4;h++){
        Orientation t{a[h].p|b[h].p|c[h].p,a[h].n|b[h].n|c[h].n,a[h].f|b[h].f|c[h].f,a[h].v|b[h].v|c[h].v};
        int key=256*(1<<(19-popcount(t.f|t.v)))+8*(popcount(t.p>>cut)+popcount(t.n>>cut))+max(popcount(t.p),popcount(t.n));
        if(key<cost)cost=key,best=t;
    }
    assert(!(best.v&best.f)&&popcount(best.f)+popcount(best.p)+popcount(best.n)==popcount(s)+popcount(S->inside));
    auto [x,i]=rotate(best.p);auto [y,j]=rotate(best.n);
    return {x,y,best.f,(CENT-1)^(best.f|best.v),6*i+j};
}
void layout(int a,int b){
   int t=omp_get_max_threads();
   vector<vector<uint64_t>> used(t);
   long long pairs=0;
   #pragma omp parallel reduction(+:pairs)
   {
      auto& bits=used[omp_get_thread_num()];
      bits.resize(1<<22);
      #pragma omp for schedule(static)
      for(int j=a;j<b;j++){
          Form f=form(keys[j]);
          for(int i:{f.left,f.right})bits[i>>6]|=uint64_t(1)<<(i&63);
          pairs+=1<<popcount(f.open);
      }
   }
   index_of(0);
   for(unsigned j=0;j<(1<<22);j++){
       uint64_t u=0;
       for(auto&v:used)u|=v[j];
       for(;u;u&=u-1)index_of((j<<6)|countr_zero(u));
   }
   cout<<"layout "<<marker<<" "<<a<<" "<<b<<" patterns "<<pats[0].size()<<" products "<<pairs<<" seconds "<<now()-t0<<endl;
}
}
