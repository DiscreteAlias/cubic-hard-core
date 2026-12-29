// Preserve the numerical checks in grid.hpp, recording possible maxima
// online. This hook affects only the text emitted by Event11::record.
#pragma once
#include <atomic>
static atomic<double> incumbent{ceiling10};
static bool collecting=false;
static thread_local bool crossOnly=false;
static FILE* nearlog=nullptr;
inline void capture(const U* sets,const char* fmt,unsigned long long mask,int root,int q,int occ,double l,double h){
    if(fmt[0]!='n'){printf(fmt,mask,root,q,occ,l,h);return;}
    if(!collecting||crossOnly)return;
    assert(0<=occ&&occ<2048);
    if(nearlog)assert(fprintf(nearlog,"%llu %d %d %llu %a %a\n",mask,root,q,(unsigned long long)sets[occ],l,h)>0);
    double y=incumbent.load(memory_order_relaxed);
    if(h<y)return;
    assert(0<=occ&&occ<2048);
    printf("retain %llu %d %d %llu %a %a\n",mask,root,q,(unsigned long long)sets[occ],l,h);
    while(l>y&&!incumbent.compare_exchange_weak(y,l,memory_order_relaxed)){}
}
#define printf(...) capture(all,__VA_ARGS__)
#include "../prior/grid.hpp"
#undef printf
