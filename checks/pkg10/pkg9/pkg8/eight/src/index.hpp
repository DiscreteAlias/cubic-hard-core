#pragma once
#include "../../seven/verify/core.hpp"
#include <cstring>
using Oct=array<unsigned char,9>;
using Block=array<unsigned,64>;
struct Sym:Tables{
 int act[48][64]{},prod[48][48]{},inv[48]{};
 Sym(){
    for(int h=0;h<48;h++)for(int x=0;x<63;x++)act[h][x]=countr_zero(sym[h][x]);
    for(int g=0;g<48;g++)for(int h=0;h<48;h++){
       int count=0;
       for(int k=0;k<48;k++){
          bool ok=true;
          for(int x=0;x<62;x++)if(act[g][act[h][x]]!=act[k][x]){ok=false;break;}
          if(ok){count++;prod[g][h]=k;if(!k)inv[g]=h;}
       }
       assert(count==1);
    }
 }
 unsigned follow(const Block* edges,unsigned z,int x)const{
     unsigned h=z&63,t=edges[z>>6][act[h][x]];
     return (t&~63u)|prod[t&63][h];
 }
};
struct Node{U m;int index;unsigned char size,mult,unblocked,pad;};
template<typename T>void writefile(string name,const vector<T>&x){
 ofstream out(name,ios::binary);assert(out);
 out.write((const char*)x.data(),x.size()*sizeof(T));out.close();assert(out);
}
