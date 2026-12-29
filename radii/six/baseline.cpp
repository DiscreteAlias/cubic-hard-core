#include "transfer.hpp"
int main(){
 vector<p>S[5];
 for(int x=-4;x<=4;x++)for(int y=-4;y<=4;y++)for(int z=-4;z<=4;z++){
  p v{x,y,z};if(v.l()<=4)S[v.l()].push_back(v);
 }
 for(int m=0;m<64;m++){
  set<p> H{{0,0,0}};for(int j=0;j<6;j++){H.insert(S[1][j]);if(m>>j&1)for(p v:S[2])if(v.d(S[1][j])==1)H.insert(v);}
  for(int j=0;j<38;j++){
   auto V=H;V.insert(S[3][j]);cout<<m<<" "<<j<<" "<<count_is(4,V)<<"\n";
  }
 }
}
