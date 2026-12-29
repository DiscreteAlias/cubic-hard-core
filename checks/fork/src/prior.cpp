#include "../work/mixed.hpp"
M pattern(int k){
    static const int ids[][2]={{3,8},{8,11},{8,16},{3,21},{3,58},{8,21},{3,24},{3,45},{8,29},{8,40},{8,58},{8,24},{8,45},{8,35},{8,48},{8,53},{21,29},{21,40},{21,58},{21,24},{21,45},{45,58},{21,35},{21,48},{21,53},{24,58},{24,26},{24,45},{45,48},{45,53},{24,37},{24,50}};
    assert(20<=k&&k<=51);
    return bit(12)|bit(ids[k-20][0])|bit(ids[k-20][1]);
}
int main(){
  map<M,int> orbit;
  for(int k=20;k<=51;k++)for(int g=0;g<48;g++){
    M x=A.image(pattern(k),g);
    assert(!orbit.count(x)||orbit[x]==k);orbit[x]=k;
  }
  assert(orbit.size()==918);
  for(string name:{"replace","spread"}){
    ifstream f("../a11geo/"+name+".idx",ios::binary);assert(f);
    Group part[52];PerSym solver;M m;
    while(f.read((char*)&m,8)){
       assert(popcount(m)==11&&m<root);
       M x=m&A.shell[1],y=m&A.shell[2];
       if(popcount(x)!=1||popcount(y)!=2)continue;
       part[orbit.at(x|y)].add(solver.count(m));
    }
    assert(f.eof());
    for(int i=20;i<=51;i++)part[i].print(name+to_string(i));
  }
}
