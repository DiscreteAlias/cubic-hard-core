#include "../work/mixed.hpp"
M pattern(int k){
    static const int ids[][2]={{25,8},{49,8},{25,16},{25,11},{49,3},{25,3},{49,21},{25,29},{25,40},{49,24},{25,53},{25,35}};
    assert(10<=k&&k<=21);
    return bit(12)|bit(ids[k-10][0])|bit(ids[k-10][1]);
}
int main(){
  map<M,int> orbit;
  for(int k=10;k<=21;k++)for(int g=0;g<48;g++){
    M x=A.image(pattern(k),g);
    assert(!orbit.count(x)||orbit[x]==k);orbit[x]=k;
  }
  assert(orbit.size()==270);
  for(string name:{"replace","spread"}){
    ifstream f("../a11geo/"+name+".idx",ios::binary);assert(f);
    Group part[22];PerSym solver;M m;
    while(f.read((char*)&m,8)){
       assert(popcount(m)==11&&m<root);
       M x=m&A.shell[1],y=m&A.shell[2];
       if(popcount(x)!=2||popcount(y)!=1)continue;
       part[orbit.at(x|y)].add(solver.count(m));
    }
    assert(f.eof());
    for(int i=10;i<=21;i++)part[i].print(name+to_string(i));
  }
}
