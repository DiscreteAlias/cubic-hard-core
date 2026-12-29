#include "../work/mixed.hpp"
int type2(M m){
  int i=lo(m),j=lo(m^bit(i));
  int x=popcount(A.walk(bit(i))&A.shell[1]);
  int y=popcount(A.walk(bit(j))&A.shell[1]);
  int d=inner_product(begin(A.pt[i]),end(A.pt[i]),begin(A.pt[j]),0);
  if(x+y==2)return d<0?4:5;
  if(x+y==3)return d>0?6:d<0?7:8;
  return d==-2?9:d==0?10:d==-1?11:12;
}
int main(){
  for(string name:{"replace","spread"}){
    ifstream f("../a11geo/"+name+".idx",ios::binary);assert(f);
    Group part[13];PerSym solver;M m;
    while(f.read((char*)&m,8)){
       assert(popcount(m)==11&&m<root);
       M y=m&A.shell[2];
       if((m&A.shell[1])||popcount(y)!=2)continue;
       part[type2(y)].add(solver.count(m));
    }
    assert(f.eof());
    for(int i=4;i<=12;i++)part[i].print(name+to_string(i));
  }
}
