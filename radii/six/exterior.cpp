#include "transfer.hpp"
#include <sstream>
int main(){
 vector<p>S;set<p> inside;
 for(int x=-3;x<=3;x++)for(int y=-3;y<=3;y++)for(int z=-3;z<=3;z++){
  p v{x,y,z};if(v.l()<3)inside.insert(v);if(v.l()==3)S.push_back(v);
 }
 int n;cin>>n;string line;getline(cin,line);
 for(int i=0;i<n;i++){
  getline(cin,line);istringstream in(line);
  int id;U mask;in>>id>>mask;
  auto holes=inside;
  for(int r=0;r<38;r++)if(mask>>r&1)holes.insert(S[r]);
  mpz_class Z=count_is(5,holes);
  int alpha[3]={1000000,1000000,1000000};
  for(int r=0;r<38;r++)if(!(mask>>r&1)){
   holes.insert(S[r]);
   mpz_class V=count_is(5,holes);holes.erase(S[r]);
   p a=S[r];int t=!!a.x+!!a.y+!!a.z-1;
   mpz_class low=2*(Z-V)*1000000/Z;
   alpha[t]=min(alpha[t],(int)low.get_ui());
  }
  cout<<id<<" "<<Z;for(int v:alpha)cout<<" "<<v;cout<<endl;
 }
}
