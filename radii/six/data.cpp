// Explicit finite independent-set counts for the layer-4 lower comparison.
#include "transfer.hpp"
int kind(p v){
 int a[3]={abs(v.x),abs(v.y),abs(v.z)};
 sort(a,a+3);return a[2]*100+a[1]*10+a[0];
}
int main(){
 vector<p> S[6];set<p>X,Y;
 for(int x=-5;x<=5;x++)for(int y=-5;y<=5;y++)for(int z=-5;z<=5;z++){
  p v{x,y,z};if(v.l()<=5)S[v.l()].push_back(v);
  if (v.l()<=1)X.insert(v);
  if (v.l()<=2)Y.insert(v);
 }
 auto n=count_is(4,Y);
 for(auto j:S[3])if(j.x>=j.y&&j.y>=j.z&&j.z>=0){
  auto W=Y;W.insert(j);auto Z=count_is(4,W);
  cout<<"j "<<kind(j)<<" "<<n-Z<<" "<<Z<<"\n";
  for(auto k:S[4])if(k.d(j)==1) {
    auto U=W;U.insert(k);
    cout<<"k "<<kind(j)<<" "<<kind(k)<<" "<<count_is(4,U)<<" "<<Z<<"\n";
  }
 }
 for(auto v:S[2])if(v.x>=v.y&&v.y>=v.z&&v.z>=0){
  auto V=Y;V.erase(v);cout<<"v "<<kind(v)<<" "<<n<<" "<<count_is(4,V)<<"\n";
 }
 for(int m=0;m<64;m++){
  auto W=X;
  for(int i=0;i<6;i++)if(m>>i&1)
   for(auto v:S[2])if(v.d(S[1][i])==1)W.insert(v);
  cout<<"W "<<m<<" "<<count_is(4,W)<<"\n";
 }
 for(int r=4;r<=5;r++){
  auto Z=count_is(r,{}),u=count_is(r,{{0,0,0}});
  cout<<"p "<<r<<" "<<Z-u<<" "<<Z<<"\n";
 }
}
