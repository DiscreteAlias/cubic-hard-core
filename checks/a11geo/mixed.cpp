// Exhaustive incidence check on all mixed masks. For a decorated support
// with all fixed occupations chosen, remove the whole support, then flood
// from available exterior contacts. A vacant location becomes a possible
// disconnected query precisely when it is legal and misses that flood's
// closed neighborhood (including initial exterior contacts).
#include "geometry.hpp"
#include <immintrin.h>
using Wide=__uint128_t;
struct GateMap{
 Wide tab[3][8192]{};
 M go[6][2048]{};
 GateMap(){
   set<M> gates;
   for(int i=0;i<62;i++)for(M a:A.gates[i])gates.insert(a);
   assert(gates.size()==66);vector<M> sorted(gates.begin(),gates.end());
   for(int t=0;t<6;t++)for(int v=1;v<2048;v++)go[t][v]=go[t][v&(v-1)]|sorted[11*t+lo(v)];
   for(int t=0;t<3;t++)for(int v=1;v<8192;v++){
      M x=_pdep_u64(bit(13*t+lo(v)),A.shell[3]);Wide w=0;
      for(int i=0;i<66;i++)if(x&sorted[i])w|=Wide(1)<<i;
      tab[t][v]=tab[t][v&(v-1)]|w;
   }
 }
 M seed(M occ)const{
   M p=_pext_u64(occ,A.shell[3]);
   Wide w=~(tab[0][p&8191]|tab[1][(p>>13)&8191]|tab[2][p>>26]);
   M y=0;for(int j=0;j<6;j++,w>>=11)y|=go[j][w&2047];return y;
 }
};
const GateMap gates;
M flood(M seen,M open,M carry){
   for(M h=carry;h;){M u=A.walk(h)&~seen;seen|=u;h=u&open;}
   return seen;
}
struct T{
 I size=0,ind=0,open=0,rows=0,keep=0,z=0,zk=0;
 void add(T a,int mult=1,int div=1){
    auto ap=[&](I&x,I y){assert((y*mult)%div==0);x+=y*mult/div;};
    ap(size,a.size);ap(ind,a.ind);ap(open,a.open);ap(rows,a.rows);ap(keep,a.keep);ap(z,a.z);ap(zk,a.zk);
 }
 void print(){cout<<" supports "<<size<<" independent "<<ind<<" open "<<open<<" rows "<<rows<<" keep "<<keep<<" separated "<<z<<" kept_separated "<<zk<<endl;}
};
struct Group{
 T cls,lab;
 void add(Group v){cls.add(v.cls);lab.add(v.lab);}
 void print(const string &name){cout<<name<<" classes";cls.print();cout<<name<<" labels";lab.print();}
};
struct PerSym{
 M support,fix,cy[63]{},ban[63]{};
 T data;
 bool hasFirst;
 void solve(M occ,M forbid,M choices){
   M q=(fix&support)&~(occ|forbid),N=A.shell[1];
   bool clear=!(N&occ);
   bool keep=!(support&forbid);
   int total=2*popcount(q)+clear*(popcount(q&~N)+1);
   data.rows+=total;
   data.keep+=keep*(2*popcount(q)+clear*(!hasFirst*popcount(q&~N)+1));
   if(total){
     M open=full&~(support|forbid),s=gates.seed(occ);
     if(clear){
       M p=flood(s,open&~N,s&open&~N);
       M v=flood(p,open,p&open&N);
       M f=v;
       if(v&root)f=flood(v,open,root);
       int occupied=popcount(q&~(N|p)),other=popcount(q&~v)+popcount(q&~f)+!(root&v);
       data.z+=occupied+other;
       data.zk+=keep*(other+!hasFirst*occupied);
     }else{
       M p=flood(s,open,s&open);
       int z=2*popcount(q&~p);
       data.z+=z;data.zk+=keep*z;
     }
   }
   while(choices){
      int i=lo(choices);choices&=choices-1;
      solve(occ|cy[i],forbid|ban[i],choices&~ban[i]);
   }
 }
 T count(M m,int h){
   support=m;fix=A.fixed[h];hasFirst=bool(A.shell[1]&m);
   data=T{};data.size=1;data.ind=!(A.walk(m)&m);data.open=data.ind&&!hasFirst;
   M heads=0;
   while(m){int i=lo(m);M c=cy[i]=A.cycle(i,h);assert((m&c)==c);m^=c;heads|=bit(i);ban[i]=A.walk(c);}
   solve(0,0,heads);return data;
 }
 Group count(M m){
   M st=A.stab(m);int order=popcount(st);
   T sum;Group out;
   for(;st;st&=st-1){
      int h=lo(st);T t=count(m,h);sum.add(t);if(h==0)out.lab.add(t,48/order);
   }
   out.cls.add(sum,1,order);return out;
 }
};
int type(M m){
  M in=m&~A.shell[3];if(popcount(in)!=1)return 0;
  if(in&A.shell[1])return 1;
  return popcount(A.adj[lo(in)]&A.shell[1])==1?2:3;
}
int main(){
 Group by[7][12],typ[4],all;PerSym solver;
 for(string name:{"replace","spread","inner"}){
   ifstream f(name+".idx",ios::binary);assert(f);
   Group part,batch;int k=0;int cap=name=="replace"?64000:name=="spread"?100000:80000;
   M m;while(f.read((char*)&m,8)){
      assert(popcount(m)==11&&m<root);Group q=solver.count(m);
      part.add(q);batch.add(q);all.add(q);typ[type(m)].add(q);
      int i=popcount(m&A.shell[1]),j=popcount(m&A.shell[2]);if(name!="inner")by[i][j].add(q);
      if(++k%cap==0){batch.print(name+to_string((k-1)/cap));batch={};}
   }
   if(k%cap)batch.print(name+to_string(k/cap));
   part.print(name);
 }
 all.print("all");for(int k=1;k<=3;k++)typ[k].print("type"+to_string(k));
 ofstream p("mixed.tsv");
 for(int i=0;i<=6;i++)for(int j=0;i+j<=11;j++){
    auto &[c,l]=by[i][j];
    p<<i<<" "<<j<<" "<<c.size<<" "<<l.size<<" "<<c.keep<<" "<<l.keep<<" "<<c.zk<<" "<<l.zk<<"\n";
 }
 return 0;
}
