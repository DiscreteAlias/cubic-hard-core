// Compare each residual shell-three profile to the listed anchor masks.
#define R6_INCLUDE_SCREEN
#include "screen.cpp"
#undef R6_INCLUDE_SCREEN
#include <gmpxx.h>
using Affine=array<I,4>; // net lower contribution, then three incidence charges
using Charges=array<I,38>;
constexpr I FINE=1000000, BASE=1000000000000LL;
constexpr I bvalue[3][4]={{298,270,0,0},{0,548,519,441},{0,0,0,879}};
constexpr I Qscale=10000000000000LL;
int siteType[66];
vector<int> adjacent3[66][3];
vector<array<int,38>> images;
using AnchorID=pair<int,int>;
map<U,AnchorID> imageTable;
U act(U m,int s){
 U out=0;
 for(;m;m&=m-1)out|=1ULL<<images[s][bit(m)];
 return out;
}
void prepare_geometry(){
 init_lattice();init_low();build_elimination();
 for(int i=0;i<38;i++)typ[i]=pc(to2[i])-1;
 for(int k=0;k<66;k++){
   auto a=S[4][k];
   int s=0,z=0;for(int x:a){s=max(s,abs(x));z+=!!x;}
   siteType[k]=s==4?0:s==3?1:z==2?2:3;
   for(int j=0;j<38;j++)if(adj(S[3][j],a))adjacent3[k][typ[j]].push_back(j);
 }
 P perm={0,1,2};
 do{
   for(int b=0;b<8;b++){
    array<int,38> ix{};
    for(int j=0;j<38;j++){
      P v=S[3][j],u;
      for(int r=0;r<3;r++)u[r]=v[perm[r]]*(1-2*(b>>r&1));
      ix[j]=find(S[3].begin(),S[3].end(),u)-S[3].begin();
      assert(ix[j]<38);
    }
    images.push_back(ix);
   }
 }while(next_permutation(perm.begin(),perm.end()));
 assert(images.size()==48);
 check_cover();load_moments();
}
struct Gain{
 I inc=0,boost=0;
 T deriv{};
};
struct Anchor{
 int id;U mask;I p0,price[66],alpha[3],scale;
 T m{};
 vector<Coeff> co;
 void read(istream& fin,istream& ex){
  mpz_class Z,E;
  fin>>id>>mask>>p0>>Z;
  for(auto&v:price)fin>>v;
  int x;ex>>x>>E;
  for(auto& y:alpha)ex>>y;
  assert(fin&&ex&&id==x&&mask&&mask<(1ULL<<38)&&Z>0&&E>0);
  for(auto i=mask;i;i&=i-1)m[typ[bit(i)]]++;
  for(int s=0;s<48;s++){
    U rep=act(mask,s);
    auto item=imageTable.emplace(rep,AnchorID{id,s});
    assert(item.first->second.first==id);
  }
  mpz_class low=E*long(BASE)*long(Qscale)/(Z<<(38-pc(mask)));
  scale=low.get_si();assert(scale>0&&scale<100000000000000LL&&long(scale)==low);
  for(int i=0;i<N;i++)base3[i]=1LL<<(38-pc(to3[i]|mask));
  co=coeffs(0,0);
  co.erase(remove_if(co.begin(),co.end(),[&](Coeff e){
    return (e.m&mask)||!e.m||(pc(e.m)>3&&e.a*100>=e.b*7);
  }),co.end());
 }
 Gain gains(T r,I q)const{
  assert(0<q&&q<=70000000);
  map<T,vector<I>> all,den;
  J neg=0;
  for(auto e:co){
   J v=J(e.a)*K-J(e.b)*q;
   assert(e.a>=0&&e.b>=e.a&&e.b<=25149948757534LL);
   if(v<0){neg-=(-v*(scale+1)+J(Qscale)*(BASE/FINE)-1)/(J(Qscale)*(BASE/FINE));v=0;}
   if(pc(e.m)>3)continue;
   T k={};for(auto i=e.m;i;i&=i-1)k[typ[bit(i)]]++;
   all[k].push_back(v*scale/Qscale/(BASE/FINE));
   den[k].push_back(J(e.b)*K*scale/Qscale/(BASE/FINE));
  }
  J gain=neg*K,boost=0,loss[3]={};
  for(auto& [k,v]:all){
   sort(v.begin(),v.end());sort(den[k].begin(),den[k].end());
   for(int a=0;a<=k[0];a++)for(int b=0;b<=k[1];b++)for(int c=0;c<=k[2];c++){
    T sub={a,b,c};if(!wt(sub))continue;
    int n=cn(r,sub);
    I y=1000*max({a?alpha[0]:0LL,b?alpha[1]:0LL,c?alpha[2]:0LL});
    for(int t=0;t<3;t++){
      n*=binom(qty[t]-m[t]-r[t],k[t]-sub[t]);
      I x=K;
      for(int count=0;count<4-t;count++)x=ceildiv(J(64)*x,65);
      for(int h=sub[t];h<k[t];h++)y=y*(K-x)/K;
    }
    if(n<=0)continue;
    assert(n<=(int)v.size()&&v.size()==den[k].size());
    for(int i=0;i<n;i++){
      gain+=J(v[i])*y;
      if(sub==k)boost+=J(den[k][i])*y;
    }
    for(int t=0;t<3;t++)if(k[t]>sub[t]){
       I z=(qty[t]-m[t]-r[t])*(4-t);
       loss[t]+=(J(v[n-1])*y*n*(k[t]-sub[t])+z-1)/z;
    }
   }
  }
  Gain g;
  g.inc=I((gain-(gain<0?J(FINE)*K-1:0))/(J(FINE)*K));g.boost=I(boost/(J(FINE)*K));
  for(int i=0;i<3;i++)g.deriv[i]=ceildiv(loss[i],FINE*K);
  return g;
 }
 I test(T target,I q,T p4charges,const vector<Affine>& direct)const{
  T r{};for(int i=0;i<3;i++){r[i]=target[i]-m[i];if(r[i]<0)return 0;}
  Gain g=gains(r,q);

  for(const auto& row:direct)for(int h=20;h>=1;h--){
   if(h==20&&row!=direct.front())continue;
   I initial=h*(p0-q+g.inc)+(20-h)*row[0];
   if(initial<=0)continue;
   I cap[3][4];
   for(int i=0;i<3;i++)for(int t=0;t<4;t++)
     cap[i][t]=J(p4charges[i])*bvalue[i][t]*(20*K+h*g.boost)/(10000*K)-h*g.deriv[i]-(20-h)*row[1+i];
   T order={0,1,2};
   do{
    Charges cost{};I base=initial;
    for(int k=0;k<66;k++){
     I left=price[k]*h;
     for(int t:order){
      int z=0;
      for(int j:adjacent3[k][t])z+=!(mask>>j&1);
      if(!z)continue;
      I C=cap[t][siteType[k]];
      if(C<0){base+=C*z;continue;}
      I a=min(C,left/z);
      for(int j:adjacent3[k][t])if(!(mask>>j&1))cost[j]+=a;
      left-=a*z;
     }
     base-=left;
    }
    if(base<=0)continue;
    I worst=base;
    for(int t=0;t<3;t++){
     vector<I> z;for(int j=0;j<38;j++)if(typ[j]==t&&!(mask>>j&1))z.push_back(cost[j]);
     sort(z.rbegin(),z.rend());
     for(int i=0;i<r[t];i++)worst-=z[i];
    }
    if(worst>0)return worst;
   }while(next_permutation(order.begin(),order.end()));
  }
  return 0;
 }
};
int main(int argc,char**argv){
 prepare_geometry();
 Upper bound;
 ifstream fin(argc>1?argv[1]:"anchor.txt"),ex(argc>2?argv[2]:"exterior.txt");
 int n;fin>>n;assert(fin&&n==30);
 vector<Anchor>A(n);
 for(auto& a:A)a.read(fin,ex);
 ex>>ws;assert(ex.eof());
 set<T> todo;
 for(int a=0;a<=6;a++)for(int b=0;b<=24;b++)for(int c=0;c<=8;c++){
  T m={a,b,c};if(wt(m)>16)continue;
  Cert cert(m,bound(m));
  if(!cert.pass())todo.insert(m);
 }
 assert(todo.size()==100);
 T m,loss;I q;int checked=0;
 for(int z=0;z<100;z++){
  fin>>m[0]>>m[1]>>m[2]>>q>>loss[0]>>loss[1]>>loss[2];
  assert(fin&&todo.erase(m)==1&&q==bound(m));
  if(!wt(m))continue;
  Cert cert(m,q);vector<Affine> direct;
  for(int f:{0,1,5,10,20,30,40,60,100,150,200,300,500,1000}){
   Affine row{};cert.certify(f,&row);direct.push_back(row);
  }
  map<T,int> passing;
  map<T,I> smallest;
  bool passed=false;
  for(auto& a:A){
   I margin=a.test(m,q,loss,direct);
   if(margin<=0)continue;
   int count=0;
   for(int s=0;s<48;s++)if(imageTable.at(act(a.mask,s)).second==s)count++;
   if(!passing[a.m])smallest[a.m]=margin;
   smallest[a.m]=min(smallest[a.m],margin);
   passing[a.m]+=count;
   if(passing[a.m]==cn(qty,a.m)){
    passed=true;
    cout<<m[0]<<" "<<m[1]<<" "<<m[2]<<" anchor "
        <<a.m[0]<<" "<<a.m[1]<<" "<<a.m[2]<<" positive remainder "
        <<smallest[a.m]<<"\n";
    break;
   }
  }
  if(!passed)cerr<<"Failed profile "<<m[0]<<" "<<m[1]<<" "<<m[2]<<"\n";
  assert(passed);checked++;
 }
 fin>>ws;assert(fin.eof()&&todo.empty()&&checked==99);
 cout<<"PASS: "<<checked<<" nonempty residual profiles.\n";
}
