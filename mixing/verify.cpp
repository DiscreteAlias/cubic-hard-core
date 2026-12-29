// Exact verifier of a table of integer intercepts on a supplied automaton.
// The optional repair phase constructs a candidate. The final pass checks it
// independently of the search, the repair history, and the input ordering.
#include <bits/stdc++.h>
#include <gmpxx.h>
#include <omp.h>
using namespace std;
using Z=int64_t; using Q=mpq_class;
#ifdef ZERO
constexpr int K=32,H=0,J=1000;
constexpr Z slopeStep=12000000;
#else
constexpr int K=32,H=9,J=1000;
constexpr Z slopeStep=17000000;
#endif
constexpr Z S=100000000;
static_assert(slopeStep%J==0 && S%J==0);
constexpr Z margin=S*S/1000000;
// Margin plus error from rounded endpoints and the chord bound.
constexpr Z pad=margin+52*S+180*S*S/(8*J*J);
using IV=array<int32_t,K>;
using V=array<Z,K>;
struct Row{int d,ch[5];};
vector<Row> rows;vector<IV>D;
V slope,offset,leaf;
struct Grid{Z p,u;};
Grid G[J+1];
int startpoint[6],endpoint;
[[noreturn]]void error(const string& s){cerr<<"ERROR "<<s<<endl;exit(1);}
void require(bool a,const string&s){if(!a)error(s);}
Q rat(Z x,Z y=1){Q out(x,y);out.canonicalize();return out;}
Z fl(const Q&q){
 mpz_class z;
 mpz_fdiv_q(z.get_mpz_t(),q.get_num().get_mpz_t(),q.get_den().get_mpz_t());
 require(z.fits_slong_p(),"integer range");return z.get_si();
}
Z ce(const Q&q){return -fl(-q);}
// 2 atanh(y), through y^35. The omitted tail after range reduction
// is bounded by eps for every log used below.
Q log_small(const Q&r){
 Q y=(r-1)/(r+1),a=y,v=0;
 require(abs(y)<=rat(1,3),"log series argument");
 for(int n=1;n<=35;n+=2){v+=a/n;a*=y*y;}
 return 2*v;
}
const Q eps=rat(1,10000000000000L);
Q approx_log(Q r){
 require(r>=rat(1,2)&&r<=64,"log interval");int m=0;
 while(r>2){m++;r/=2;}
 return log_small(r)+m*log_small(2);
}
// Through degree 19, then at most twice the degree 20 term.
pair<Q,Q> exp_bounds(int j){
 Q t=rat(j,J),term=1,w=1;
 for(int i=1;i<=19;i++){term*=t/i;w+=term;}
 return {w,w+term*t/10};
}
void init(Z low,Z high){
#ifdef ZERO
 require(low==0 && high==94000000,"lambda range");
 Q L=0,U=rat(high,S),r=0,lm=0,um=approx_log(1+U)+eps;
#else
 require(94000000<=low&&low<=high&&high<=97770048,"lambda range");
 Q L=rat(low,S),U=rat(high,S),r=approx_log(L/U);
 Q lm=approx_log(1+L)-eps,um=approx_log(1+U)+eps;
#endif
 endpoint=ce(um*J);
 require(endpoint<=683,"upper t grid");
 Q z=L;
 for(int d=0;d<=5;d++){
#ifdef ZERO
  startpoint[d]=30;
#else
  startpoint[d]=fl((approx_log(1+z)-eps)*J);
#endif
  require(startpoint[d]>=30,"lower t grid");
  z/=1+U;
 }
 for(int k=0;k<K;k++){
  slope[k]=slopeStep*(k-H);
  offset[k]=slope[k]<0?ce(slope[k]*(r-eps)):0;
  require(offset[k]>=0&&offset[k]<=S,"activity intercept");
  leaf[k]=fl(slope[k]*(slope[k]<0?um:lm));
 }
 for(int j=startpoint[5];j<=endpoint;j++){
  auto [a,b]=exp_bounds(j);
  Q pl=1-1/a,pr=1-1/b;
  constexpr Z R=10000000000000L;
  Q rl=rat(fl(R*U/(b-1)),R),ru=rat(ce(R*U/(a-1)),R);
  Q sl=approx_log(rl)-eps,su=approx_log(ru)+eps;
  require(pl>=rat(29,1000)&&pr<rat(1,2)&&sl>=-1&&su<4,"curvature domain");
  Z P=fl(pl*S),F=fl(pl*sl*S);
  require(P>0&&P<S&&abs(F)<S,"endpoint magnitude");
  for(const Q& p:{pl,pr}){
   require(abs(p*S-P)<=2,"p grid precision");
   for(const Q& s:{sl,su})require(abs(p*s*S-F)<=2,"u grid precision");
  }
  G[j]={P,F};
 }
}
// Lower convex hull of (slope, intercept). Slopes are equispaced.
struct Hull{
 int n,h[K];
 template<class A>Hull(const A& v){
  n=0;
  for(int k=0;k<K;k++){
   while(n>=2){int a=h[n-2],b=h[n-1]; if((Z(v[b])-v[a])*(k-b)<(Z(v[k])-v[b])*(b-a))break;n--;}
   h[n++]=k;
  }
 }
};
inline Z eval(const V&a,int k,int j){
 return G[j].p*a[k]+G[j].u*slope[k];
}
// At each grid point choose any line meeting the padded bound.
// Two distinct choices on a cell require the chord crossing test.
inline bool testW(const V& a,int d,const Z* parent,int id,int msg){
 Hull hull(a);int pos=0,prev=0;
 Z slack=0;
 for(int j=startpoint[d];j<=endpoint;j++){
  int k=hull.h[pos];Z w=eval(a,k,j);
  while(pos+1<hull.n){
   int l=hull.h[pos+1];Z v=eval(a,l,j);
   if(v>=w)break;
   k=l;w=v;pos++;
  }
  Z m=parent[j]-w;
  if(m<0){
   if(msg)cerr<<"endpoint violation row "<<id<<" d "<<d<<" j "<<j<<" k "<<k<<" residual "<<m<<endl;
   return false;
  }
  if(j>startpoint[d]&&k!=prev){
   Z left=eval(a,k,j-1)-parent[j-1];
   Z right=eval(a,prev,j)-parent[j];
   if(left>0&&right>0&&(__int128)left*right>(__int128)slack*m){
    if(msg)cerr<<"crossing violation row "<<id<<" d "<<d<<" j "<<j<<" k "<<k<<" prev "<<prev<<endl;
    return false;
   }
  }
  slack=m;prev=k;
 }
 return true;
}
bool testrow(int i,int msg=0,Z inc=0){
 const auto& r=rows[i];const auto& x=D[i];
 for(int k=0;k<K;k++)if((x[k]+leaf[k]+inc)*S<margin){
  if(msg)cerr<<"leaf violation row "<<i<<" k "<<k<<endl;
  return false;
 }
 if(!r.d)return true;
 V full=offset,hole=offset,small;small.fill(5*S);
 for(int j=0;j<r.d;j++){
  auto&v=D[r.ch[j]];
  for(int k=0;k<K;k++){
   Z z=max(0,v[k]);full[k]+=v[k];hole[k]+=z;small[k]=min(small[k],z);
  }
 }
 for(int k=0;k<K;k++)hole[k]-=small[k];
#ifdef ZERO
 // On [0,.03], use slope zero and p(t) <= t. The leaf check
 // guarantees nonnegative child intercepts in the final pass.
 for(int k=0;k<K;k++){
  if(((Z(x[k])+inc)*J+30*(slope[k]-full[0]))*(S/J)<margin){
   if(msg)cerr<<"small t violation row "<<i<<" k "<<k<<endl;
   return false;
  }
 }
#endif
 Z parent[J+1];
 Hull hull(x);int b=hull.n-1;
 for(int j=startpoint[r.d];j<=endpoint;j++){
  int k=hull.h[b];Z h=x[k]+(slope[k]/J)*j;
  while(b>0){
   int l=hull.h[b-1];Z g=x[l]+(slope[l]/J)*j;
   if(g>=h)break;
   h=g;b--;
  }
  parent[j]=(h+inc)*S-pad;
 }
 return testW(full,r.d,parent,i,msg)&&(r.d<2||testW(hole,r.d-1,parent,i,msg));
}
void read_data(const char* graph,const char*file){
 ifstream in(graph);int n=0;in>>n;require(in&&n>0&&n<=10000000,"state count");
 rows.resize(n);D.resize(n);
 for(auto& r:rows){
  in>>r.d;if(!(in&&r.d>=0&&r.d<=5))error("degree");
  for(int j=0;j<r.d;j++){in>>r.ch[j];if(!(in&&r.ch[j]>=0&&r.ch[j]<n))error("child");}
 }
 cerr<<"reading weights for "<<n<<" states"<<endl;
 in>>ws;
 require(in.eof(),"trailing graph data");
 ifstream saved;
 if(string(file)!="-")saved.open(file,ios::binary);
 istream& weights=string(file)=="-"?cin:saved;
 static_assert(sizeof(IV)==4*K);
 weights.read((char*)D.data(),size_t(n)*sizeof(IV));require(bool(weights),"weight length");
 require(weights.peek()==EOF,"trailing weight data");
 for(const auto& x:D)for(Z v:x)if(abs(v)>4*S)error("coefficient range");
}
// Raise every intercept of a failing row by the same small amount.
// Only predecessors can then require an additional adjustment.
// Correctness never relies on these updates succeeding or terminating early.
void repair(){
 int n=rows.size();vector<int> active(n),failed;
 iota(active.begin(),active.end(),0);
 vector<int> head(n+1),edges;
 vector<char> dirty(n);
 for(int round=0;round<40;round++){
  failed.clear();int total=active.size();
  #pragma omp parallel
  {
   vector<int> local;
   #pragma omp for schedule(dynamic,1024)
   for(int j=0;j<total;j++){
    int i=active[j];
    if(!testrow(i))local.push_back(i);
   }
   #pragma omp critical
   failed.insert(failed.end(),local.begin(),local.end());
  }
  cerr<<"round "<<round<<" tested "<<total<<" failed "<<failed.size()<<" CPU "<<clock()/1e6<<endl;
  if(failed.empty())return;
  if(round==0){
   for(auto& r:rows)for(int j=0;j<r.d;j++)head[r.ch[j]+1]++;
   for(int i=1;i<=n;i++)head[i]+=head[i-1];
   edges.resize(head[n]);vector<int> ptr=head;
   for(int i=0;i<n;i++)for(int j=0;j<rows[i].d;j++)edges[ptr[rows[i].ch[j]]++]=i;
  }
  int nf=failed.size();
  vector<int> inc(nf);
  #pragma omp parallel for schedule(dynamic,64)
  for(int j=0;j<nf;j++){
   int i=failed[j];int lo=0,hi=128;
   while(hi<1<<22&&!testrow(i,0,hi)){lo=hi;hi*=2;}
   if(hi>=1<<22){testrow(i,1);error("repair too large");}
   while(hi-lo>128){
    int m=(hi+lo)/2;if(testrow(i,0,m))hi=m;else lo=m;
   }
   inc[j]=hi+128;
  }
  active.clear();fill(dirty.begin(),dirty.end(),0);
  for(int j=0;j<nf;j++){
   int i=failed[j];
   for(auto& a:D[i]){a+=inc[j];if(a>4*S)error("repair range");}
   for(int u=head[i];u<head[i+1];u++){
    int k=edges[u];
    if(!dirty[k]){active.push_back(k);dirty[k]=1;}
   }
  }
  cerr<<"maximum increase "<<*max_element(inc.begin(),inc.end())<<endl;
 }
}
Z parse_integer(string_view arg){
 Z value=0;
 auto r=from_chars(arg.data(),arg.data()+arg.size(),value);
 require(r.ec==errc{}&&r.ptr==arg.data()+arg.size(),"invalid endpoint");
 return value;
}
int main(int argc,char**argv){
 require(argc==5||argc==6,"verify graph low high input-or-dash [--strict|output]");
 init(parse_integer(argv[2]),parse_integer(argv[3]));
 read_data(argv[1],argv[4]);
 bool strict=argc==6 && string(argv[5])=="--strict";
 if(!strict)repair();

 // Entire proof check. This pass is read-only even on repaired data.
 int n=rows.size(),failed=0,first=n;
 cerr<<"checking all rows"<<endl;
 for(const auto& x:D)for(Z v:x)if(abs(v)>4*S)error("coefficient range");
 #pragma omp parallel for reduction(+:failed) reduction(min:first)
 for(int i=0;i<n;i++)if(!testrow(i)){failed++;first=min(first,i);}
 cerr<<"rows "<<n<<" failed "<<failed<<" CPU "<<clock()/1e6<<" s"<<endl;
 if(failed){testrow(first,1);return 1;}
 if(argc==6 && !strict){
  ofstream out(argv[5],ios::binary);
  out.write(reinterpret_cast<const char*>(D.data()),size_t(n)*sizeof(IV));
  out.close();
  require(bool(out),"certificate write failed");
 }
 cout<<"VERIFIED "<<n<<" rows on ["<<argv[2]<<","<<argv[3]<<"] / "<<S<<endl;
}
