// Fixed-frame geometry based on the independent transfer in a7transfer.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
using Pt = array<int,3>;
using Mask = uint32_t;
using State = uint64_t;
using i64 = int64_t;
using Law = array<pair<int,int>,6>;
constexpr int N = 106;
constexpr int CENT = 1<<19;
constexpr int MARK = 28;
double now(){return omp_get_wtime();}
int lev(Pt p){return p[0]+p[1]+p[2];}
int tax(Pt p){return abs(p[0])+abs(p[1])+abs(p[2]);}
Pt neg(Pt p){return {-p[0],-p[1],-p[2]};}
Pt rot(Pt p, Pt a){return {p[a[0]],p[a[1]],p[a[2]]};}
int near(Pt p, Pt q){for(int i=0;i<3;i++)p[i]-=q[i];return tax(p)==1;}
int type(Pt p){
    if(tax(p)<5)return 5;
    for(auto &c:p)c=abs(c);
    sort(p.begin(),p.end());
    vector<Pt> t={{0,0,5},{0,1,4},{0,2,3},{1,1,3},{1,2,2}};
    int k=find(t.begin(),t.end(),p)-t.begin();
    assert(k<5);
    return k;
}

map<int,Law> fields;

vector<Pt> mid,half,win,units;
map<Pt,int> idx;
int root=-1;
Mask inner=0;
array<Pt,6> rot3;
int acts[N], marks[N], slot[MARK];
Mask posMask[6][MARK];
void setup(const string &base){
    ifstream fi(base+"/stage/weights.txt"); assert(fi);
    string line;
    for(int k=0;getline(fi,line);k++){
        istringstream f(line);
        string tok,w,d;
        Law a{};
        for(int i=0;i<5;i++){
            f>>tok;
            auto p=tok.find('/');
            int n=stoi(tok),d=p==string::npos?1:stoi(tok.substr(p+1));
            assert(0<=n&&n<=d&&d<=64&&gcd(n,d)==1);a[i]={n,d};
        }
        a[5]={1,1};
        f>>w>>d;assert(!d.empty());
        if(w!="0"||d!="0")fields[k]=a;
    }
    assert(fields.size()==10);
    for(int x=-5;x<=5;x++)for(int y=-5;y<=5;y++)for(int z=-5;z<=5;z++){
        Pt v{x,y,z};if(tax(v)>5)continue;
        if(tax(v)&&tax(v)<=3)win.push_back(v);
        if(lev(v)==0){
            if(!tax(v))root=mid.size();
            if(tax(v)<=3)inner|=1u<<mid.size();
            mid.push_back(v);
        }
        if(lev(v)>0)half.push_back(v);
    }
    Pt p{0,1,2};int nr=0;
    do{rot3[nr++]=p;}while(next_permutation(p.begin(),p.end()));
    assert(win.size()==62&&mid.size()==19&&half.size()==N);
    // All required vertices of a plane first. Choosing order within planes
    // affects work and does not require any permutation of continuation states.
    sort(half.begin(),half.end(),[](Pt x,Pt y){
        auto order=[](Pt q){return tuple(lev(q),tax(q)>3,-tax(q),q);};
        return order(x)<order(y);
    });
    for(int i=0;i<N;i++){
        auto v=half[i];idx[v]=i;acts[i]=type(v);
        marks[i]=-1;
        if(tax(v)<=3){int a=units.size();assert(a<MARK);marks[i]=a;slot[a]=i;units.push_back(v);}
    }
    assert(units.size()==MARK);
    for(int r=0;r<6;r++)for(int t=0;t<MARK;t++)posMask[r][t]=1u<<marks[idx.at(rot(units[t],rot3[r]))];
}
#include <immintrin.h>
using L=long long;
constexpr int cut=12;
using Key=array<unsigned char,9>;
struct Orientation{Mask p=0,n=0,f=0,v=0;};
struct Task{int id,left,right;Mask fix,free;int tag;};
vector<Task> jobs;
vector<Mask> permute[12]; Mask P[4][62],D[4][62],forcec[4][62],excl[4][62],adjCut[cut];
State adj[62];
vector<Mask> pats[N+1];
vector<int> project[N];
vector<array<int,2>> dag[N];
vector<unsigned short> early[cut];
vector<int> midID(CENT);
double t0;
void init(){
 assert(lev(half[cut-1])==1);
 for(int j=0;j<cut;j++)assert(marks[j]==j);
 for(int j=cut;j<N;j++)assert(lev(half[j])!=1||marks[j]<0);
 for(int i=0;i<62;i++){
   for(int j=0;j<62;j++)if(near(win[i],win[j]))adj[i]|=1ull<<j;
   for(int s=0;s<4;s++){
     Pt p=win[i];if(s&1)p[0]*=-1;if(s&2)p[1]*=-1;
     for(int j=0;j<19;j++){
       if(mid[j]==p)forcec[s][i]|=1u<<j;
       if(near(p,mid[j]))excl[s][i]|=1u<<j;
     }
     if(lev(p)>0)P[s][i]=1u<<marks[idx.at(p)];
     if(lev(p)<0)D[s][i]=1u<<marks[idx.at(neg(p))];
   }
 }
 for(int j=0;j<cut;j++)for(int k=0;k<19;k++)if(near(half[j],mid[k]))adjCut[j]|=1u<<k;
 for(int r=0;r<12;r++){
    auto &T=permute[r];T.resize(CENT);
    for(int k=0;k<19;k++){
       auto u=rot(r>=6?neg(mid[k]):mid[k],rot3[r%6]);
       int e=find(mid.begin(),mid.end(),u)-mid.begin();assert(e<19);
       for(int j=0;j<1<<k;j++)T[j+(1<<k)]=T[j]|(1u<<e);
    }
 }
}
pair<unsigned,int> orient(unsigned x){
  unsigned a=x;int p=0;
  for(int k=1;k<6;k++){unsigned r=0;for(unsigned t=x;t;t&=t-1)r|=posMask[k][countr_zero(t)];if(r<a)a=r,p=k;}
  return {a,p};
}
unordered_map<Mask,int> col;
int index_of(Mask x){
 auto [it,add]=col.emplace(x,col.size());
 if(add)pats[0].push_back(x);
 return it->second;
}
long ops=0;
void request(int id,Key w,int n){
  Orientation best{};int cost=INT_MAX;
  for(int r=0;r<4;r++){
    Orientation y;
    for(int j=0;j<n;j++){
       int i=w[j];y.p|=P[r][i];y.n|=D[r][i];y.f|=forcec[r][i];y.v|=excl[r][i];
    }
    assert(!(y.f&y.v)&&popcount(y.f)+popcount(y.p)+popcount(y.n)==n);
    int q=(1<<(19-popcount(y.f|y.v)))*256;
    q+=8*(popcount(y.p>>cut)+popcount(y.n>>cut))+max(popcount(y.p),popcount(y.n));
    if(q<cost)cost=q,best=y;
  }
  auto [a,r]=orient(best.p);auto [b,s]=orient(best.n);
  Mask open=(CENT-1)^(best.f|best.v);
  jobs.push_back({id,index_of(a),index_of(b),best.f,open,r*6+s});
  ops+=1<<popcount(open);
}
void readjobs(int n,string list){
  if(list=="all")jobs.reserve(14589793);request(-1,{},0);Key w;
  if(n==7||list=="all"){
    ifstream f(n==7?"scratch/rep.bin":"scratch/eight.bin",ios::binary);assert(f);int k=0;
    while(f.read((char*)w.data(),n+1)){
       State a=0,b=0;for(int j=0;j<n;j++){a|=1ull<<w[j];b|=adj[w[j]];}
       if(!(a&b))request(k,w,n);
       k++;
    }
    assert((n==7&&k==10358042&&jobs.size()==3122082)||(n==8&&k==70827327&&jobs.size()==14589793));
  }else if(n==9){
    ifstream f("scratch/eight.bin",ios::binary);assert(f);
    ifstream g(list,ios::binary);assert(g);int x,t,id=0;
    while(g.read((char*)&x,4)){
       g.read((char*)&t,4);assert(g);
       f.seekg(9L*x);f.read((char*)w.data(),9);assert(f&&t>w[7]&&t<62);w[8]=t;
       State mask=0,ban=0;
       for(auto i:w){mask|=1ull<<i;ban|=adj[i];}
       assert(!(mask&ban));request(id++,w,n);
    }
  }else{
    ifstream f("scratch/eight.bin",ios::binary);assert(f);
    ifstream g(list,ios::binary);assert(g);int x;
    while(g.read((char*)&x,4)){
       f.seekg(9L*x);f.read((char*)w.data(),9);assert(f);
       request(x,w,n);
    }
  }
  cout<<"jobs "<<jobs.size()<<" patterns "<<pats[0].size()<<" products "<<ops<<" at "<<now()-t0<<endl;
}
void graph(){
    State links[N]{},from[19]{};
    for(int i=0;i<N;i++){
        for(int j=i+1;j<N;j++)if(near(half[i],half[j])){
            assert(j-i<64);links[i]|=State(1)<<(j-i);
        }
        for(int j=0;j<19;j++)if(near(half[i],mid[j])){
            assert(i<64);from[j]|=State(1)<<i;
        }
    }
    vector<State> every(CENT);
    for(int i=1;i<CENT;i++)every[i]=every[i&(i-1)]|from[countr_zero((unsigned)i)];
    auto here=every;
    sort(here.begin(),here.end());here.erase(unique(here.begin(),here.end()),here.end());
    unordered_map<State,int> order;
    for(int i=0;i<here.size();i++)order[here[i]]=i;
    for(int i=0;i<CENT;i++)midID[i]=order.at(every[i]);
    L mx=0,total=0;
    for(int i=0;i<N;i++){
        vector<State> next;order.clear();
        auto add=[&](State u){
            auto [it,isnew]=order.try_emplace(u,next.size());
            if(isnew)next.push_back(u);
            return it->second;
        };
        for(auto u:here){
            int a=add(u>>1),b=(u&1)?-1:add((u|links[i])>>1);
            dag[i].push_back({a,b});
            if(i<cut)early[i].push_back(u&((1u<<(cut-i))-1));
        }
        Mask mark=marks[i]<0?0:1u<<marks[i];
        unordered_map<Mask,int> m;
        for(Mask t:pats[i]){
           auto [it,added]=m.emplace(t&~mark,m.size());
           if(added)pats[i+1].push_back(t&~mark);
           project[i].push_back(it->second);
        }
        if(i>=cut){
           L q=L(here.size())*pats[i].size();mx=max(mx,q);total+=q;
        }
        if(i<cut||lev(half[i])!=lev(half[i-1]))cout<<"step "<<i<<" states "<<here.size()<<" cols "<<pats[i].size()<<endl;
        here=move(next);
    }
    assert(here==vector<State>{0}&&pats[N]==vector<Mask>{0});
    cout<<"suffix work "<<total<<" largest "<<mx*8e-9<<" GB at "<<now()-t0<<endl;
}
struct Edge{int a,b;};
struct Group{
  int size;
  vector<Edge> transition;
};
vector<Group> G[cut];
vector<Mask> cover;
vector<vector<int>> startIndex;
vector<size_t> address[cut];
size_t volume[cut];
void link(){
 L all=0;
 for(int i=cut-1;i>=0;i--){
   int blocks=1<<(cut-i);
   G[i].resize(blocks);
   vector<int> use(blocks);
   for(unsigned p:pats[i])use[(p>>i)&(blocks-1)]++;
   if(i==0){startIndex.resize(blocks);cover.resize(blocks);}
   L nodes=0;
   #pragma omp parallel for schedule(dynamic,8) reduction(+:nodes)
   for(int m=0;m<blocks;m++)if(use[m]){
     auto &g=G[i][m];
     vector<int> index(dag[i+1].size());
     int len=0;
     for(int j=0;j<index.size();j++)
       index[j]=(i+1==cut||!(early[i+1][j]&(m>>1)))?len++:-1;
     if(i+1<cut)assert(len==G[i+1][m>>1].size);
     vector<int> here;
     if(!i)here.resize(dag[i].size(),-1);
     for(int j=0;j<dag[i].size();j++)if(!(early[i][j]&m)){
        auto [a,b]=dag[i][j];int x=index[a],y=b<0?-1:index[b];
        assert(x>=0&&(b<0||y>=0)&&(!(m&1)||y>=0));
        if(!i)here[j]=g.transition.size();
        g.transition.push_back({x,y});
     }
     g.size=g.transition.size();nodes+=g.size;
     if(!i){
       unsigned v=CENT-1;
       for(int b=m;b;b&=b-1)v&=~adjCut[countr_zero((unsigned)b)];
       auto &z=startIndex[m];cover[m]=v;
       z.resize(1<<popcount(v));
       for(int k=0;k<z.size();k++){
         z[k]=here[midID[_pdep_u32(k,v)]];assert(z[k]>=0);
       }
     }
   }
   for(unsigned p:pats[i]){
      address[i].push_back(volume[i]);
      volume[i]+=G[i][(p>>i)&(blocks-1)].size;
   }
   all+=volume[i];cout<<"front "<<i<<" nodes "<<nodes<<" GB "<<volume[i]*8.e-9<<endl;
 }
 cout<<"front work "<<all<<" at "<<now()-t0<<endl;
}
using Row=array<double,2>;
using Mem=unique_ptr<double[]>;
Mem halves(const Law&f){
  size_t cap=1;
  for(int i=cut;i<N;i++)cap=max(cap,dag[i].size()*pats[i].size());
  for(int i=0;i<cut;i++)cap=max(cap,volume[i]);
  Mem a(new double[cap]),b(new double[cap]);b[0]=1;
  for(int i=N-1;i>=cut;i--){
     int m=pats[i].size(),n=pats[i+1].size(),size=dag[i].size();
     double w=double(f[acts[i]].first)/f[acts[i]].second;
     vector<double> vacant(m,1.);
     if(marks[i]>=0)for(int j=0;j<m;j++)if((pats[i][j]>>marks[i])&1)vacant[j]=0.;
     auto p=project[i].data();
     #pragma omp parallel for schedule(static) if(size_t(size)*m>250000)
     for(int k=0;k<size;k++){
        auto [x,y]=dag[i][k];
        double *z=a.get()+size_t(k)*m;
        const double *l=b.get()+size_t(x)*n,*r=b.get()+size_t(max(0,y))*n;
        if(marks[i]<0){
           assert(m==n);
           if(y<0||!w)memcpy(z,l,m*8);
           else for(int t=0;t<m;t++)z[t]=l[t]+w*r[t];
        }else if(y<0)for(int t=0;t<m;t++)z[t]=vacant[t]*l[p[t]];
        else for(int t=0;t<m;t++)z[t]=vacant[t]*l[p[t]]+w*r[p[t]];
     }
     a.swap(b);
  }
  int rows=dag[cut].size(),cols=pats[cut].size();
  #pragma omp parallel for schedule(static)
  for(int z=0;z<cols;z+=16)
    for(int k=0;k<rows;k++)
       for(int j=z;j<min(z+16,cols);j++)a[size_t(j)*rows+k]=b[size_t(k)*cols+j];
  a.swap(b);
  for(int i=cut-1;i>=0;i--){
     int size=pats[i].size();
     #pragma omp parallel for schedule(dynamic,2)
     for(int j=0;j<size;j++){
       unsigned m=(pats[i][j]>>i)&((1<<(cut-i))-1);
       auto &g=G[i][m];int k=project[i][j];
       auto src=b.get()+(i+1<cut?address[i+1][k]:size_t(rows)*k);
       auto dest=a.get()+address[i][j];
       auto ed=g.transition.data();
       if(m&1)for(int t=0;t<g.size;t++)dest[t]=src[ed[t].b];
       else for(int t=0;t<g.size;t++){
           auto [x,y]=ed[t];dest[t]=src[x]+(y<0?0.:src[y]);
       }
     }
     a.swap(b);
  }
  return b;
}
vector<int> ordering;
void plan(){
  int n=jobs.size();ordering.resize(n);iota(ordering.begin(),ordering.end(),0);
  vector<array<int,5>> key;
  for(auto t:jobs){
     int x=min(t.left,t.right),y=max(t.left,t.right);
     key.push_back({x,y/64,t.tag,int(t.free),int(t.fix)});
     auto u=(t.free|t.fix);
     assert((permute[t.tag/6][u]&~cover[pats[0][t.left]&4095])==0);
     assert((permute[6+t.tag%6][u]&~cover[pats[0][t.right]&4095])==0);
  }
  sort(ordering.begin(),ordering.end(),[&](int a,int b){return key[a]<key[b];});
}
vector<Row> join(const double* h){
  vector<Row> X(jobs.size());
  #pragma omp parallel for schedule(dynamic,64)
  for(int l=0;l<int(jobs.size());l++){
    int k=ordering[l]; auto t=jobs[k];
    auto f=h+address[0][t.left],g=h+address[0][t.right];
    int ml=pats[0][t.left]&4095,mr=pats[0][t.right]&4095;
    const int *L=startIndex[ml].data(),*R=startIndex[mr].data();
    auto pl=permute[t.tag/6].data(),pr=permute[6+t.tag%6].data();
    unsigned m=cover[ml],n=cover[mr];
    unsigned avail=t.free&~(1u<<root);int spins=(t.free>>root&1)+1;
    Row ans{};
    for(int r=0;r<spins;r++){
      double sum=0;unsigned fix=t.fix|(r<<root);
      for(unsigned j=avail;;j=(j-1)&avail){
        unsigned v=j|fix;
        sum+=f[L[_pext_u32(pl[v],m)]]*g[R[_pext_u32(pr[v],n)]];
        if(!j)break;
      }
      ans[r]=sum;
    }
    X[k]=ans;
  }
  return X;
}
int main(int argc,char**argv){
 assert(argc>=2);
 t0=now();setup(".");init();
 int n=atoi(argv[1]);assert(n==7||n==8||n==9);
 string base="work/level"+to_string(n);
 readjobs(n,argc>2?argv[2]:"");
 graph();link();if(argc==4&&atoi(argv[3])==-1)return 0;plan();cout<<"planned "<<now()-t0<<endl;
 ofstream ids(base+".idx",ios::binary);
 for(auto&w:jobs)ids.write((char*)&w.id,4);
 ids.close();assert(ids);
 for(auto [k,f]:fields){
    string file=base+"."+to_string(k);
    if(argc>3&&k<atoi(argv[3]))continue;
    if(argc>4&&k>atoi(argv[4]))continue;
    auto x=halves(f);
    cout<<"field "<<k<<" halves "<<now()-t0<<endl;
    auto z=join(x.get());
    for(int i=0;i<z.size();i++){
       assert(isnormal(z[i][0])&&z[i][0]>0.);
       assert(z[i][1]>=0&&isfinite(z[i][1]));
    }
    ofstream out(file,ios::binary);
    out.write((char*)z.data(),z.size()*sizeof(Row));out.close();assert(out);
    cout<<"field "<<k<<" total "<<now()-t0<<" control "<<setprecision(17)<<z[0][0]<<" "<<z[0][1]<<endl;
 }
}
