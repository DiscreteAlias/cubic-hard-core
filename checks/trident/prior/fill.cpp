// Extend the positive transfer to a selected list of eleven-site supports.
// Group repeated top monomials for all root states. No mass file is overwritten.
#define main engine_driver
#include "../../eight/src/engine.cpp"
#undef main
using Pick=array<int,3>;
using Point=array<array<i64,4>,2>;
using Block11=array<int,67>;
vector<Block11> writes;
vector<State> keys;
using Sites11=array<unsigned char,11>;
constexpr i64 grid=10000000000000000LL;
void submit(Sites11 w,int n){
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
  jobs.push_back({int(jobs.size()),index_of(a),index_of(b),best.f,open,r*6+s});
  ops+=1<<popcount(open);
}

void makejobs(string base){
   ifstream x(base+".idx",ios::binary);assert(x);
   unordered_map<State,int> group;
   request(-1,{},0);keys.push_back(0);
   long long count=0,n=0;State p,prev=0;
   while(x.read((char*)&p,sizeof p)){
      assert(p>prev&&p<(1ull<<62)&&popcount(p)==11);prev=p;
      Block11 row{};
      int h=0;
      auto add=[&](int miss){
         Sites11 A{};State taken=0,banned=0;int len=0;
         int j=0;
         for(State w=p;w;w&=w-1,j++)if(!(miss&(1<<j))){
             int i=countr_zero(w);taken|=1ull<<i;banned|=adj[i];A[len++]=i;
         }
         if(!(taken&banned)){
           auto [it,added]=group.emplace(taken,jobs.size());
           if(added){keys.push_back(taken);submit(A,len);}
           row[h]=it->second;count++;n+=h==66;
         }
         h++;
      };
      for(int i=1;i<11;i++)for(int j=0;j<i;j++)add((1<<i)|(1<<j));
      for(int i=0;i<11;i++)add(1<<i);
      add(0);assert(h==67);writes.push_back(row);
   }
   assert(x.eof()&&writes.size()&&jobs.size()==keys.size());
   cout<<"supports "<<writes.size()<<" independent "<<n<<" slots "<<count<<" jobs "<<jobs.size()
       <<" patterns "<<pats[0].size()<<" products "<<ops<<" at "<<now()-t0<<endl;
}
#ifndef FILL_LINK
int main(int argc,char**argv){
 assert(argc==2||argc==3);
 t0=now();setup(".");init();
 string base=argv[1];
 makejobs(base);
 graph();link();if(argc==3&&string(argv[2])=="plan")return 0;
 plan();cout<<"planned "<<now()-t0<<endl;
 ifstream params("work/direct.par");assert(params);
 State noRoot=0;
 for(int j=0;j<62;j++)if(tax(win[j])==1)noRoot|=State(1)<<j;
 vector<Point> vals(jobs.size());
 for(auto [k,f]:fields){
    int id;double wt[4],ctrl[2];params>>id;assert(id==k);
    for(auto&v:wt)params>>v;
    for(auto&v:ctrl)params>>v;
    assert(params);
    auto x=halves(f);auto z=join(x.get());x.reset();
    for(int r=0;r<2;r++)assert(abs(ctrl[r]/z[0][r]-1)<0x1p-31);
    #pragma omp parallel for schedule(static)
    for(int j=1;j<int(z.size());j++){
       for(int r=0;r<2;r++){
          double c=z[j][r];
          if(r&&(keys[j]&noRoot)){assert(c==0);continue;}
          assert(c>0&&isnormal(c));
          for(int h=0;h<4;h++){
             bool up=h&1;
             double y=nextafter(c*wt[h],up?INFINITY:-INFINITY);
             assert(abs(y)<grid);
             vals[j][r][h]+=up?i64(ceil(y)):i64(floor(y));
          }
       }
    }
    cout<<"field "<<k<<" total "<<now()-t0<<" control "<<setprecision(17)<<z[0][0]<<" "<<z[0][1]<<endl;
 }
 for(size_t j=1;j<keys.size();j++)for(int r=0;r<2;r++){
     const auto &[a,b,c,d]=vals[j][r];bool ok=!r||!(keys[j]&noRoot);
     assert(ok?(a>0&&a<=b&&b<=grid&&-grid<=c&&c<=d&&d<=grid):!(a||b||c||d));
 }
 ofstream out(base+".box",ios::binary);assert(out);
 for(auto &row:writes)for(int k:row)out.write((char*)&vals[k],sizeof(Point));
 out.close();assert(out);
 cout<<"wrote "<<writes.size()<<" boxes with top terms from positive recurrence"<<endl;
}

#endif
