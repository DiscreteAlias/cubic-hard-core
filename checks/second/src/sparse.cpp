// Selected legal occupation moments. Both root spins are possible.
#define FILL_LINK
#include "../prior/fill.cpp"
#undef main
#include "space.hpp"
#include <unistd.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <sys/mman.h>
int main(int argc,char**argv){
 assert(argc==2);t0=now();setup(".");init();
 set<State> unique;
 State m;
 while(cin>>m){assert(m&&popcount(m)<=11);unique.insert(m);}
 assert(cin.eof()&&!unique.empty());
 int n=unique.size();vector<State> lookup={0};
 jobs.reserve(n+1);request(-1,{},0);
 for(State p:unique){
    lookup.push_back(p);Sites11 x{};int len=0;
    for(State r=p;r;r&=r-1)x[len++]=countr_zero(r);
    submit(x,len);
 }
 assert(jobs.size()==n+1);
 cout<<"top jobs "<<jobs.size()<<" patterns "<<pats[0].size()<<" products "<<ops<<endl;
 graph();link();
 size_t cap=1;
 for(int i=cut;i<N;i++)cap=max(cap,dag[i].size()*pats[i].size());
 for(int i=0;i<cut;i++)cap=max(cap,volume[i]);
 cout<<"two buffers "<<cap*16<<" bytes"<<endl;
 if(cap*16>size_t(4'100'000'000))return 42;
 plan();cout<<"planned "<<now()-t0<<endl;
 ifstream params("work/direct.par");assert(params);
 vector<Point> vals(jobs.size());
 for(auto [k,f]:fields){
    int id;double wt[4],ctrl[2];params>>id;assert(id==k);
    for(double&v:wt)params>>v;for(double&v:ctrl)params>>v;assert(params);
    auto x=halves(f);auto z=join(x.get());x.reset();
    for(int r=0;r<2;r++)assert(abs(ctrl[r]/z[0][r]-1)<0x1p-31);
    #pragma omp parallel for schedule(static)
    for(int j=1;j<int(z.size());j++)for(int r=0;r<2;r++){
       double c=z[j][r];

       assert(c>0&&isnormal(c));
       for(int l=0;l<4;l++){
          bool up=l&1;double y=nextafter(c*wt[l],up?INFINITY:-INFINITY);
          assert(abs(y)<10*grid);
          vals[j][r][l]+=up?i64(ceil(y)):i64(floor(y));
       }
    }
    cout<<"field "<<k<<" total "<<now()-t0<<endl;
 }
 i64 mx=0,nonempty=0;
 for(int j=1;j<=n;j++){
    i64 row=0;
    for(int r=0;r<2;r++){
       auto [l,h,c,d]=vals[j][r];
       assert(l>0&&l<=h&&h<=grid&&c<=d);
       row+=max({h,abs(c),abs(d)});
    }
    mx=max(mx,row);
    nonempty=max(nonempty,row);
 }
 assert(nonempty<4'400'000'000'000'000LL&&mx<3*grid);
 cout<<"max "<<mx<<" nonempty "<<nonempty<<endl;
 ofstream top(argv[1]);assert(top);
 for(int j=1;j<=n;j++){
     top<<lookup[j];
     for(int t=0;t<4;t++)top<<" "<<vals[j][0][t]+vals[j][1][t];
     top<<"\n";
 }
 top.close();assert(top);cout<<"PASS top "<<n<<endl;
}
