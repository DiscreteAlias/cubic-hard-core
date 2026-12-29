// Transfer all fields for a domain. Store the two terminal halves once per field.
// Within a tile the join order is changed only across different events.
#include "pattern.hpp"
#include "../work/buffered.hpp"
using namespace fast;
struct Card{unsigned id,l,r,fix,code;};
static_assert(sizeof(Card)==20);
constexpr int tile=1<<19;
inline Task unpack(Card t){
    return {int(t.id),int(t.l),int(t.r),t.fix,t.code&(CENT-1),int(t.code>>19)};
}
void record(const string& path,int a,int b){
    FILE *fd=fopen(path.c_str(),"wb");assert(fd);
    auto& C=as_const(col);vector<Card> data(tile),buf(tile);
    long long pairs=0;
    for(int l=a;l<b;l+=tile){
        int m=min(tile,b-l);
        #pragma omp parallel reduction(+:pairs)
        {
            #pragma omp for schedule(static)
            for(int j=0;j<m;j++){
                int q=l+j;auto d=form(fast::keys[q]);
                unsigned i=C.at(d.left),k=C.at(d.right);
                auto z=Card{unsigned(q-a),i,k,d.fix,d.open|(unsigned(d.tag)<<19)};
                auto t=unpack(z);
                assert(t.fix==d.fix&&t.free==d.open&&t.tag==d.tag&&i==t.left&&k==t.right&&pats[0][i]==d.left&&pats[0][k]==d.right);
                auto v=(d.open|d.fix);
                assert(!(permute[d.tag/6][v]&~cover[d.left&4095])&&!(permute[6+d.tag%6][v]&~cover[d.right&4095]));
                assert((d.open&(1u<<root))&&!(d.fix&(1u<<root))&&popcount(d.fix)<=2);
                pairs+=1<<popcount(d.open);
                data[j]=z;
            }
        }
        // Compare every 97th job with the original orbit and plane calculation.
        for(int i=0;i<m;i+=97){
            Sites11 x{};int n=0;
            for(State w=fast::keys[l+i]|S->inside;w;w&=w-1)x[n++]=countr_zero(w);
            submit(x,n);
            auto t=jobs.back(),r=unpack(data[i]);jobs.pop_back();
            assert(t.left==r.left&&t.right==r.right&&t.free==r.free&&t.fix==r.fix&&t.tag==r.tag);
        }
        // Cluster related columns with a stable two-pass counting sort.
        auto key=[](Card t)->unsigned{
            return (min(t.l,t.r)<<5)|((max(t.l,t.r)>>7)&31);
        };
        for(int shift:{0,12}){
            int count[4096]{};
            for(int j=0;j<m;j++)count[(key(data[j])>>shift)&4095]++;
            int n=0;for(int& i:count){int x=i;i=n;n+=x;}assert(n==m);
            for(int j=0;j<m;j++){
                unsigned k=(key(data[j])>>shift)&4095;
                buf[count[k]++]=data[j];
            }
            data.swap(buf);
        }
        assert(fwrite(data.data(),sizeof(Card),m,fd)==m);
    }
    assert(!fclose(fd));
    cout<<"jobs "<<b-a<<" products "<<pairs<<" seconds "<<now()-t0<<endl;
}
inline Row pairjoin(Task t,const double*h){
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
    return ans;
}
using Part=array<i64,4>;
void compute(const string& path, const string& dest,int a,int b){
    const int roots=2;
    int fd=open(dest.c_str(),O_RDWR|O_CREAT,0600);assert(fd>=0);
    const size_t bytes=S->order[10]*roots*sizeof(Part);assert(!ftruncate(fd,bytes));
    Part *out=(Part*)mmap(nullptr,bytes,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);assert(out!=MAP_FAILED);
    assert(!close(fd));
    vector<Card> data(tile);
    vector<Row> buffer(tile);
    ifstream params("work/direct.par");assert(params);
    for(auto [k,f]:fields){
       int id;double wt[4],ctrl[2];params>>id;assert(id==k);
       for(double& v:wt)params>>v;for(double& v:ctrl)params>>v;assert(params);
       auto x=(marker==1?buffered_halves(f):halves(f));
       auto z=pairjoin({-1,0,0,0,CENT-1,0},x.get());
       for(int r=0;r<2;r++)assert(abs(ctrl[r]/z[r]-1)<0x1p-31);
       cout<<"computed halves "<<k<<" seconds "<<now()-t0<<endl;
       FILE *plan=fopen(path.c_str(),"rb");assert(plan);
       for(int l=a;l<b;l+=tile){
           int m=min(tile,b-l);
           assert(fread(data.data(),sizeof(Card),m,plan)==m);
           vector<unsigned char> seen(m);
           for(int j=0;j<m;j++){
              int u=int(data[j].id)-l+a;
              assert(0<=u&&u<m&&!seen[u]);seen[u]=1;
           }
           const double* row=x.get();
           #pragma omp parallel for schedule(dynamic,128)
           for(int j=0;j<m;j++){
               Task t=unpack(data[j]);buffer[t.id-l+a]=pairjoin(t,row);
           }
           #pragma omp parallel for schedule(static)
           for(int j=0;j<m;j++){
              if(roots==1)assert(buffer[j][1]==0.);
              for(int r=0;r<roots;r++){
                 double c=buffer[j][r];assert(c>0&&isnormal(c));
                 auto& y=out[(j+l)*roots+r];if(k==0)y={};
                 for(int t=0;t<4;t++){
                   bool up=t&1;double v=nextafter(c*wt[t],up?INFINITY:-INFINITY);
                   assert(abs(v)<10*grid);y[t]+=up?i64(ceil(v)):i64(floor(v));
                 }
              }
           }
           if(!((l-a)/tile%24))cerr<<"field "<<k<<" completed "<<l+m-a<<" of "<<b-a<<" at "<<now()-t0<<endl;
       }
       assert(getc(plan)==EOF&&feof(plan));assert(!fclose(plan));
       if(marker==1&&k==3&&getenv("CHECK4")){assert(!msync(out,bytes,MS_SYNC));assert(!system("sha256sum --check work/partial1.sha >>work/check4.log"));}
       cout<<"field "<<k<<" total "<<now()-t0<<endl;
    }
    i64 mx=0,nonempty=0;
    for(int j=a;j<b;j++){
       i64 row=0;
       for(int r=0;r<roots;r++){
           auto [l,h,c,d]=out[j*roots+r];assert(l>0&&l<=h&&h<=grid&&c<=d);
           row+=max({h,abs(c),abs(d)});
       }
       mx=max(mx,row);
       if(marker||j)nonempty=max(nonempty,row);
    }
    assert(nonempty<4'400'000'000'000'000LL&&mx<3*grid);
    assert(!msync(out,bytes,MS_SYNC));assert(!munmap(out,bytes));
    cout<<"max "<<mx<<" nonempty "<<nonempty<<endl;
}
int main(int argc,char**argv){
    assert(argc==2||argc==4||argc==5);int k=atoi(argv[1]);
    t0=now();prepare(k);
    int a=argc>=4?atoi(argv[2]):0,b=argc>=4?atoi(argv[3]):S->order[10];
    assert(0<=a&&a<b&&b<=S->order[10]);
    string base=argc==5?argv[4]:one::name(k);
    layout(a,b);graph();link();
    size_t cap=1;
    for(int i=cut;i<N;i++)cap=max(cap,dag[i].size()*pats[i].size());
    for(int i=0;i<cut;i++)cap=max(cap,volume[i]);
    cout<<"two buffers "<<cap*16<<" bytes"<<endl;
    assert(cap*16<5'000'000'000ULL);
    string file=base+".cards";record(file,a,b);
    compute(file,base+".vals",a,b);
    assert(!unlink(file.c_str()));
    cout<<"ready "<<k<<" "<<a<<" "<<b<<" time "<<now()-t0<<endl;
}
