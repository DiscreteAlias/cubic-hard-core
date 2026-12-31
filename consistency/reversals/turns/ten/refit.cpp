// Simultaneous marked, eight-path, five-site and nine-path estimates.
// The last full pass checks the entire table with no reliance on the cuts.
#define SHELL_LIBRARY
#include "check.cpp"
#define TURNS_BLOCK_LIBRARY
#include "blocks.cpp"
#include <omp.h>
using namespace shell;
struct Site{int l,h,mask,first,y[5],hi[5];};
vector<Site> all[5][5];
int pc(int x){return __builtin_popcount(unsigned(x));}

void prepare(const char* f){
 ifstream in(f);
 Site a{};
 int n=0;
 while(in>>a.l>>a.h>>a.mask>>a.first){
    for(int& j:a.y)assert(in>>j);
    for(int& j:a.hi)assert(in>>j);
    assert(1<=a.l && a.l<5 && 0<=a.h && a.h<5);
    assert(a.first>=161 && a.first<=555 && !a.y[a.h]);
    int d=0;
    for(int x:a.y){assert(x>=0 && x<32);d+=pc(x);}
    assert(d==9 && pc(a.mask)>=6 && pc(a.mask)<=8);
    all[a.l][a.h].push_back(a);n++;
 }
 assert(n==28465 && in.eof());
}
constexpr int first[]={161,175,189,205,222};
constexpr int stages=5;

struct ArmCache { bool ready=false; Support full; };

Wide check9(int r,const vector<Node>&g,const vector<Heights>&H,const Mesh&mesh,Heights*repair,int& count,vector<const Site*> &active, bool allsites){
 auto&row=g[r];
 Support group[stages];for(auto&v:group)v.fill(INT64_MIN);
 const Site *hit[stages][L]{};
 ArmCache arm[5][32];for(auto&ar:arm)for(auto&a:ar)a.ready=false;
 // Every allowed choice of four arms. An exit mask must fit the successor row.
 for(int h=0;h<5;h++)if((row.mask|(1<<h))==31){
    int j[4]{},z=0;int bits[5]{};
    for(int k=0;k<5;k++)if(k!=h){j[z++]=k;bits[k]=g[row.dest[k]].mask;}
    auto&v=all[row.incoming][h];
    for(int ix=0;ix<int(allsites?v.size():active.size());ix++){
      auto& c=allsites?v[ix]:*active[ix];
      if(c.h!=h)continue;
      if((c.y[0]&~bits[0])|(c.y[1]&~bits[1])|(c.y[2]&~bits[2])|(c.y[3]&~bits[3])|(c.y[4]&~bits[4]))continue;
      count++;
      Support* p[4];
      for(int b=0;b<4;b++){
        int k=j[b],m=c.y[k];
        auto&a=arm[k][m];
        if(!a.ready){
         a.ready=true;
         if(!m){
            // A leaf has zero terminal sum and t = log(2).
            for(int f=0;f<L;f++){
                Wide dy=(f-offset)*(mesh.t[0]+int(f>offset));
                a.full[f]=dy>0?(dy+15)/16:dy/16;
            }
         }else shell::arm(g[row.dest[k]],H,mesh,m,min(139*pc(m),S),1,1,-1,a.full);
        }
        p[b]=&a.full;
      }
      // Round down to a common source interval, then combine at each slope.
      int tag=0;while(tag+1<stages&&first[tag+1]<=c.first)tag++;
      auto&q=group[tag];
      for(int i=0;i<L;i++){Wide u=(*p[0])[i]+(*p[1])[i]+(*p[2])[i]+(*p[3])[i]; if(u>q[i]){q[i]=u;hit[tag][i]=&c;}}
    }
 }
 Wide ans=INT64_MIN;
 for(int f=0;f<stages;f++)if(group[f][0]!=INT64_MIN)
   ans=max(ans,bound(group[f],first[f],mesh,H[r],repair));
 if(allsites){
    active.clear();
    for(int f=0;f<stages;f++)for(auto u:hit[f])if(u&&find(active.begin(),active.end(),u)==active.end())active.push_back(u);
 }
 return ans;
}

int main(int argc,char**argv){
 assert(argc==6 || argc==7);
 static_assert(q==999940 && limit==999850 && pair_check::rate==limit);
 auto g=read_table(argv[1]);Mesh mesh;
 ifstream in(argv[2]);for(int j=0;j<=S;j++)assert(in>>mesh.p[j]>>mesh.t[j]);
 ifstream tb(argv[3],ios::binary);vector<Heights> H(N),next(N);
 assert(tb.read((char*)H.data(),sizeof(Heights)*N));
 assert(tb.peek()==EOF && tb.eof());
 for(const auto& h:H)for(const auto& d:h){
    assert(d[M]>0 && d[M]<=65000000);
    for(int a:d)assert(-2*B<=a && a<=2*B);
 }
 prepare(argv[4]);
 auto book=shell::load(argv[5]);
 vector<vector<const Site*>> active(N);
 vector<Prices> reduced(N);
 vector<pair_check::Arm> arms(N);
 vector<char> touch(N,1),rebuild(N),need(N);
 for(auto&v:g)if(v.incoming&&pc(v.mask)>=4)
    for(int x:v.dest)if(x>=0)need[x]=1;
 double start=omp_get_wtime();bool full=true;
 for(int iter=0;iter<70;iter++){
    // All constraints read H. Each row proposes changes to its own next[r].
    int failed=0,ord=0,pair=0,small=0,nine=0,checked=0;
    Wide bad9=INT64_MIN,worst=INT64_MIN;
    long long instances=0;
    vector<char> diff(N);
    #pragma omp parallel for schedule(dynamic,256)
    for(int r=0;r<N;r++){
        if(full||touch[r])reduced[r]=discount(H[r][0]);
        bool b=touch[r]||full;
        for(int j:g[r].dest)if(j>=0&&touch[j])b=true;
        rebuild[r]=b;
        if(iter&&need[r]&&b)pair_check::build(g[r],H,mesh,arms[r]);
    }
    #pragma omp parallel reduction(+:failed,ord,pair,small,nine,checked,instances) reduction(max:bad9,worst)
    {
    shell::Totals totals{};
    #pragma omp for schedule(dynamic,32)
    for(int r=0;r<N;r++){
        bool two=g[r].incoming&&pc(g[r].mask)>=4;
        bool b=rebuild[r];
        if(two&&!b)for(int j:g[r].dest)if(j>=0&&rebuild[j])b=true;
        if(!b)continue;
        next[r]=H[r];bool flag=false;
        if(iter&&rebuild[r]){
            Wide x=test(H[r],&next[r],collect(g[r],H,reduced),mesh);
            worst=max(worst,x);
            flag=x>0; ord+=flag;checked++;
        }
        if(two){
            if(iter){
                Wide x=pair_check::block(g[r],g,arms,mesh,H[r],&next[r]);
                pair+=x>0;flag|=x>0;
                bool f=shell::inspect(r,g,H,mesh,book,3,totals,&next[r]);
                small+=f;flag|=f;
            }
            int n=0;Wide x=check9(r,g,H,mesh,&next[r],n,active[r],full);
            instances+=n;bad9=max(x,bad9);nine+=x>0;flag|=x>0;
        }
        if(flag){diff[r]=1;failed++;}
    }
    }
    cerr<<iter<<(full?" full ":" cut ")<<"checked "<<checked<<" instances "<<instances<<" fails "<<failed<<" ord "<<ord<<" pair "<<pair<<" five "<<small<<" nine "<<nine<<" gaps "<<worst<<" "<<bad9<<" time "<<omp_get_wtime()-start<<endl;
    if(!failed && full && iter){
        assert(checked==N && instances==241181776 && worst<=0 && bad9<=0);
        extras(g,H);
        if(argc==7){
            ofstream out(argv[6],ios::binary);
            out.write(reinterpret_cast<const char*>(H.data()),streamsize(sizeof(Heights))*N);
            out.close();
            assert(out);
        }
        cout<<"PASS "<<q<<" "<<limit<<endl;
        return 0;
    }
    full=!failed;
    for(int r=0;r<N;r++)if(diff[r]){
        for(auto&d:next[r])assert(d[M]>0&&d[M]<=65000000);
        H[r]=next[r];
    }
    touch.swap(diff);
 }
 return 1;
}
