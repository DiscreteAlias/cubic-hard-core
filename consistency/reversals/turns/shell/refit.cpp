#define SHELL_LIBRARY
#include "check.cpp"
#define TURNS_BLOCK_LIBRARY
#include "../paths/blocks.cpp"

// Generate intercepts only. Recheck every row with sweep.cpp and check.cpp.
int main(int argc,char**argv){
    using namespace pair_check;
    assert(argc==7);
    auto g=read_table(argv[1]);
    Mesh mesh;
    ifstream in(argv[2]);
    for(int j=0;j<=S;j++){
        assert(in>>mesh.p[j]>>mesh.t[j]);
        assert(0<mesh.p[j] && mesh.p[j]<=B && 0<mesh.t[j] && mesh.t[j]<B);
        assert(!j || mesh.t[j-1]>mesh.t[j]);
    }
    // The search used a conservative extra unit at P(0). The independent
    // final sweeps use exactly 1/2 on the certified mesh.
    assert(mesh.p[0]==B/2);
    ++mesh.p[0];
    ifstream table(argv[3],ios::binary);
    vector<Heights> H(N),newer(N);
    assert(table.read(reinterpret_cast<char*>(H.data()),streamsize(sizeof(Heights))*N));
    for(const auto& h:H)for(const auto& d:h){
        assert(d[M]>0 && d[M]<=65000000);
        for(int z:d)assert(-2*B<=z && z<=2*B);
    }
    auto book=shell::load(argv[4]);
    string mode=argv[5];
    assert(mode=="exceptions" || mode=="all");
    int last=mode=="exceptions"?0:3;
    vector<Prices> reduced(N);
    vector<Arm> arms(N);
    vector<char> touch(N,1),rebuild(N),needed(N);
    for(auto& v:g)if(v.incoming && __builtin_popcount(unsigned(v.mask))>=4)
        for(int x:v.dest)if(x>=0)needed[x]=1;
    // The input already passed both older tests. Add the shell inequalities
    // first, then revisit parents and grandparents of changed rows.
    for(int it=0;it<80;it++){
        int failures=0,tested=0,extra=0,blocks=0,shellbad=0;
        vector<char> change(N);
        #pragma omp parallel for
        for(int i=0;i<N;i++){
            if(touch[i])reduced[i]=discount(H[i][0]);
            bool active=!it;
            for(int j:g[i].dest)if(j>=0 && touch[j])active=true;
            rebuild[i]=active;
            if(active&&needed[i])build(g[i],H,mesh,arms[i]);
        }
        #pragma omp parallel reduction(+:failures,tested,extra,blocks,shellbad)
        {
            shell::Totals local{};
            #pragma omp for schedule(dynamic,128)
            for(int i=0;i<N;i++){
                bool two=g[i].incoming && __builtin_popcount(unsigned(g[i].mask))>=4;
                if(two && it){
                    two=false;
                    for(int j:g[i].dest)if(j>=0&&rebuild[j])two=true;
                }
                if(!rebuild[i] && !two)continue;
                newer[i]=H[i];
                auto repair=&newer[i];
                Wide e=INT64_MIN,b=INT64_MIN;
                if(it && rebuild[i]){
                    auto group=collect(g[i],H,reduced);
                    e=test(H[i],repair,group,mesh);
                    ++tested;
                }
                bool f=false;
                if(two){
                    if(it)b=block(g[i],g,arms,mesh,H[i],repair);
                    ++extra;blocks+=b>0;
                    f=shell::inspect(i,g,H,mesh,book,last,local,repair);
                    shellbad+=f;
                }
                if(e>0||b>0||f){change[i]=1;++failures;}
            }
        }
        cerr<<it<<" checked "<<tested<<"/"<<extra<<" failed "<<failures<<" (blocks "<<blocks<<", shell "<<shellbad<<")"<<endl;
        if(!failures){
            extras(g,H);
            ofstream save(argv[6],ios::binary);
            save.write(reinterpret_cast<const char*>(H.data()),streamsize(sizeof(Heights))*N);
            save.close();
            assert(save);
            return 0;
        }
        for(int i=0;i<N;i++)if(change[i]){
            for(auto& d:newer[i])assert(0<d[M] && d[M]<=65000000);
            H[i]=newer[i];
        }
        touch.swap(change);
    }
    abort();
}
