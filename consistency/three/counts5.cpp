#include "geometry.inc"
int main(int argc,char**argv){
    R=3;init();assert(n==62);
    ifstream f(argv[1]);U mask;mpz_class O,N;long w;
    set<U> distinct;
    int least=atoi(argv[2]);
    while(f>>mask>>O>>N>>w){
        if(6-__builtin_popcountll(mask&63)<least)continue;
        U odd=mask&~((1ULL<<24)-64);
        distinct.insert(canon(odd));
    }
    vector<U> S5(distinct.begin(),distinct.end());
    int nn=int(S5.size());cerr<<"count "<<nn<<endl;
    vector<mpz_class> occ(nn),z(nn);int done=0;
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<nn;i++){
        set<p> H;for(int j=0;j<n;j++)if(S5[i]>>j&1)H.insert({S[j][0],S[j][1],S[j][2]});
        z[i]=count_is(5,H);H.insert({0,0,0});
        occ[i]=z[i]-count_is(5,H);
        assert(0<occ[i]&&occ[i]<z[i]);
        #pragma omp critical
        {
            ++done;if(done%10==0)cerr<<done<<" CPU "<<clock()*1./CLOCKS_PER_SEC<<endl;
            cout<<S5[i]<<" "<<occ[i]<<" "<<z[i]<<endl;
        }
    }
}
