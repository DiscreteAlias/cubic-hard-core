#include "transfer.hpp"
using Coord=array<int,3>;
int main(int argc,char**argv){
    assert(argc==3);
    vector<Coord> patterns={{0,0,5},{0,1,4},{0,2,3},{1,1,3},{1,2,2}};
    vector<p> M;
    for(int i=-1;i<=1;i++)for(int j=-1;j<=1;j++)for(int k=-1;k<=1;k++){
        p h={i,j,k};if(h.l()==1)M.push_back(h);
    }
    int fix=atoi(argv[1]);
    #pragma omp parallel for schedule(dynamic,1)
    for(int ix=0;ix<32;ix++){
        int b=fix<0?ix:fix;
        set<p> H;
        for(int i=-5;i<=5;i++)for(int j=-5;j<=5;j++)for(int k=-5;k<=5;k++){
            p h={i,j,k};if(h.l()!=5)continue;
            Coord z={abs(i),abs(j),abs(k)};sort(z.begin(),z.end());
            int slot=find(patterns.begin(),patterns.end(),z)-patterns.begin();
            assert(slot<5);
            if(!(b>>slot&1))H.insert(h);
        }
        uint64_t mask=stoull(argv[2]); int t=0;
        for(int d=1;d<=3;d++)for(int i=-3;i<=3;i++)for(int j=-3;j<=3;j++)for(int k=-3;k<=3;k++){
            p h={i,j,k};if(h.l()!=d)continue;
            if(mask>>t&1)H.insert(h);
            t++;
        }
        assert(t==62 && (mask&63)==1);
        if(fix<0){
            auto n=count_is(5,H);H.insert({0,0,0});auto t=count_is(5,H);
            #pragma omp critical
            cout<<ix<<" "<<(1.-t.get_d()/n.get_d())<<" "<<(n-t)<<" "<<n<<endl;
        }else{
            H.insert({0,0,0});
            for(int j=0;j<5;j++)if(ix>>j&1)H.insert(M[j+1]);
            auto Z=count_is(5,H);
            #pragma omp critical
            cout<<b<<" "<<ix<<" "<<Z<<endl;
        }
    }
}
