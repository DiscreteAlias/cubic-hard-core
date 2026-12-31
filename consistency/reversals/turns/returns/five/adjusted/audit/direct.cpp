#include "direct.hpp"

I ratio(const Line& a,const Line& b,int hundredths){
    I best=0;
    for(int k=0;k<K;++k) {
        I z=(B*hundredths/100)*k, den=b[k]+z;
        best=max(best, (L*(a[k]+z)+den-1)/den);
    }
    return best;
}

int main(int argc,char** argv) {
    assert(argc==6);
    depth=atoi(argv[5]);
    switch(depth) {
        case 1:q=9400;A=1947889;immediate=1637818;break;
        case 6:q=9738;A=1962473;immediate=1416076;break;
        case 7:q=9738;A=1978519;immediate=1420590;break;
        case 8:q=9875;A=1768515;immediate=1347260;break;
        case 9:q=9970;A=1685933;immediate=1311579;break;
        default: assert(false);
    }
    read_grid(argv[2]);
    auto rows=walk(argv[1]);
    auto base=read_table<Base>(argv[3]);
    auto proposal=read_table<Line>(argv[4]);
    cout<<"horizon "<<depth<<", eta "<<q<<", grid "<<M<<", mark "<<cut<<" through "<<stop-1<<endl;
    vector<Line> close(N);
    vector<Pair> prev(N),next(N);
    I spread=0,init=0,now=0;
    I slack=INT64_MAX;
    int binding=-1,slope=-1;
    for(int r=0;r<N;++r) {
        assert(base[r][1]==base[r][2]);
        for(auto& line:base[r]) for(int a:line) assert(a>=B/10000 && a<=12*B);
        for(int k=0;k<K;++k) assert(proposal[r][k]>=base[r][1][k] && proposal[r][k]<=14*B);
        spread=max(spread,ratio(proposal[r],base[r][1],depth==1?12:3));
        if(rows[r].d==5) {
            Line sum{};
            for(int a:rows[r].v) for(int k=0;k<K;++k) sum[k]+=proposal[a][k];
            int lo=max(cut,rows[r].first);
            cover(close[r],sum,lo,stop,true);
            now=max(now,ratio(close[r],base[r][1],12));
            Line scaled{};
            cover(scaled,sum,lo,stop,true,immediate);
            for(int k=0;k<K;++k) {
                I diff=I(base[r][1][k])*immediate-I(scaled[k])*L;
                if(diff<slack) {slack=diff; binding=r; slope=k;}
            }
        }
    }
    cout<<"spread "<<spread<<" same-slope "<<now<<endl;
    cout<<"direct D "<<immediate<<" slack "<<slack<<" at "<<binding<<"/"<<slope<<endl;
    assert(spread<=A && slack>=0);
    for(int m=1;m<=depth;++m) {
        int peak=0;
        #pragma omp parallel for num_threads(2) schedule(static) reduction(max:peak)
        for(int u=0;u<N;++u) {
            const Row& r=rows[u];
            auto& f=next[u][0];
            auto& a=next[u][1];
            f.fill(0);
            // On a nonfull source, for all incoming flags use the reset flag 0.
            if(r.d) {
                Line sum{};
                for(int skip=0;skip<(r.d==5?5:1);++skip) {
                    Line candidate{};
                    for(int j=0;j<r.d;++j) if(r.d<5 || j!=skip)
                        for(int k=0;k<K;++k) candidate[k]+=prev[r.v[j]][0][k];
                    for(int k=0;k<K;++k) sum[k]=max(sum[k],candidate[k]);
                }
                if(sum[0]) cover(f,sum,0,(694*M*min(r.d,4)+999)/1000,false);
            }
            a=f;
            if(r.d==5) {
                Line sum{};
                for(int v:r.v) for(int k=0;k<K;++k) sum[k]+=prev[v][1][k];
                if(sum[0]) {
                    int lo=r.first;
                    cover(f,sum,lo,int(grid.size()),false);
                    cover(a,sum,lo,cut+1,false);
                    cover(a,sum,max(lo,stop-1),int(grid.size()),false);
                }
                for(int k=0;k<K;++k) a[k]=max(a[k],close[u][k]);
            }
            for(const auto& line:next[u]) for(int c:line) {
                assert(c>=0 && c<=14*B);
                peak=max(peak,c);
            }
        }
        swap(prev,next);
        cout<<"depth "<<m<<" peak "<<peak<<endl;
    }
    int maxdiff=-14*B,reject=0,bad=-1,badk=-1;
    for(int r=0;r<N;++r){
        init=max(init,ratio(prev[r][0],base[r][0],3));
        for(int k=0;k<K;++k) {
            int diff=prev[r][1][k]-proposal[r][k];
            if(diff>maxdiff) {maxdiff=diff;bad=r;badk=k;}
            if (diff>0 && reject<12) cout<<"row "<<r<<" k "<<k<<" deficit "<<diff<<" immediate "<<close[r][k]-proposal[r][k]<<endl;
            reject+=diff>0;
        }
    }
    cout<<"fresh "<<init<<" maxdiff "<<maxdiff<<" at "<<bad<<"/"<<badk<<" failed "<<reject<<endl;
    assert(!reject && init<=A);
    cout<<"PASS "<<depth<<endl;
}
