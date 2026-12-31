#include "../adjusted/audit/direct.hpp"

// The third-weight test normalizes the value by 0.99 before the
// recursion. The other three runs use the original scale.
#ifdef THIRD
constexpr int divisor=1, normalizer=9900;
#else
constexpr int divisor=4, normalizer=10000;
#endif
constexpr int W=divisor*K;
using Mesh=array<int,W>;
using Both=array<Mesh,2>;

// Keep every original line. Added lines dominate the original envelope.
Mesh expand(const Line& v) {
    Mesh a{};
    for(int j=0;j<W;++j) {
        int i=j/divisor,b=j%divisor;
        a[j]=((divisor-b)*v[i]+b*v[min(i+1,K-1)]+divisor-1)/divisor;
    }
    return a;
}

// Check the lower endpoint and each knot of the numerator at B*t/divisor=n/d.
// On ties take the smallest minimizing slope, which applies to the right.
I knots(const Mesh& u,const Mesh& v) {
    I n=B,d=33*divisor,best=0;
    int prev=W;
    for(;;) {
        int i=0;
        I num=d*u[0],den=d*v[0];
        for(int k=1;k<W;k++) {
            if(d*u[k]+k*n<num) {
                num=d*u[k]+k*n;
                i=k;
            }
            den=min(den,d*v[k]+k*n);
        }
        assert(i<prev && den>0);
        best=max(best,(num*L+den-1)/den);
        if(!i) return best;
        prev=i;
        n=u[0]-u[i];d=i;
        for(int k=1;k<i;k++) if((u[k]-u[i])*d<n*(i-k)) {
            n=u[k]-u[i];d=i-k;
        }
        assert(n>0);
    }
}

int main(int argc,char** argv) {
    assert(argc==7);
    depth=8;
    q=9738;
    int early=atoi(argv[5]),late=atoi(argv[6]);
    assert((early==0 || early==10000) && 1000<=late && late<=10000);
    if(normalizer==9900) assert(early==10000 && late==3334);
    cout<<"early "<<early<<" late "<<late<<" in ten-thousandths"<<endl;
    read_grid(argv[2]);
    auto rows=walk(argv[1]);
    auto base=read_table<Base>(argv[3]);
    auto proposal=read_table<Line>(argv[4]);
    cout<<"horizon "<<depth<<", eta "<<q<<", grid "<<M<<", mark "<<cut<<" through "<<stop-1<<endl;
    cout<<"slopes "<<W<<endl;
    vector<Mesh> close(N),endprice(N),terminal(N);
    for(int r=0;r<N;++r) {
        assert(base[r][1]==base[r][2]);
        for(auto& line:base[r]) for(int a:line) assert(a>=B/10000 && a<=12*B);
        for(int k=0;k<K;++k) assert(proposal[r][k]>=base[r][1][k] && proposal[r][k]<=14*B);
        terminal[r]=expand(proposal[r]);
    }
    vector<Both> prev(N),next(N);
    for(int r=0;r<N;++r) {
        if(rows[r].d==5) {
            Mesh sum{};
            for(int a:rows[r].v) for(int k=0;k<W;++k) sum[k]+=terminal[a][k];
            int lo=max(cut,rows[r].first);
            auto weight=[&](Mesh& out,int factor) {
                if(factor==0) return;
                I den=I(normalizer)*10000, num=I(q)*factor;
                // The marked grid divides by eta. Multiply back by eta
                // times the normalized price and round the slope down.
                int mul=den*L/num;
                assert(mul>=L && mul<=11*L);
                cover(out,sum,lo,stop,true,mul);
                for(auto& v:out) v=(num*v+den-1)/den;
            };
            weight(close[r],early);
            weight(endprice[r],late);
        }
    }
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
                Mesh sum{};
                for(int skip=0;skip<(r.d==5?5:1);++skip) {
                    Mesh candidate{};
                    for(int j=0;j<r.d;++j) if(r.d<5 || j!=skip)
                        for(int k=0;k<W;++k) candidate[k]+=prev[r.v[j]][0][k];
                    for(int k=0;k<W;++k) sum[k]=max(sum[k],candidate[k]);
                }
                if(sum[0]) cover(f,sum,0,(694*M*min(r.d,4)+999)/1000,false);
            }
            a=f;
            if(r.d==5) {
                Mesh sum{};
                for(int v:r.v) for(int k=0;k<W;++k) sum[k]+=prev[v][1][k];
                if(sum[0]) {
                    int lo=r.first;
                    cover(f,sum,lo,int(grid.size()),false);
                    cover(a,sum,lo,cut+1,false);
                    cover(a,sum,max(lo,stop-1),int(grid.size()),false);
                }
                for(int k=0;k<W;++k) a[k]=max(a[k],(m==1?endprice:close)[u][k]);
            }
            for(const auto& line:next[u]) for(int c:line) {
                assert(c>=0 && c<=14*B);
                peak=max(peak,c);
            }
        }
        swap(prev,next);
        cout<<"depth "<<m<<" peak "<<peak<<endl;
    }
    I f=0,a=0;
    int fr=-1,ar=-1;
    for(int r=0;r<N;++r) {
        I u=knots(prev[r][0],expand(base[r][0])),v=knots(prev[r][1],terminal[r]);
        if(u>f) {f=u;fr=r;}
        if(v>a) {a=v;ar=r;}
    }
    cout<<"millionths fresh/h "<<f<<" at "<<fr<<" after/g "<<a<<" at "<<ar<<endl;
    I normalized=max(a,(L*f+1978518)/1978519);
    if(normalizer!=10000) cout<<"normalizer "<<normalizer<<" in ten-thousandths"<<endl;
    cout<<"upper millionths "<<(normalizer*normalized+9999)/10000<<endl;
}
