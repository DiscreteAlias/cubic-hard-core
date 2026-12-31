// Common mesh-32 terminal weight and flag-zero five-site height.
#include "table.hpp"
using namespace pressure;
using I=int64_t;
using Big=__int128_t;
constexpr I D=100000000, B=1<<22, L=2*B, log_two=5814540;
constexpr int K=64;
struct Point { I a,b; };
bool before(Point p,Point q){return Big(p.a)*q.b<Big(q.a)*p.b;}
struct Ratio {
    I ppm=0;
    int id=-1;
    Point where{};
    void see(int i,Point x,Big a,Big b){
        assert(a>0 && b>0);
        if(a*1000000<=ppm*b)return;
        Big z=(a*1000000+b-1)/b;
        assert(z<INT64_MAX);
        ppm=I(z);id=i;where=x;
    }
    void print(const char* tag) const {
        cout<<tag<<" "<<ppm<<" at row "<<id<<" t="<<where.a<<"/"<<where.b<<endl;
    }
};
// Lower envelope of a_i/S + (i-offset)*t/F. The offset cancels in crossings.
template<int M,int S,int F>
struct Hull {
    int hull[M],n=0;
    Point start[M]{};
    Hull(const int (&a)[M]){
        for(int i=M-1;i>=0;i--){
            Point x{};
            while(n){
                int j=hull[n-1];
                x={I(F)*(I(a[i])-a[j]), I(S)*(j-i)};
                if(n==1 || before(start[n-1],x))break;
                n--;
            }
            hull[n]=i;
            start[n++]=x;
        }
    }
    int first(Point x) const {
        int k=0;
        while(k+1<n && before(start[k+1],x))++k;
        return k;
    }
};
struct Row { int a[K]; };
int main(int argc,char**argv) {
    assert(argc==4);
    auto g=read_table(argv[1]);
    ifstream uf(argv[2],ios::binary),hf(argv[3],ios::binary);
    vector<Row> h(N);
    for(auto &r:h){
        assert(hf.read((char*)r.a,sizeof(r.a)));
        for(int a:r.a)assert(B/4<=a && a<=18*B);
        assert(r.a[63]<=3*B/2);
    }
    Ratio reverse,low,high;
    int count=0;
    for(int i=0;i<N;i++){
        int data[5][71];
        assert(uf.read((char*)data,sizeof(data)));
        auto& u=data[0];
        for(int a:u)assert(-2*D<=a && a<=2*D);
        Hull<71,D,16> U(u);
        int d=0,m=0;
        I grand=0;
        for(int j:g[i].dest)if(j>=0){
            ++d;
            m=max(m,__builtin_popcount(unsigned(g[j].mask)));
            for(int k:g[j].dest)if(k>=0)grand+=h[k].a[63];
        }
        if(!m)continue;
        ++count;
        const I z=I(65)<<(d-1);
        constexpr int top[]={0,51082563,58778667,63598877,66329422,67787971};
        constexpr int middle[]={0,18026183,34330598,48507393,55450127,59360571};
        Point lo{D*33*(2*z-33)/(2*z*z),D},hi{top[m],D},pending{middle[m],D};
        assert(before(lo,hi));
        auto upper=[&](Point left,Point right,int min_slope){
            if(before(right,left))return;
            int a[127]{};
            for(int v=0;v<K;v++)a[63+v]=2*h[i].a[v];
            for(int v=1;v<K;v++){
                int s=v*log_two;
                for(int j:g[i].dest)if(j>=0)s+=h[j].a[v];
                a[63-v]=v<min_slope ? 100*L : s;
            }
            Hull<127,L,1> H(a);
            int k=U.first(left),l=H.first(left);
            auto check=[&](Point x){
                int v=H.hull[l],w=U.hull[k];
                Big ha=Big(x.b)*a[v]+Big(x.a)*(v-63)*L;
                Big ua=Big(x.b)*u[w]*16+Big(x.a)*(w-18)*D;
                if(min_slope==K)reverse.see(i,x,ua*L,ha*(16*D));
                else high.see(i,x,ha*(16*D),ua*L);
            };
            check(left);
            while(k+1<U.n || l+1<H.n){
                bool prev=l+1==H.n || (k+1<U.n && before(U.start[k+1],H.start[l+1]));
                Point x=prev?U.start[k+1]:H.start[l+1];
                if(before(right,x))break;
                if(prev)++k;else ++l;
                check(x);
            }
            check(right);
        };
        upper(lo,hi,K); // reverse ratio U/h over the full interval
        auto cut=[&](I ceiling,int lower_sum){
            Point end{ceiling,D};
            assert(before(lo,end)&&before(end,hi));
            for(Point x:{lo,end}){
                int w=U.hull[U.first(x)];
                Big ua=Big(x.b)*u[w]*16+Big(x.a)*(w-18)*D;
                Big line=Big(x.a)*(grand*1000+63*(I(d)*log_two*1000-I(lower_sum)*L));
                low.see(i,x,line*(16*D),ua*L*(d==5?1000:946));
            }
            lo=end;
        };
        if(d==5){
            cut(3500000,3334);cut(4000000,3198);cut(4500000,3078);
            cut(5000000,2970);cut(5500000,2872);cut(6000000,2783);
        }
        if(d==4){cut(7000000,2620);cut(8000000,2480);}
        if(g[i].incoming && d>=4 && before(lo,pending)){
            assert(before(pending,hi));
            upper(lo,pending,58);
            lo=pending;
        }
        upper(lo,hi,1);
    }
    assert(uf.peek()==EOF && hf.peek()==EOF && count==359219);
    cout<<"retained rows "<<count<<endl;
    reverse.print("U/h ppm");
    low.print("low t ppm");
    high.print("remaining t ppm");
    assert(reverse.ppm<=45782 && max(low.ppm,high.ppm)<=54600000);
}
