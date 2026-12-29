// Direct deletion histories in a full ball. Fixed-point lower bounds on D_n.
// No walk automaton, tables, or numerical optimization are required.
#include <iomanip>
using I=uint64_t;
using W=__uint128_t;
constexpr I Q=I(1)<<30;
struct Value{I lo,hi,d;};
constexpr int N=14;
struct Physical{
    int gone[2*N+3][2*N+3][2*N+3]={};
    int& hole(Point p){
        for(auto k:p)assert(abs(k)<=N+1);
        return gone[N+1+p[0]][N+1+p[1]][N+1+p[2]];
    }
    Physical(){hole({-1,0,0})=1;}
    Value rec(int n,Point x,Frame f,int p,I prob){
        if(!n)return {prob,prob,Q};
        I lo=Q,hi=Q,d=0;
        Point z[5];int h=0;
        ++hole(x);
        for(char c:string(orders[p])){
            int k=c-'0';int a=k?k-1:0;
            Point y=plus_pt(x,step(f,k));z[h++]=y;
            if(!hole(y)){
                auto w=rec(n-1,y,turn(f,p,a),a,prob);
                lo=(lo*(Q-w.hi))>>30;
                hi=(hi*(Q-w.lo)+Q-1)>>30;
                d+=w.d;
            }
            ++hole(y);
        }
        for(auto y:z)--hole(y);
        --hole(x);
        I l=(lo*Q)/(Q+lo);
        I u=(hi*Q+Q+hi-1)/(Q+hi);
        assert(l<=u&&u<=Q/2);
        return {l,u,I((W(d)*l)>>30)};
    }
};
int main(int argc,char**argv){
    assert(argc==4);
    int from=stoi(argv[1]),to=stoi(argv[2]),k=stoi(argv[3]);
    assert(1<=from&&from<=to&&to<=N&&k>=0&&k<=32);
    Physical p;
    for(int n=from;n<=to;++n){
        Value x=p.rec(n,{},standard,0,Q*k/64);
        cout<<n<<" pcut "<<k<<"/64 d "<<x.d<<"/"<<Q<<" decimal "<<setprecision(10)<<double(x.d)/Q<<endl;
    }
}
