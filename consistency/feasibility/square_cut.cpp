// Build the unquotiented memory-ten walk cover. Floating point proposes W.
// The proof checks all nonempty subrows with integers.
#include "walks.hpp"
using i64 = int64_t;
using i128 = __int128_t;
constexpr int cap[] = {0,1715730,2117852,2299808,2403682,2470880};
constexpr i64 unit = 1000000000000LL;
constexpr int den = 10000000;

int bitcount(int m) {return __builtin_popcount(m);}

struct Geometry {
    int mask = 0;
    int squares = 0;
    unsigned complete = 0;  // bit y flags an exit set y permitting the target number of squares
};

vector<Geometry> geometry() {
    const int n = trie.size();
    vector<int> last(n,-1);
    for (const auto &r : trie)
        for (int a=0; a<5; ++a) if (r[a]>=0) {
            assert(r[a]>0 && r[a]<n);
            int &t=last[r[a]];
            assert(t<0 || t==a);
            t=a;
        }
    vector<Geometry> g(n);
    for (int i=1; i<n; ++i) {
        assert(last[i]>=0);
        for (int a=0; a<5; ++a)
            if (trie[i][a]>0) g[i].mask |= 1<<a;
        // Which siblings can still reach a common diagonal by both routes?
        int meet[5]={};
        auto route = [&](int a, int b) {
            Frame f=turn(standard,last[i],a);
            for (int k=1; k<5; ++k)
                if (step(f,direction(k)) == step(standard,direction(b)))
                    return trie[trie[i][a]][k]>0;
            abort();
        };
        for (int a=0; a<5; ++a) if (trie[i][a]>0)
            for (int b=0; b<a; ++b)
                if (trie[i][b]>0 && direction(a)/2!=direction(b)/2 &&
                    route(a,b) && route(b,a))
                    meet[a] |= 1<<b;
        int m=g[i].mask;
        for (int y=m; y; y=(y-1)&m) {
            int possible=0;
            for (int a=0; a<5; ++a) if ((y>>a)&1)
                possible += bitcount(meet[a]&y);
            int target=5+3*(bitcount(y)==5);
            assert(possible<=target);
            if (y==m) g[i].squares=possible;
            if (possible==target) g[i].complete |= 1u<<y;
        }
    }
    return g;
}

enum Test {square, degree, growth, entropy_degree, entropy_square, upper};
struct Check {
    Test test;
    const char *name;
    int t100, q100000;
    bool weighted() const {return test==square || test==degree || test==upper;}
    bool penalize(const Geometry &g, int y) const {
        if (test==square || test==entropy_square) return !((g.complete>>y)&1);
        return (test==degree || test==entropy_degree) && bitcount(y)<=3;
    }
    int coefficient(int y) const {return weighted()?cap[bitcount(y)]:den;}
};

template<class T>
T total(const vector<T> &x, int i, int y) {
    T z=0;
    for (int a=0; a<5; ++a) if ((y>>a)&1) z+=x[trie[i][a]];
    return z;
}

void verify(const vector<Geometry> &g, Check c) {
    int n=g.size();
    vector<double> x(n,1), next(n,1);
    i64 power[9]={1}, divisor[9]={1};
    for (int k=1; k<=8; ++k) {
        power[k]=6*power[k-1];
        divisor[k]=5*divisor[k-1];
    }
    for (int it=0; it<38; ++it) {
        double top=0;
        for (int i=1; i<n; ++i) {
            int m=g[i].mask;
            double z=total(x,i,m)*c.coefficient(m);
            if (c.penalize(g[i],m)) {
                z*=c.t100*0.01;
                if (c.test==square || c.test==entropy_square)
                    for (unsigned a=g[i].complete; a; a&=a-1) {
                        int y=__builtin_ctz(a);
                        z=max(z,total(x,i,y)*c.coefficient(y));
                    }
            }
            if (c.test==upper) z*=double(power[g[i].squares])/divisor[g[i].squares];
            next[i]=z;
            top=max(top,z);
        }
        for (int i=1; i<n; ++i) next[i]=next[i]/top+1.e-10;
        x.swap(next);
    }
    vector<i64> w(n);
    for (int i=1; i<n; ++i) {
        assert(x[i]>0 && x[i]<2);
        w[i]=llround(x[i]*unit);
        assert(0<w[i] && w[i]<=2*unit);
    }
    i64 count=0;
    for (int i=1; i<n; ++i) {
        int m=g[i].mask;
        for (int y=m; y; y=(y-1)&m) {
            int t=c.penalize(g[i],y)?c.t100:100;
            // The full row's possible count bounds every actual subrow.
            int k=c.test==upper ? g[i].squares : 0;
            i128 lhs=i128(c.coefficient(y))*t*total(w,i,y)*100000*power[k];
            i128 rhs=i128(den)*100*c.q100000*w[i]*divisor[k];
            assert(lhs<=rhs);
            ++count;
        }
    }
    assert(count==22455479);
    cout<<c.name<<" labels="<<n-1<<" subrows="<<count
        <<" t="<<(c.test==upper?120:c.t100)<<"/100 Q="<<c.q100000<<"/100000 PASS"<<endl;
}

int main() {
    words(10,true);
    complete_automaton();
    assert(trie.size()==1507393);
    auto g=geometry();
    verify(g,{square,"square",13,98820});
    verify(g,{degree,"degree",1,99812});
    verify(g,{growth,"growth",100,435198});
    verify(g,{entropy_degree,"entropy-degree",60,423146});
    verify(g,{entropy_square,"entropy-square",90,425964});
    verify(g,{upper,"square-count",100,370215});
}
