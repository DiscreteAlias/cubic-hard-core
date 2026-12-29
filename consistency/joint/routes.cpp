// Test all next-step subsets and incoming flags, before quotienting.
#include <walks.hpp>
#include <omp.h>
using Wide = __int128_t;
using Int = int64_t;
constexpr int cap[] = {0,1715730,2117852,2299808,2403682,2470880};
constexpr Int scale = 1000000000000LL;
struct Choice {
    int mask,d;
    array<int,5> dest;
};
vector<Choice> choices;
vector<int> offset,prev_symbol;
int n;

void build() {
    words(8,true);
    complete_automaton();
    n=int(trie.size());
    assert(n==119124);
    prev_symbol.assign(n,-1);
    for(const auto& r:trie) for(int a=0;a<5;a++) if(r[a]>=0) {
        assert(r[a]>0);
        int& v=prev_symbol[r[a]];
        assert(v<0 || v==a);
        v=a;
    }
    offset.resize(n+1);
    for(int i=1;i<n;i++) {
        offset[i]=int(choices.size());
        int last=prev_symbol[i],yes=0;
        assert(last>=0);
        for(int a=0;a<5;a++) if(trie[i][a]>0) yes|=1<<a;
        for(int y=yes;y;y=(y-1)&yes) {
            Choice r={y,__builtin_popcount(y),{}};
            int later=y;
            for(int k=0;k<5;k++) {
                int d=orders[last][k]-'0',a=d?d-1:0;
                if(!(later>>a&1)) continue;
                later^=1<<a;
                auto f=turn(standard,last,a);
                int m=0;
                for(int b=1;b<5;b++) {
                    auto x=step(f,direction(b));
                    for(int t=0;t<5;t++)
                        if((later>>t&1) && step(standard,direction(t))==x) m|=1<<(b-1);
                }
                r.dest[a]=16*trie[i][a]+m;
            }
            assert(!later);
            choices.push_back(r);
        }
    }
    offset[n]=int(choices.size());
    assert(choices.size()==1810719);
}

// Only proposes numbers. The check below recomputes the transition masks.
vector<Int> propose(int b,int t) {
    vector<double> x(16*n,1),y=x;
    double factor[6];
    for(int d=0;d<=5;d++) factor[d]=cap[d]/1.e7*pow(b/10.,d);
    for(int it=0;it<32;it++) {
        double mx=0;
        #pragma omp parallel for reduction(max:mx) schedule(dynamic,2048)
        for(int i=1;i<n;i++) {
            double v[16]={};
            for(int q=offset[i];q<offset[i+1];q++) {
                const auto& r=choices[q];
                double val[5]{};
                for(int a=0;a<5;a++) if(r.mask>>a&1) val[a]=x[r.dest[a]];
                for(int m=0;m<16;m++) {
                    double sum=val[0];
                    for(int a=1;a<5;a++) sum+=val[a]*(m>>(a-1)&1?t/100.:1);
                    v[m]=max(v[m],sum*factor[r.d]);
                }
            }
            for(int m=0;m<16;m++) {
                mx=max(mx,v[m]);
                y[16*i+m]=v[m];
            }
        }
        fill_n(y.begin(),16,0.0); // Skip the empty word.
        for(double& v:y) v=v/mx+1e-10;
        x.swap(y);
    }
    vector<Int> w;
    for(double v:x) {
        assert(0<v && v<2);
        w.push_back(llround(v*scale));
    }
    return w;
}

void certify(int b,int t,int q) {
    const auto w=propose(b,t);
    for(Int v:w) assert(v>0 && v<=2*scale);
    Int tested=0;
    for(int i=1;i<n;i++) {
        int last=prev_symbol[i],rank[6]={};
        for(int k=0;k<5;k++) rank[orders[last][k]-'0']=k;
        for(int y=1;y<32;y++) {
            bool valid=true;
            for(int a=0;a<5;a++) if((y>>a&1) && trie[i][a]<0) valid=false;
            if(!valid) continue;
            Int val[5]={};
            int num=1,den=1,d=0;
            for(int a=0;a<5;a++) if(y>>a&1) {
                ++d;
                num*=b;
                den*=10;
                Frame f=turn(standard,last,a);
                int flag=0;
                for(int u=0;u<5;u++) if((y>>u&1) && rank[direction(u)]>rank[direction(a)]) {
                    // Project the later direction onto the two child transverse axes.
                    int ax=direction(u)/2,s=(direction(u)&1)?-1:1;
                    for(int j=1;j<=2;j++) {
                        int dot=s*f[j][ax];
                        if(dot) flag|=1<<(2*j-2+(dot<0));
                    }
                }
                val[a]=w[16*trie[i][a]+flag];
            }
            for(int m=0;m<16;m++) {
                Int sum=0;
                for(int a=0;a<5;a++) sum+=val[a]*((m<<1)>>a&1?t:100);
                // c_d (b/10)^d sum (t/100)^I W' <= (q/10^5) W.
                Wide left=Wide(cap[d])*num*sum*100000;
                Wide right=Wide(10000000)*den*100*q*w[16*i+m];
                assert(left<=right);
                ++tested;
            }
        }
    }
    assert(tested==28971504);
    cout<<"routes b="<<b<<"/10 t="<<t<<"/100 Q="<<q
        <<"/100000 rows="<<n-1<<" nonempty subset/flag tests="<<tested<<" PASS\n";
}

int main() {
    build();
    certify(10,42,83867);
    certify(11,50,133032);
}
