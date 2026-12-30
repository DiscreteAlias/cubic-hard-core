// Penalize alternate turns within runs. All acceptance tests use integers.
#include "walks.hpp"
using i64 = int64_t;
using i128 = __int128_t;
constexpr int cap[] = {0,1715730,2117852,2299808,2403682,2470880};
constexpr i64 unit = 1000000000000LL;
template<class T> using Triple = array<T,3>;

int main() {
    words(10,true);
    complete_automaton();
    int n=trie.size();
    assert(n==1507393);
    vector<int> degree(n);
    for(int s=1;s<n;++s)
        for(int k:trie[s]) degree[s]+=k>0;

    // Run state 0 is empty, 1 is odd, 2 is positive even.
    for(int charge:{1,2}) {
        const int q=charge==1 ? 79686 : 89627;
        vector<Triple<double>> x(n,{1,1,1}),y(n);
        for(int it=0;it<36;++it) {
            double top=0;
            for(int s=1;s<n;++s) {
                auto &r=trie[s];
                double a=r[0]>0 ? x[r[0]][0] : 0, b=0, c=0;
                for(int j=1;j<5;++j) if(r[j]>0) {
                    b+=x[r[j]][1];
                    c+=x[r[j]][2];
                }
                double d=cap[degree[s]]*1.e-7;
                y[s]={d*(a+b),d*(a+(charge==1 ? .3 : 1)*c),
                      d*(a+(charge==2 ? .3 : 1)*b)};
                for(double z:y[s]) top=max(top,z);
            }
            for(int s=1;s<n;++s) for(double &z:y[s]) z=z/top+1.e-9;
            x.swap(y);
        }
        vector<Triple<i64>> w(n);
        for(int s=1;s<n;++s) for(int b=0;b<3;++b) {
            w[s][b]=llround(unit*x[s][b]);
            assert(w[s][b]>0 && w[s][b]<=2*unit);
        }
        for(int s=1;s<n;++s) for(int b=0;b<3;++b) {
            i128 sum=0;
            for(int j=0;j<5;++j) {
                int k=trie[s][j];
                if(k<=0) continue;
                int next=j==0 ? 0 : (b==1 ? 2 : 1);
                sum+=(j!=0 && b==charge ? 3 : 10)*w[k][next];
            }
            assert(sum*cap[degree[s]]*100000<=i128(10000000)*10*q*w[s][b]);
        }
        cout<<"charge="<<charge<<" states="<<3*(n-1)<<" t=3/10 Q="<<q<<"/100000 PASS"<<endl;
    }
}
