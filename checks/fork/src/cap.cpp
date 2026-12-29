// Exact sum-product over a variable elimination order. No floating point.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
using V=array<int,3>;
int dist(V a,V b={}){return abs(a[0]-b[0])+abs(a[1]-b[1])+abs(a[2]-b[2]);}
struct Step{
    V pt;
    vector<int> next,src;
    vector<pair<int,vector<unsigned>>> factors;
    vector<mpz_class> out;
    unsigned mask=0;
};
int main(){
    set<V> on,remaining;
    for(int x:{-3,3})for(int a=0;a<3;a++){V t{};t[a]=x;on.insert(t);}
    for(int j:{-1,1})for(int a:{1,2}){V t{2,0,0};t[a]=j;on.insert(t);}
    assert(on.size()==10);
    for(int x=-5;x<=5;x++)for(int y=-5;y<=5;y++)for(int z=-5;z<=5;z++){
        V t{x,y,z};if(dist(t)>5)continue;
        bool open=true;
        for(V u:on)open &= dist(t,u)>1;
        if(open)remaining.insert(t);
        else assert(dist(t)<5);
    }
    int n;cin>>n;assert(n==173&&remaining.size()==n);
    vector<Step> g(n);
    map<V,int> rank;
    for(int j=0;j<n;j++){
        V &x=g[j].pt;
        cin>>x[0]>>x[1]>>x[2];assert(remaining.erase(x));
        rank[x]=j;
    }
    vector<int> pieces;
    long long work=0;
    for(int j=0;j<n;j++){
        Step& s=g[j];set<int> nb;
        for(int t=j+1;t<n;t++)if(dist(s.pt,g[t].pt)==1)nb.insert(t);
        for(int r:s.src)for(int a:g[r].next)if(a!=j)nb.insert(a);
        s.next.assign(nb.begin(),nb.end());assert(nb.size()<=20);
        if(nb.empty())pieces.push_back(j);
        else g[s.next[0]].src.push_back(j);
        unsigned t=1<<nb.size();work+=t;s.out.resize(t);
        for(int a=0;a<int(nb.size());a++)if(dist(s.pt,g[s.next[a]].pt)==1)s.mask|=1u<<a;
        for(int r:s.src){
            auto& keys=g[r].next;assert(keys[0]==j);
            s.factors.emplace_back(r,vector<unsigned>(t));
            auto& at=s.factors.back().second;
            for(int h=1;h<int(keys.size());h++){
                int k=lower_bound(s.next.begin(),s.next.end(),keys[h])-s.next.begin();
                assert(s.next[k]==keys[h]);
                for(unsigned m=0;m<t;m++)at[m]|=((m>>k)&1u)<<h;
            }
        }
    }
    cerr<<"residual "<<n<<" separator entries "<<work<<" factors "<<pieces.size()<<endl;
    map<int,vector<array<int,2>>> fields;int nf;cin>>nf;assert(nf==10);
    for(int j=0;j<nf;j++){
        int key;cin>>key;
        map<V,array<int,2>> w;
        for(int l=0;l<5;l++){
            V v;int u,b;cin>>v[0]>>v[1]>>v[2]>>u>>b;
            assert(dist(v)==5&&u>=0&&b>0&&b>=u);
            w[v]={b,u};
        }
        for(auto& s:g){
            V v=s.pt;for(int& a:v)a=abs(a);
            sort(v.rbegin(),v.rend());
            fields[key].push_back(dist(v)==5?w.at(v):array<int,2>{1,1});
        }
    }
    assert(fields.size()==10);
    int j,k;
    while(cin>>j>>k){
        vector<int> spin(n,-1);
        assert(k<=2);
        for(int a=0;a<k;a++){
            V t;cin>>t[0]>>t[1]>>t[2];
            assert(dist(t)>=1&&dist(t)<=3);
            int id=rank.at(t);assert(spin[id]==-1);spin[id]=1;
        }
        for(int r:{0,1}){
            spin[rank.at(V{})]=r;
            for(auto& [h,weight]:fields){
                mpz_class occ;
                for(int l=0;l<n;l++){
                    auto& s=g[l];
                    auto [a,b]=weight[l];if(spin[l]==1)a=0;if(spin[l]==0)b=0;
                    for(unsigned m=0;m<s.out.size();m++){
                        auto& vac=s.out[m];
                        vac=a;occ=(m&s.mask)?0:b;
                        for(const auto& [j,at]:s.factors){
                            auto q=at[m];
                            if(vac!=0)vac*=g[j].out[q];
                            if(occ!=0)occ*=g[j].out[q+1];
                        }
                        if(occ!=0)vac+=occ;
                    }
                }
                mpz_class z(1);
                for(int i:pieces)z*=g[i].out[0];
                cout<<j<<" "<<r<<" "<<h<<" "<<z<<'\n';
            }
        }
        cout.flush();
    }
    assert(cin.eof());
}
