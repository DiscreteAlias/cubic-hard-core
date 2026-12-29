// Exact branch recount for the six-point audit. One geometric transfer used on
// both sides by reflection. Storage uses two physical layers of blocked masks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cassert>
#include <ctime>
#include <iostream>
#include <map>
#include <unordered_map>
#include <vector>
#include <sys/resource.h>
#include <gmpxx.h>
using namespace std;
using Pt = array<int,3>;
int norm(Pt p){return abs(p[0])+abs(p[1])+abs(p[2]);}
Pt neg(Pt p){for(int &v:p)v=-v;return p;}
int dist(Pt p,Pt q){for(int i=0;i<3;i++)p[i]-=q[i];return norm(p);}
int kind(Pt p){
    assert(norm(p)==5);
    for(int &v:p)v=abs(v);
    sort(p.begin(),p.end());
    if(p[2]>=4)return 5-p[2];
    if(p[2]==3)return 2+p[0];
    assert((p==Pt{1,2,2}));return 4;
}
using Mask=uint64_t;
struct Arc {int empty,taken;};
struct LayerStep {Pt location; vector<Arc> move; size_t width;};
vector<Pt> layer[6],window;
vector<LayerStep> graph;
vector<int> finalMask;
// First enumerate occupations on h=4. They determine permitted h=5 sites.
// All other steps maintain (forbidden remaining sites, forbidden next layer).
vector<Mask> leaves;
void construct(){
    for(int x=-5;x<=5;x++)for(int y=-5;y<=5;y++)for(int z=-5;z<=5;z++){
        Pt p{x,y,z}; int h=x+y+z;
        if(norm(p)>5)continue;
        if(h>=0)layer[h].push_back(p);
        if(norm(p)<=3)window.push_back(p);
    }
    int edges=0;
    for(int h=0;h<=5;h++){
        assert(layer[h].size()<32);
        if(h)for(Pt a:layer[h])for(Pt b:layer[h-1])edges+=dist(a,b)==1;
    }
    assert(edges==255 && window.size()==63 && layer[0].size()==19);
    auto neighbors=[](Pt p,int h){
        Mask bits=0; int i=0;
        for(Pt q:layer[h]){if(dist(p,q)==1)bits|=1ULL<<i;i++;}
        return bits;
    };
    int w=1<<layer[4].size();
    leaves.resize(w);vector<Mask> masks(w);
    for(int i=1;i<w;i++){
        Pt p=layer[4][__builtin_ctz(i)];
        leaves[i]=leaves[i&(i-1)]|neighbors(p,5);
        masks[i]=masks[i&(i-1)]|neighbors(p,3);
    }
    long total=0,peak=0;
    for(int h=3;h>=1;h--){
        int n=layer[h].size();
        for(Pt p:layer[h]){
            LayerStep st{p,vector<Arc>(masks.size()),0};
            Mask newlyBlocked=neighbors(p,h-1)<<(n-1);
            unordered_map<Mask,int> dict;
            dict.reserve(2*masks.size());
            vector<Mask> out;
            auto rank=[&](Mask a){
                auto b=dict.try_emplace(a,(int)out.size());
                if(b.second)out.push_back(a);
                return b.first->second;
            };
            for(size_t i=0;i<masks.size();i++){
                Mask a=masks[i];
                st.move[i]={rank(a>>1),(a&1)?-1:rank((a>>1)|newlyBlocked)};
            }
            total+=masks.size();peak=max(peak,(long)masks.size());
            st.width=out.size();
            graph.push_back(move(st)); masks.swap(out); --n;
        }
    }
    for(auto a:masks){assert(a<(1ULL<<19));finalMask.push_back((int)a);}
    cerr<<"states "<<total<<" peak "<<peak<<" final "<<masks.size()<<"\n";
}
static_assert(GMP_NUMB_BITS==64);
template<int N> struct Num{
    mp_limb_t words[N]{};
    void add(const Num &y,unsigned multiplier=1){
        if(!multiplier)return;
        auto c=multiplier==1?mpn_add_n(words,words,y.words,N):mpn_addmul_1(words,y.words,N,multiplier);
        assert(!c);
    }
    void scale(unsigned factor){
        auto c=mpn_mul_1(words,words,N,factor); assert(!c);
    }
    mpz_class z()const{mpz_class m;mpz_import(m.get_mpz_t(),N,-1,8,0,0,words);return m;}
};
using Part=Num<4>;
using Sum=Num<8>;
Sum times(const Part &a,const Part &b){Sum s;mpn_mul_n(s.words,a.words,b.words,4);return s;}
using Pair=array<unsigned,2>; // empty, occupied
using Law=array<Pair,5>;
using Pins=map<Pt,unsigned>;
using Moments=map<Pt,Sum>;
constexpr int M=1<<19;
struct Instance{
    vector<Part> base;
    Law activity;
    explicit Instance(Law a):base(leaves.size()),activity(a){
        mpz_class upper=1;
        for(int h=1;h<=5;h++)for(Pt p:layer[h]){
            Pair e=norm(p)<5?Pair{1,1}:a[kind(p)];
            upper*=e[0]+e[1];
        }
        assert(upper<(mpz_class(1)<<256));
        assert(upper*upper*M<(mpz_class(1)<<512));
        for(size_t i=0;i<base.size();i++){
            base[i].words[0]=1; int j=0;
            for(auto p:layer[5]){
                Pair e=a[kind(p)];base[i].scale(e[0]+(((leaves[i]>>j)&1)?0:e[1]));j++;
            }
        }
    }
};
struct Half{
    vector<vector<Part>> before;
    vector<Pair> wt;
    vector<Part> message;
    int sign;
    Pt world(Pt p)const{return sign==1?p:neg(p);}
    Half(const Instance &model,const Pins &pins,int s,bool full):message(M),sign(s){
        vector<Part> current=model.base;
        for(const auto &st:graph){
            Pt p=world(st.location);
            Pair a=norm(p)==5?model.activity[kind(p)]:Pair{1,1};
            if(pins.count(p))a[1-pins.at(p)]=0;
            wt.push_back(a);
            assert(current.size()==st.move.size());
            vector<Part> next(st.width);
            for(size_t i=0;i<current.size();i++){
                auto [k,l]=st.move[i];
                next[k].add(current[i],a[0]);
                if(l>=0)next[l].add(current[i],a[1]);
            }
            if(full && norm(p)<=3)before.push_back(move(current));
            else before.emplace_back();
            current=move(next);
        }
        int j=0;
        for(int a:finalMask)message[remap(a)]=current[j++];
        for(int bit=1;bit<M;bit*=2)
            for(int i=0;i<M;i+=2*bit)for(int k=i;k<i+bit;k++)
                message[k+bit].add(message[k]);
    }
    int remap(int k)const{
        if(sign==1)return k;
        int rev=0; for(int t=0;t<19;t++)rev=2*rev+((k>>t)&1);return rev;
    }
    void reverse(const Half &other,Moments &mom,const mpz_class &total){
        // Transpose of all maps taking us to the dot product with other.
        vector<Sum> adj(M);
        for(int i=0;i<M;i++)copy_n(other.message[i].words,4,adj[i].words);
        for(int b=M/2;b;b/=2)for(int i=0;i<M;i+=2*b)
            for(int k=i;k<i+b;k++)adj[k].add(adj[k+b]);
        vector<Sum> suffix; suffix.reserve(finalMask.size());
        for(int a:finalMask)suffix.push_back(adj[remap(a)]);
        vector<Sum>().swap(adj);
        for(int t=(int)graph.size()-1;t>=0;t--){
            const LayerStep &st=graph[t]; assert(suffix.size()==st.width);
            Pt p=world(st.location); auto [u,v]=wt[t];
            vector<Sum> last(st.move.size());
            if(norm(p)<=3){
                assert(before[t].size()==st.move.size() && u<=1 && v<=1);

                // Use 4x8 limbs only where prefix and suffix can both contribute.
                Sum &res=mom.at(p);
                if(v)for(size_t i=0;i<last.size();i++){
                    int j=st.move[i].taken;
                    if(j<0)continue;
                    mp_limb_t buf[12];
                    mpn_mul(buf,suffix[j].words,8,before[t][i].words,4);
                    assert(!buf[8]&&!buf[9]&&!buf[10]&&!buf[11]);
                    auto c=mpn_add_n(res.words,res.words,buf,8);assert(!c);
                }
            }
            if(t==0)break;
            for(size_t i=0;i<last.size();i++){
                auto [k,l]=st.move[i];
                last[i].add(suffix[k],u);
                if(l>=0)last[i].add(suffix[l],v);
            }
            suffix.swap(last);
            if(!before[t].empty())vector<Part>().swap(before[t]);
        }
    }
};
void evaluate(const Instance &law,const Pins &pins,bool full){
    Half top(law,pins,1,full),bottom(law,pins,-1,full);
    Sum total; Moments m;
    for(Pt p:window)m[p];
    vector<pair<int,Sum*>> center;
    if(full)for(unsigned i=0;i<layer[0].size();i++)if(norm(layer[0][i])<=3)
        center.emplace_back(1<<i,&m.at(layer[0][i]));
    for(int i=0;i<M;i++){
        Sum p=times(top.message[i],bottom.message[i]);
        total.add(p);
        for(auto [bit,ptr]:center)if(!(i&bit))ptr->add(p);
    }
    assert(total.z()>0);cout<<' '<<total.z();
    if(full){
        top.reverse(bottom,m,total.z()); bottom.reverse(top,m,total.z());
        for(auto [pt,w]:m){assert(w.z()<=total.z());cout<<' '<<w.z();}
    }
    cout<<'\n';
}
int main(){
    construct();
    int n;cin>>n;assert(n==10);
    map<int,Instance> fields;
    for(int i=0;i<n;i++){
        Law a;int num; cin>>num;
        for(auto &p:a){cin>>p[1]>>p[0];assert(cin && p[0]>0 && p[1]<=p[0]);}
        fields.emplace(num,Instance(a));
    }
    int tag,b,np,full;
    while(cin>>tag>>b>>np>>full){
        Pins pins;
        for(int i=0;i<np;i++){
            Pt p;unsigned spin;cin>>p[0]>>p[1]>>p[2]>>spin;
            assert(cin && norm(p)==3 && spin<2 && !pins.count(p));pins[p]=spin;
        }
        for(const auto &[id,law]:fields){
            cout<<tag<<' '<<b<<' '<<id;evaluate(law,pins,full);
        }
        cout.flush();rusage r{};getrusage(RUSAGE_SELF,&r);
        cerr<<"tag "<<tag<<" b "<<b<<" peak_KiB "<<r.ru_maxrss<<" cpu_s "<<double(clock())/CLOCKS_PER_SEC<<"\n";
    }
    assert(cin.eof());
}
