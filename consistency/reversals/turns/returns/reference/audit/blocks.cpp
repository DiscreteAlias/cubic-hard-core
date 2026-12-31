#include "rows.hpp"
using Marks=array<unsigned,5>;
vector<Marks> events(const Graph& g){
    vector<Marks> flag(N);
    int hits=0,sources=0,arms=0;
    for(int i=0;i<N;++i){
        auto& v=g[i];
        int paths=0,visible=0;
        Point sites[25];
        unsigned mask[5]={};
        for(int a=0;a<5;++a)if(v.child[a]>=0){
            auto& u=g[v.child[a]];
            for(int b=0;b<5;++b)if(u.child[b]>=0){
                Point x=undo(v.in,a,unit(b));
                assert(norm(x)==2);
                ++paths;
                if(find(sites,sites+visible,x)==sites+visible)sites[visible++]=x;
                for(int c=0;c<5;++c)if(c!=a && v.child[c]>=0){
                    Point y=unit(c);
                    for(int k=0;k<3;++k)y[k]-=x[k];
                    if(norm(y)!=1)continue;
                    mask[a]|=1U<<b;
                    // If x touches another arm, that arm must offer x.
                    int offers=0;
                    for(int d=0;d<5;++d)
                        offers+=g[v.child[c]].child[d]>=0 && undo(v.in,c,unit(d))==x;
                    assert(offers==1);
                }
            }
        }
        if(!v.in || v.degree!=4 || paths<9 || visible<6)continue;
        bool source=false;
        for(int a=1;a<5;++a)if(mask[a]){
            auto& u=g[v.child[a]];
            if(u.degree>3)continue;
            if(u.degree==3 && ((a==1 && u.child[0]>=0)||(a==3 && u.child[3]>=0)))continue;
            flag[i][a]=mask[a];
            source=true;
            ++arms;
            for(int b=0;b<5;++b)hits+=(mask[a]>>b)&1;
        }
        sources+=source;
    }
    assert(flag[250353][4]==2);
    cout<<"events sources "<<sources<<" arms "<<arms<<" exits "<<hits<<endl;
    return flag;
}
// eta is in units of 1/E, except zero means kill on completion.
void blocks(const Graph& g,const vector<Marks>& flag,U eta,bool upper,int rounds){
    constexpr U T=100000000000000ULL;
    Vec w(N),next(N);
    for(int i=0;i<N;++i)w[i]=g[i].d*64;
    for(int r=1;r<=rounds;++r){
        U worst=upper?0:2*T;
        int arg=-1;
        for(int i=0;i<N;++i){
            auto& v=g[i];
            U sum=0;
            for(int a=0;a<5;++a)if(v.child[a]>=0){
                int j=v.child[a];
                if(!flag[i][a]){sum+=w[j];continue;}
                auto& u=g[j];
                U plain=0,complete=0;
                for(int b=0;b<5;++b)if(u.child[b]>=0){
                    if((flag[i][a]>>b)&1)complete+=w[u.child[b]];
                    else plain+=w[u.child[b]];
                }
                if(eta)plain+=U((Wide(complete)*E+(upper?eta-1:0))/eta);
                U p=upper?u.p+delta:u.p-delta;
                sum+=scaled(Wide(plain)*p,upper);
            }
            U p=upper?v.p+delta:v.p-delta;
            U val=scaled(Wide(sum)*p,upper);
            assert(val<=(U(1)<<56));
            if(r==rounds){
                if(v.d)assert(w[i]);
                if(!w[i])assert(!upper);
                else{
                    assert(val<=10*w[i]);
                    U ratio=U((Wide(val)*T+(upper?w[i]-1:0))/w[i]);
                    if(upper?ratio>worst:ratio<worst)worst=ratio,arg=i;
                }
            }
            next[i]=upper?max<U>(val,1+v.degree):val;
        }
        if(r==rounds){
            cout<<"eta "<<eta<<" round "<<r<<(upper?" upper ":" lower ")<<worst<<" / "<<T<<" at "<<arg<<endl;
            if(!eta)assert(upper && worst<=985*T/1000);
            else assert(upper ? worst<T : worst>T);
        }
        w.swap(next);
    }
}
int main(int argc,char** argv){
    assert(argc==2);
    auto g=read_graph(argv[1]);
    proposals(g);
    certify(g);
    auto flag=events(g);
    blocks(g,flag,0,true,24);
    blocks(g,flag,E+3985000,false,36);
    blocks(g,flag,E+3986000,true,36);
}
