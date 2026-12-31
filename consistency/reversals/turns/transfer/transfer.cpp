// A tighter transfer of the 29-step certificate to completed endpoints.
// Use the table reader from turns/audit and the inputs of turns/ten/repeat.sh.
#include "table.hpp"
using namespace pressure;
using I=int64_t;
using Big=__int128_t;
constexpr I D=100000000, B=1<<22;
constexpr int K=64;
struct Row { int a[K]; };
vector<bool> endpoints(const vector<Node>& graph) {
    vector<int> queue{0};
    vector<bool> reached(N),ending(N);
    reached[0]=true;
    for(size_t i=0;i<queue.size();++i){
        const auto& v=graph[queue[i]];
        for(int j=0;j<5;++j){
            int w=v.dest[j];
            if(w<0)continue;
            if(!reached[w]){
                queue.push_back(w);
                reached[w]=true;
            }
            if(!j || !v.incoming || __builtin_popcount(unsigned(v.mask))<4)continue;
            auto f=axes(v.incoming,j);
            for(int k=0;k<5;++k){
                int x=graph[w].dest[k];
                if(x<0)continue;
                for(int l=0;l<5;++l)
                    if(l!=j && v.dest[l]>=0 && reorient(f,axis[k])==axis[l])
                        ending[x]=true;
            }
        }
    }
    cout<<"reachable "<<queue.size()<<" possible endings "<<count(ending.begin(),ending.end(),true)<<endl;
    assert(queue.size()==305910 && count(ending.begin(),ending.end(),true)==76554);
    return ending;
}
int main(int argc,char**argv) {
    assert(argc==5);
    auto g=read_table(argv[1]);
    ifstream uf(argv[2],ios::binary),hf(argv[3],ios::binary);
    vector<Row> h(N);
    for(auto &r:h){
        assert(hf.read((char*)r.a,sizeof(r.a)));
        for(int a:r.a)assert(B/4<=a && a<=18*B);
        assert(r.a[63]<=3*B/2);
    }
    auto ending=endpoints(g);
    ifstream mesh(argv[4]);
    I P[695],T[695];
    for(int j=0;j<695;++j){
        assert(mesh>>P[j]>>T[j]);
        assert(0<P[j] && P[j]<=D/2 && 0<T[j] && T[j]<D);
    }
    constexpr I b=69314800,step=D/200;
    int count=0,iw=0,jw=0;
    I top=0,direct=0,reverse=0;
    for(int i=0;i<N;i++){
        int data[5][71];
        assert(uf.read((char*)data,sizeof(data)));
        if(!ending[i])continue;
        auto& u=data[0];
        for(int a:u)assert(-2*D<=a && a<=2*D);
        int d=0,m=0;
        int degrees[5]{};
        I arm[6][K]{},grand[K]{};
        for(int j:g[i].dest)if(j>=0){
            int deg=__builtin_popcount(unsigned(g[j].mask));
            degrees[d++]=deg;
            m=max(m,deg);
            for(int v=0;v<K;++v){
                int a=d;
                while(a>1 && arm[a-1][v]<h[j].a[v]){
                    arm[a][v]=arm[a-1][v];
                    --a;
                }
                arm[a][v]=h[j].a[v];
            }
            for(int k:g[j].dest)if(k>=0)
                for(int v:{52,63})grand[v]+=h[k].a[v];
        }
        if(!m)continue;
        ++count;
        for(int x=0;x<d;++x)
            for(int y=x+1;y<d;++y)
                if(degrees[x]<degrees[y])swap(degrees[x],degrees[y]);
        I maxp[6]{},a0=1,b0=1;
        for(int a=1;a<=d;++a){
            a0*=1<<degrees[a-1];
            b0*=1+(1<<degrees[a-1]);
            maxp[a]=D*a0/(a0+b0);
            for(int v=0;v<K;++v)arm[a][v]+=arm[a-1][v];
        }
        I num=1,den=1;
        for(int j=0;j<4;++j){
            I power=1<<(j==3 ? min(degrees[j],3) : degrees[j]);
            num*=power;
            den*=1+power;
        }
        // Lower hull of 16 D U(t), in order of decreasing t.
        int hull[71],n=0;
        for(int v=0;v<=70;++v){
            while(n>=2){
                int a=hull[n-2],c=hull[n-1];
                if((I(u[a])-u[c])*(v-c)>(I(u[c])-u[v])*(c-a))break;
                --n;
            }
            hull[n++]=v;
        }
        int pos=0;
        auto U=[&](I t){
            auto val=[&](int a){return 16LL*u[a]+(a-18)*t;};
            while(pos>0 && val(hull[pos-1])<val(hull[pos]))--pos;
            while(pos+1<n && val(hull[pos+1])<=val(hull[pos]))++pos;
            return val(hull[pos]);
        };
        auto ceildiv=[](I a,I b){assert(a>=0 && b>0);return (a+b-1)/b;};
        for(int j=6;j<min(139*d,694);++j){
            I p=P[j],pl=P[j+1]-1;
            if(p*(33+65*(1<<(d-1)))<33*D)continue;
            if(pl*(1+(2<<m))>D*(1<<m))continue;
            I left=j*step,right=left+step;
            if(left>d*b)continue;
            I lo=U(T[j]+1);
            lo=min<I>(lo,U(T[j+1]));
            assert(lo>0);
            // Compare the fresh complete-turn weight p sqrt(Z) with U.
            I hi=lo+52*(T[j]+1-T[j+1]);
            I zl=max(72*left/100,D*(D-2*p)/(D-p));
            I zh=right-38*right*right/(100*d*D);
            assert(zl>0 && zh>=zl && hi<=16*D);
            while(Big(16*p)*(16*p)*zh*1000000>Big(lo)*lo*D*direct*direct){
                ++direct;assert(direct<=20000);
            }
            while(Big(hi)*hi*D*1000000>Big(16*pl)*(16*pl)*zl*reverse*reverse){
                ++reverse;assert(reverse<=20000);
            }
            I upper=18*D;
            for(int v:{0,8,16,24,32,40,52,63})
                upper=min(upper,ceildiv(D*h[i].a[v],B)+v*(T[j]+1));
            if(16*upper*1000000<=Big(top)*lo)continue;
            int maxarms=d;
            while(maxarms && pl>maxp[maxarms])--maxarms;
            if(!maxarms)continue;
            auto evaluate=[&](bool pending){
                int a=pending?4:maxarms;
                I line=INT64_MAX;
                for(int v=pending?52:0;v<K;++v){
                    line=min(line,ceildiv(D*arm[a][v],B)+v*right);
                }
                for(int v:{52,63}){
                    I bound=ceildiv(D*grand[v],2*B)+v*(a*b-left);
                    assert(bound>0);
                    if(pending)bound=ceildiv(bound*10000,9963);
                    line=min(line,bound);
                }
                return ceildiv(p*line,D);
            };
            I bound=evaluate(false);
            if(maxarms>=4 && left<=4*b && pl*(num+den)<=D*num)
                bound=max(bound,evaluate(true));
            upper=min(upper,bound);
            I ratio=ceildiv(16*upper*1000000,lo);
            if(ratio>top){top=ratio;iw=i;jw=j;}
        }
    }
    assert(uf.peek()==EOF && hf.peek()==EOF && count==76551);
    cout<<"retained rows "<<count<<endl;
    cout<<"fresh/U and U/fresh in thousandths "<<direct<<" "<<reverse<<endl;
    assert(top<=44000000);
    cout<<"F/U ppm "<<top<<" row "<<iw<<" cell "<<jw<<endl;
}
