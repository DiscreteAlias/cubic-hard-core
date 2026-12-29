#include "eval.inc"
#include "price.inc"
#include "site4.inc"
#include "vote.inc"
struct Stats{
    unsigned long long volume=0;
    double r=0,h=0;
    U lo=0,hi=0;
};
constexpr U S=1ULL<<48;
struct Test{
    const Table& M;
    const Voter& V;
    const vector<U>& add;
    int depth;
    struct Job{int u;Mask x;};
    Stats leaf(int u){
        auto v=M.get(u);
        return {0,v.R,v.v,0,S};
    }
    Stats combine(Stats *t,int d){
        double r=1,h=0;U a=S,b=S,k=d;
        for(int j=0;j<d;j++){
            auto v=t[j];r*=1+v.r;h+=v.h;k+=v.volume;
            a=(Mask(a)*S+S+v.hi-1)/(S+v.hi);
            b=(Mask(b)*S)/(S+v.lo);
        }
        return {k,1/r,h/(1+r),a,b};
    }
    Stats tree(int u,Mask x,int n){
        if(!n)return leaf(u);
        Stats vals[5];int k=0;auto p=V.last[u];
        for(int a=0;a<5;a++){
            auto &e=D[p][a];if(!(x&e.front))continue;
            int v=M.T[u][a];assert(v>0);
            Mask y=e.carry(x)|unpack(add[v]);
            assert(e.inverse(y)==(x&e.from&~e.clear));
            vals[k++]=tree(v,y,n-1);
        }
        return combine(vals,k);
    }
    vector<Job> frontier;vector<Stats> result;
    Stats top(int u,Mask x,int n,int& at,bool writing){
        if(!n){
            if(writing){frontier.push_back({u,x});return {};}
            return result.at(at++);
        }
        Stats vals[5];int k=0;auto p=V.last[u];
        for(int a=0;a<5;a++){
            auto &e=D[p][a];if(!(x&e.front))continue;
            int v=M.T[u][a];assert(v>0);
            Mask y=e.carry(x)|unpack(add[v]);
            assert(e.inverse(y)==(x&e.from&~e.clear));
            vals[k++]=top(v,y,n-1,at,writing);
        }
        return combine(vals,k);
    }
    Mask seed(){return (inherited&~(m4({-1,0,0})|m4({-2,0,0})))|unpack(add[1]);}
    void report(int n){
        int at=0;int h=min(6,n);
        frontier.clear();
        top(1,seed(),h,at,true);result.resize(frontier.size());
        #pragma omp parallel for schedule(dynamic,32)
        for(int j=0;j<int(frontier.size());j++)result[j]=tree(frontier[j].u,frontier[j].x,n-h);
        auto v=top(1,seed(),h,at,false);
        assert(at==int(frontier.size()));
        cout<<"depth "<<n<<" edges "<<v.volume<<" checks "<<v.volume*88<<" odds "<<v.lo<<" "<<v.hi<<" gap "<<double(v.hi)*S/(S+v.hi)/S-double(v.lo)*S/(S+v.lo)/S<<" ref "<<v.r<<" "<<v.h<<endl;
    }
    void walk(string s){
        int u=1;Mask x=seed();
        for(int j=0;j<int(s.size());j++){
            int a=s[j]-'0';auto&e=D[V.last[u]][a];
            if(!(x&e.front)){cout<<s<<" omitted at "<<j+1<<endl;return;}
            u=M.T[u][a];assert(u>0);
            x=e.carry(x)|unpack(add[u]);
        }
        cout<<s<<" kept"<<endl;
    }
};
#include "scan.inc"
extern "C" void go(const vector<Row>&tr,const vector<int>&id,const vector<Estimate>&A,double rho,string line){
    setup();init4();Table M{tr,id,A,rho};
    istringstream in(line);
    int c,d,g,o,n;
    while(in>>c>>d>>g>>o>>n){
        cout<<"parameters "<<c<<" "<<d<<" "<<g<<" "<<o<<endl;
        Voter v(M,c,d,g,o);
        for(int mode:{1,2}){
            auto choices=v.choices(M,mode);
            Test test{M,v,choices,n};
            for(auto w:{"2340","4241","2430","3241"})test.walk(string("00000010")+w);
            test.walk("332043");test.walk("334303");Scan{M,v,choices}.probe(test.seed());
            for(int k=8;k<=n;k++)test.report(k);
        }
    }
}
