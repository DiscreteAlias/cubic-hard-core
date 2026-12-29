#include <set>
struct Scan {
    const Table& M;
    const Voter& V;
    const vector<U>& add;
    struct Path {
        int u=1;
        Mask x;
        Point p{};
        Frame f=standard;
        string w="";
        set<Point> gone={{-1,0,0},{-2,0,0}};
    };
    struct Options {string yes="",no="";};
    using Results=map<Point,Options>;
    int mixed=0;
    void visit(Path r,int left,int steps,Point split,Results* table){
        if(!left&&!steps){
            Results t;
            visit(r,0,5,r.p,&t);
            for(auto&[p,opt]:t)if(opt.yes!=""&&opt.no!=""){
                if(!mixed)cout<<"length "<<r.w.size()<<" prefix "<<(r.w.empty()?"-":r.w)<<" split "<<r.p[0]<<","<<r.p[1]<<","<<r.p[2]<<" target "<<p[0]<<","<<p[1]<<","<<p[2]<<" keep "<<opt.yes<<" omit "<<opt.no<<endl;
                mixed++;
            }
            return;
        }
        int p=V.last[r.u];
        for(int a=0;a<5;a++){
            auto&e=D[p][a];Point q=plus_pt(r.p,step(r.f,direction(a)));
            if(steps&&norm(plus_pt(q,flip(split,1)))!=6-steps)continue;
            if(r.gone.count(q))continue;
            bool ok=r.x&e.front;
            int v=M.T[r.u][a];assert(!ok||v>0);
            if(steps==1){
                assert(v>0);
                auto& rec=(*table)[q];(ok?rec.yes:rec.no)=r.w+char('0'+a);
                continue;
            }
            if(!ok)continue;
            Path s=r;s.u=v;s.x=e.carry(r.x)|unpack(add[v]);
            s.p=q;s.f=turn(r.f,p,a);s.w+=char('0'+a);s.gone.insert(r.p);
            for(char k:string(orders[p])){
                if(k-'0'==direction(a))break;
                s.gone.insert(plus_pt(r.p,step(r.f,k-'0')));
            }
            visit(s,left?left-1:0,left?0:steps-1,split,table);
        }
    }
    void probe(Mask seed){
        Path r;r.x=seed;
        for(int n=0;n<=6&&!mixed;n++){
            visit(r,n,0,{},nullptr);
            cout<<"prefix length "<<n<<" mixed pairs "<<mixed<<endl;
        }
        set<pair<int,Mask>> seen;
        while(seen.emplace(r.u,r.x).second){
            auto&e=D[V.last[r.u]][0];assert(r.x&e.front);
            r.u=M.T[r.u][0];assert(r.u>0);r.x=e.carry(r.x)|unpack(add[r.u]);
        }
        cout<<"straight ray repeats after "<<seen.size()<<" distinct states"<<endl;
    }
};
