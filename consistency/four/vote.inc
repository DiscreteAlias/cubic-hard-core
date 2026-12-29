struct Voter{
    vector<unsigned char>last;
    vector<U> yes,no,drop;
    Voter(const Table&M,int ce,int de,int ga,int os):last(M.T.size(),255),yes(M.T.size()),no(M.T.size()),drop(M.T.size()){
        const auto&t=M.T;const int n=t.size();
        for(auto&r:t)for(int a=0;a<5;a++)if(r[a]>=0){
            auto& p=last[r[a]];assert(p==a||p==255);p=a;
        }
        Price price(M,ce,de,ga,os);Count candidates=0,cuts=0;
        #pragma omp parallel for schedule(static) reduction(+:candidates,cuts)
        for(int i=1;i<n;i++){
            Gain g[63]{};assert(last[i]<5);
            U y=M.assess(i,last[i],disk,g,&no[i]),d=0;
            for(U z=y;z;z&=z-1){
                auto x=g[__builtin_ctzll(z)];
                if(x.dh>price.value[i]*x.dt)d|=z&-z;
            }
            yes[i]=y;drop[i]=d;
            candidates+=__builtin_popcountll(y);cuts+=__builtin_popcountll(d);
        }
        cout<<"third shell "<<cuts<<" / "<<candidates<<endl;
    }
    vector<U> choices(const Table&M,int rule){
        auto&t=M.T;int n=t.size();vector<U>keep(n);
        Count all=0,removed=0,mixed=0;
        #pragma omp parallel for schedule(static) reduction(+:all,removed,mixed)
        for(int i=1;i<n;i++){
            U ok=0,ban=0,omit=0;
            for(int a=0;a<5;a++){
                int j=t[i][a];if(j<0)continue;auto& e=D[last[i]][a];
                ok|=e.lift(yes[j]&~drop[j]);
                ban|=e.lift(no[j]);
                omit|=e.lift(drop[j]);
            }
            U eligible=(ok|omit)&~ban;
            U choice=eligible&~(rule==1?omit:rule==2?(omit&~ok):0);
            keep[i]=choice;
            all+=__builtin_popcountll(eligible);
            removed+=__builtin_popcountll(eligible^choice);
            mixed+=__builtin_popcountll(ok&omit&~ban);
        }
        cout<<"fourth shell rule "<<rule<<" omissions "<<removed<<" / "<<all<<" mixed "<<mixed<<endl;
        return keep;
    }
};
