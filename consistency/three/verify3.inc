// Rebuild the overlap maps in the opposite direction to the constructor.
void Data::check() {
    struct View { U back[8][256],from,to,drop; };
    vector<array<View,5>> v(5);
    U back=site({-1,0,0});U stepbit[5];
    for(int p=0;p<5;p++)for(int a=0;a<5;a++) {
        int d=a==0?0:a+1;
        auto &r=v[p][a];
        auto axis=[](int d) {Point y{};y[d/2]=1-2*(d%2);return y;};
        Point x=axis(d),y=axis(a?0:2),z=axis(a?6-2*(d/2)+((32262998>>(5*p+a))&1):4);
        stepbit[a]=site(x);
        auto dot=[](Point x,Point y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];};
        r.drop=1|site(axis(1));
        for(char t:string(orders[p])){if(t-'0'==d)break;r.drop|=site(axis(t-'0'));}
        for(int i=0;i<63;i++) {
            Point h=P[i];for(int t=0;t<3;t++)h[t]-=x[t];
            if(norm(h)>3)continue;
            int j=num.at({dot(h,x),dot(h,y),dot(h,z)});
            r.from|=ONE<<i;r.to|=ONE<<j;
            for(int b=0;b<256;b++)if(b>>(j%8)&1)r.back[j/8][b]|=ONE<<i;
        }
        assert(r.to==nextknown && __builtin_popcountll(r.from)==38);
    }
    Count edges=0;
    assert(states[0].u==1 && last[1]==0);
    int m=G.size();
    #pragma omp parallel for reduction(+:edges)
    for(int k=0;k<m;k++){
        auto [x,u,link]=states[k];
        assert((x&1) && !(x&back));
        for(int a=0;a<5;a++){
            int child=G[k][a];const auto &r=v[last[u]][a];
            assert((child>=0)==bool(x&stepbit[a]));
            if(child<0)continue;
            assert(child<m);
            auto [y,w,l]=states[child];
            assert(w==tr[u][a] && w>=0 && last[w]==a);
            U translated=0;
            for(int j=0;j<8;j++)translated|=r.back[j][(y>>(8*j))&255];
            assert(translated==(x&r.from&~r.drop));
            edges++;
        }
    }
    cout<<"overlap verified edges "<<edges<<" site equalities "<<(38*edges)<<endl;
    vector<State>().swap(states);vector<unsigned char>().swap(last);
}
