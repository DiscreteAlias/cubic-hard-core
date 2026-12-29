void Data::solve(){
    int m=G.size();
    vector<double> a(m,.3),b(m),p(m,1),q(m);
    double rho=1;
    bool grow=false;
    for(int iter=1;iter<=132;iter++){
        double mx=0,err=0;
        #pragma omp parallel for reduction(max:mx,err)
        for(int i=0;i<m;i++){
            double t=1,s=0;
            for(int v:G[i])if(v>=0){s+=p[v];t*=1+a[v];}
            double r=1/t;
            err=max(err,abs(r-a[i])); b[i]=.44*a[i]+.56*r;
            q[i]=r/(1+r)*s; mx=max(mx,q[i]);
        }
        if(iter<=110){rho=mx;grow=rho>1;}
        double offset=iter>110?(grow?-1.e-6:1.e-6):0.;
        #pragma omp parallel for
        for(int i=0;i<m;i++)q[i]=q[i]/rho+offset;
        a.swap(b);p.swap(q);
        if(iter%22==0)cout<<setprecision(12)<<"proposal "<<iter<<" "<<rho<<" err "<<err<<endl;
    }
    vector<double>().swap(b);vector<double>().swap(q);
    constexpr I S=10000000000000000LL;
    vector<array<I,2>> box(m);
    for(double scale : {0.0002,0.00002,0.000002,0.0000002}){
        double tau=scale;
        for(int i=0;i<m;i++){
            double h=tau*(1+a[i])*p[i];
            I l=llround(S*(a[i]-h)),u=llround(S*(a[i]+h));
            if(l<0||l>2*S||u<0||u>2*S||(grow?u>S:l>=u))throw runtime_error("box range");
            box[i]={l,u};
        }
        I margin=2*S,bound=0,pos=0;
        #pragma omp parallel for reduction(min:margin) reduction(max:bound) reduction(+:pos)
        for(int i=0;i<m;i++){
            auto [l,u]=box[i];
            I fu=S,fl=S,h=0;
            for(int j:G[i])if(j>=0){
                auto [x,y]=box[j];
                fu=I((W(fu)*S+(grow?S+y-1:0))/(S+y));
                fl=I((W(fl)*S+(grow?0:S+x-1))/(S+x));
                if(!grow)h+=I((W(u)*(y-x)+S+x-1)/(S+x));
            }
            pos+=l<u;
            if(grow)margin=min({margin,l-fu,fl-u});
            else {
                margin=min({margin,fu-l,u-fl});
                W r=(W(h)*100000000+(u-l)-1)/(u-l);
                bound=max(bound,I(min(r,W(1000000000))));
            }
        }
        cout<<"box scale "<<tau<<" min slack "<<margin<<" / "<<S<<" rate "<<bound<<" / 100000000 separated "<<pos<<" seed "<<box[0][0]<<" "<<box[0][1]<<endl;
        if(margin>0 && (grow?box[0][0]<box[0][1]:bound<100000000)){
            cout<<(grow?"PERSISTENT GAP":"LOCAL CONTRACTION")<<" VERIFIED mode "<<mode<<endl;
            if(grow){
                vector<array<I,2>>().swap(box);
                vector<double>().swap(a);vector<double>().swap(p);
                gap(G,.70*sqrt(rho-1));
            }
            return;
        }
    }
    throw runtime_error("no verified inequality");
}
