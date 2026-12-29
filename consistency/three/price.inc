struct Price {
    int center,decay,gain=1000,offset=0,sub=0;
    double raw=1.163;
    vector<double> value;
    Price(const Table& M, int ce,int de,int ga=1000,int os=0,int su=0):center(ce),decay(de),gain(ga),offset(os),sub(su),value(M.T.size(),-1e20){
        vector<int>q={0};value[0]=raw;
        for(int k=0;k<(int)q.size();k++) {
            int u=q[k];auto v=M.get(u);
            double next=raw;
            if(u!=0)next=raw+decay*.001*(M.rho*(v.v/v.R-value[u])-raw);
            for(int j:M.T[u])if(j>=0&&value[j]<-1.e10){value[j]=next;q.push_back(j);}
        }
        assert(q.size()==M.T.size());
        for(int i:q){
            auto v=M.get(i);
            value[i]=center*.001+gain*.001*(value[i]-raw)+offset*.001*(v.v/v.R-2*raw);
        }
    }
};
