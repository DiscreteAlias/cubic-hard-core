int main(int argc,char**argv){
    assert(argc==4);
    int mem=stoi(argv[1]),extra=stoi(argv[2]);
    assert(mem==8&&extra==1);
    words(mem,extra);complete_automaton();
    int n=trie.size();
    vector<int> prev(n,-1);
    for(auto&r:trie)for(int a=0;a<5;a++)if(r[a]>=0){
        int& v=prev[r[a]];assert(v<0||v==a);v=a;
    }
    {
        int width=stoi(argv[3]);
        assert(width==13||width==14);
        struct Edge{int layer,ax;};
        vector<Edge>T(5*5*3*width);
        auto offset=[&](int p,int a,int k,int z){return ((5*p+a)*3+k)*width+z;};
        for(int p=0;p<5;p++)for(int a=0;a<5;a++)for(int k=0;k<3;k++)for(int z=0;z<width;z++){
            auto f=turn(standard,p,a);
            auto d=step(standard,direction(a));
            int height=z+d[k],ax=0;
            while(f[ax][k]==0)++ax;
            if(f[ax][k]<0)height=width-1-height;
            T[offset(p,a,k,z)]={height,ax};
        }
        // Check both signs of the physical vertical, without normalizing the input.
        // row[h] is the signed height change of local axis h.
        for(int p=0;p<5;p++)for(int a=0;a<5;a++)for(int k=0;k<3;k++)
        for(int sign:{-1,1})for(int z=0;z<width;z++){
            Point row{};row[k]=sign;
            int sym=a==0?0:a+1;
            int delta=row[sym/2]*(sym%2?-1:1);
            Point child=a==0?row:Point{delta,row[0],
               row[3-sym/2]*(((32262998>>(5*p+a))&1)?-1:1)};
            auto e=T[offset(p,a,k,sign>0?z:width-1-z)];
            assert(child[e.ax]!=0);
            assert(e.layer==(child[e.ax]>0?z+delta:width-1-z-delta));
            assert((0<=e.layer&&e.layer<width)==(0<=z+delta&&z+delta<width));
        }
        vector<int>id(3LL*width*n,-1);vector<int>q;
        auto add=[&](int i,int k,int z){
            int t=(i*3+k)*width+z;
            if(id[t]<0){id[t]=q.size();q.push_back(t);}
            return id[t];
        };
        for(int k=0;k<3;k++)for(int z=0;z<width;z++)if(k||z)add(1,k,z);
        vector<Row>g;
        for(int i=0;i<(int)q.size();i++){
            int t=q[i],u=t/width/3,k=t/width%3,z=t%width;
            assert(prev[u]>=0);
            Row r={-1,-1,-1,-1,-1};int d=0;
            for(int a=0;a<5;a++){
                int v=trie[u][a];if(v<0)continue;
                auto e=T[offset(prev[u],a,k,z)];
                if(e.layer>=0&&e.layer<width)r[d++]=add(v,e.ax,e.layer);
            }
            g.push_back(r);
        }
        vector<int>().swap(id);vector<int>().swap(q);
        cerr<<"width "<<width<<" reachable "<<g.size()<<endl;trie.swap(g);
        quotient();return 0;
    }
}
