int main(){
    words(8,true);complete_automaton();
    int n=trie.size(),N=8*n;
    vector<int> prev(n,-1);
    for(auto&r:trie)for(int a=0;a<5;a++)if(r[a]>=0){
        int& v=prev[r[a]];assert(v<0||v==a);v=a;
    }
    vector<Row> g(N);
    for(int i=1;i<n;i++)for(int h=0;h<8;h++){
        Row& r=g[8*i+h];r.fill(-1);assert(prev[i]>=0);
        Point s;
        for(int k=0;k<3;k++)s[k]=1-2*((h>>k)&1);
        int d=0;
        for(int a=0;a<5;a++){
            int v=trie[i][a];if(v<0)continue;
            assert(v>0);
            auto f=turn(standard,prev[i],a);
            int w=0;
            for(int j=0;j<3;j++){
                int change=0;
                for(int k=0;k<3;k++)change+=s[k]*f[j][k];
                assert(abs(change)==1);if(change<0)w|=1<<j;
            }
            // Check all three signs by the explicit turn rule as well.
            int dir=a?a+1:0;
            int delta=s[dir/2]*((dir&1)?-1:1);
            int reverse=(32262998>>(5*prev[i]+a))&1;
            Point after=a?Point{delta,s[0],s[3-dir/2]*(reverse?-1:1)}:s;
            for(int j=0;j<3;j++)assert(after[j]==1-2*((w>>j)&1));
            r[d++]=v*8+w;
        }
    }
    cout<<N-8<<'\n';
    for(int u=8;u<N;u++){
        cout<<5-count(g[u].begin(),g[u].end(),-1);
        for(int v:g[u])if(v>=0){assert(v>=8);cout<<' '<<v-8;}
        cout<<'\n';
    }
    cout.flush();assert(cout);
}
