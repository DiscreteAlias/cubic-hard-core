static uint64_t hash_row(uint64_t z) {
    z^=z>>30; z*=0xbf58476d1ce4e5b9ULL;
    z^=z>>27; z*=0x94d049bb133111ebULL;
    return z^(z>>31);
}
vector<int> project(const vector<Row>& g) {
    int n=g.size(); assert(0<n && n<(1<<27));
    vector<uint64_t> h(n,1),next(n);
    for(int k=1;k<=20;k++) {
        #pragma omp parallel for schedule(static)
        for(int x=0;x<n;x++) {
            uint64_t z=0x2a4f31d5018f9c71ULL;
            for(int y:g[x])if(y>=0)z+=h[y];
            next[x]=hash_row(z);
        }
        h.swap(next);
    }
    vector<uint64_t>().swap(next);
    vector<int> ids(n),rep;
    {
        int mask=1;while(mask<n)mask*=2; mask--;
        vector<int> slots(mask+1,-1); rep.reserve(n/3);
        for(int x=0;x<n;x++) {
            int pos=h[x]&mask;
            while(slots[pos]>=0&&h[slots[pos]]!=h[x])pos=(pos+1)&mask;
            if(slots[pos]<0) {
                assert(rep.size()<size_t(mask));
                slots[pos]=x; ids[x]=rep.size();rep.push_back(x);
            } else ids[x]=ids[slots[pos]];
        }
    }
    vector<uint64_t>().swap(h);
    auto colored=[&](int x) {
        Row r=g[x]; for(int& k:r)if(k>=0)k=ids[k];
        sort(r.begin(),r.end()); return r;
    };
    #pragma omp parallel for schedule(static)
    for(int x=0;x<n;x++) {
        if(rep[ids[x]]!=x)assert(colored(x)==colored(rep[ids[x]]));
    }
    cerr<<"equitable classes "<<rep.size()<<"\n"; return ids;
}


// Check all candidate.txt rows, including order, against their last raw representatives.
// project() has already checked multiset equality for every other representative.
void check_projection(const vector<int>& ids,const string& graph,int size) {
    vector<int> rep(size,-1);
    for(int i=0;i<(int)ids.size();++i) { assert(ids[i]>=0&&ids[i]<size); rep[ids[i]]=i; }
    ifstream in(graph); int n,d,w; assert(in>>n); assert(n==size);
    for(int v:rep) {
        assert(v>=0); assert(in>>d); assert(0<=d&&d<=5);
        for(int x:trie[v])if(x>=0) {assert(in>>w);assert(ids[x]==w); --d;}
        assert(!d);
    }
    in>>ws; assert(in.eof());
}
