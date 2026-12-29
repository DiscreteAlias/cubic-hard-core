// Sparse end-to-end checks after building the lookup, outside the counted sweep.
// Binary search under the full stabilizer and reverse-order scalar differences.
namespace scalar {
using Box8 = array<I,8>;
struct Reader {
    one::Space s;
    vector<one::Word> storage;const U *m;
    Reader(int k):s(k),storage(s.masks()),m(storage.data()){}
    Box8 read(U x){
        Box8 a{};
        if(x&s.bad)return a;
        U w=x;
        for(int i=1;i<s.ng;i++){
            U v=T.image(x,s.group[i]);if(earlier(v,w))w=v;
        }
        int d=popcount(w);auto lo=m+s.order[d],hi=m+s.order[d+1];
        auto p=lower_bound(lo,hi,w,earlier);
        assert(p<hi&&*p==w);auto n=p-m;
        int len=s.kind==0||s.kind==4||s.kind==5?64:32;
        memcpy(a.data(),bytype[s.kind]+n*len,len);
        return a;
    }
};
void verify(int k){
    map<U,pair<Reader*,int>> index;
    vector<unique_ptr<Reader>> readers;
    U pins=T.bit[firstID]|T.bit[otherID]|T.bit[thirdID];
    for(int t=0;t<22;t++)if(bytype[t]){
        readers.push_back(make_unique<Reader>(t));
        Reader *rd=readers.back().get();
        U kept=pins;
        for(;;){
            for(int g=47;g>=0;g--)if(T.image(kept,g)==rd->s.inside){
                assert(index.emplace(kept,make_pair(rd,g)).second);
                break;
            }
            if(!kept)break;
            kept=(kept-1)&pins;
        }
    }
    auto w=make_unique<Worker>();
    auto sample=make_unique<Box8[]>(2048);
    int checked=0,legal=0,supports=0;Trace z;
    for(int i=0;i<13;i++)for(int j=0;j<2;j++){
        int id=int((fullCount-2)*i/12)+j;
        w->run(id,z);supports++;
        auto& e=w->e;
        U mask=0;
        for(int t:e.x)mask|=T.bit[t];
        assert(mask==(support[id]|pins));
        for(int b=0;b<2048;b++){
            U x=0;for(int t=0;t<11;t++)if(b>>t&1)x|=T.bit[e.x[t]];
            U kept=x&pins;
            x&=~pins;
            if((kept&T.bit[thirdID])&&(kept&T.nbr[thirdID]))sample[b]=Box8{};
            else{
                auto [rd,g]=index.at(kept);
                sample[b]=rd->read(T.image(x,g));
            }
        }
        for(int d=1024;d;d>>=1)for(int b=0;b<2048;b++)if(!(b&d))
            for(int t=0;t<8;t++)sample[b][t]-=sample[b+d][t^1];
        for(int b=0;b<2048;b++){
            
            const auto& a=sample[b];
            U active=0,ban=0;
            for(int t=0;t<11;t++)if(b>>t&1){
                active|=T.bit[e.x[t]];ban|=T.nbr[e.x[t]];
            }
            for(int r=0;r<3;r++){
                I s[4]{};
                for(int t=0;t<4;t++)s[t]=(r==1?0:a[t])+(r==0?0:a[t+4]);
                bool ok=!(ban&active)&&!(r==1&&(ban&T.root));
                assert(ok==(s[1]>0));legal+=ok;checked++;
                for(int h=0;h<2;h++){
                    I n=h?s[3]:-s[2];
                    I den=n>0?s[0]:s[1];
                    float p=!ok?-1000.f:s[0]<=0?5.f:clamp(float(n)/float(den),-5.f,5.f);
                    assert(p==w->value(b,r,h));
                }
            }
        }
        // Evaluate every allowed response in scalar order, independent of vector screening.
        Trace s;unsigned errors=e.errors;bool high=e.high;
        e.errors=0;e.high=false;w->z=&s;
        for(int b=0;b<2048;b++){
            w->check(b,11,3);
            for(int t=0;t<11;t++)if(!(b>>t&1))for(int r=0;r<3;r++)w->check(b,t,r);
        }
        assert(e.errors==errors&&e.high==high);
        z.zero-=s.zero;z.labels-=s.labels;
    }
    assert(!z.zero&&!z.labels&&checked==supports*6144);
    cout<<"scalar "<<k<<" supports "<<supports<<" branches "<<checked<<" legal "<<legal<<" match"<<endl;
}
}

