// Sparse end-to-end checks after building the lookup, outside the counted sweep.
// Binary search under the full stabilizer and reverse-order scalar differences.
namespace scalar {
using Box8 = array<I,8>;
struct Reader {
    one::Space s;
    const U *m;
    Reader(int k):s(k),m(mapping<U>(one::name(k)+".masks",s.order[10])){}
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
        auto vals=!s.kind?plain:s.kind>=4?joint:s.kind==shape(firstID)?single:evens;
        memcpy(a.data(),vals+n,64);
        return a;
    }
};
void verify(int k){
    Reader out(0),left(shape(firstID)),right(shape(otherID)),in(k);
    U pins=T.bit[firstID]|T.bit[otherID];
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
            if(!kept)sample[b]=out.read(x);
            else if(kept==pins)sample[b]=k<4?Box8{}:in.read(x);
            else if(kept==left.s.inside)sample[b]=left.read(x);
            else{
                int h=47;
                while(h>=0&&T.image(kept,h)!=right.s.inside)--h;
                assert(h>=0);
                sample[b]=right.read(T.image(x,h));
            }
        }
        for(int d=1024;d;d>>=1)for(int b=0;b<2048;b++)if(!(b&d))
            for(int t=0;t<8;t++)sample[b][t]-=sample[b+d][t^1];
        for(int b=0;b<2048;b++){
            alignas(32) float res[8];_mm256_store_ps(res,w->entry(b));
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
                    assert(p==res[2*r+h]);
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

