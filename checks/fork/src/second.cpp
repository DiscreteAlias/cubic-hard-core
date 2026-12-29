// Independent confirmation of candidate branch totals on the diagonal split.
// The central bit of the compatible-block index is one for a vacancy.
#define main unused_hull_main
#include "../../a11hull/layers.cpp"
#undef main
int main(){
    construct();
    int n;cin>>n;assert(n==10);
    map<int,Instance> fields;
    for(int i=0;i<n;i++){
        Law a;int num;cin>>num;
        for(auto &p:a){cin>>p[1]>>p[0];assert(cin&&p[0]>0&&p[1]<=p[0]);}
        fields.emplace(num,Instance(a));
    }
    int k,t,b,np;
    while(cin>>k>>t>>b>>np){
        Pins pins;
        unsigned mask=0,value=0;
        for(int i=0;i<np;i++){
            Pt p;unsigned spin;cin>>p[0]>>p[1]>>p[2]>>spin;
            assert(cin && norm(p)<=3 && spin<2 && !pins.count(p));pins[p]=spin;
            if(p[0]+p[1]+p[2]==0){
                auto f=find(layer[0].begin(),layer[0].end(),p);assert(f!=layer[0].end());
                unsigned bit=1u<<(f-layer[0].begin());
                mask|=bit;if(!spin)value|=bit;
            }
        }
        for(const auto &[i,f]:fields){
            Half plus(f,pins,1,false),minus_half(f,pins,-1,false);
            Sum z;
            for(unsigned u=0;u<M;u++)if((u&mask)==value)
                 z.add(times(plus.message[u],minus_half.message[u]));
            assert(z.z()>0);
            cout<<k<<' '<<t<<' '<<b<<' '<<i<<' '<<z.z()<<'\n';
        }
        cout.flush();
    }
    assert(cin.eof());
}
