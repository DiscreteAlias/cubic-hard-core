// 128 off-center bits. Center present implicitly.
using Mask=__uint128_t;
int weight(Mask x){return __builtin_popcountll(x)+__builtin_popcountll(x>>64);}
const Mask One=1;
Point pt4[128]; map<Point,int> idx4;
Mask m4(Point x){return One<<idx4.at(x);}
Mask inherited=0,free4=0;
struct Shift{
    Mask clear,front;
    Mask mv[16][256],back[16][256],from;
    U votes[8][256];
    inline Mask carry(Mask x)const {
        x&=~clear;
        Mask s=0;
        for(int i=0;i<16;++i)s|=mv[i][(x>>(8*i))&255];
        return s;
    }
    inline U lift(U x)const{
        U s=0;
        for(int i=0;i<8;++i)s|=votes[i][(x>>(8*i))&255];
        return s;
    }
    inline Mask inverse(Mask y)const{
        Mask s=front;
        for(int i=0;i<16;++i)s|=back[i][(y>>(8*i))&255];
        return s;
    }
} D[5][5];
Mask arriving4[6][256];map<Point,int> outer;
Mask unpack(U r){
    Mask s=0;
    for(int i=0;i<6;i++)s|=arriving4[i][(r>>(8*i))&255];
    return s;
}
void init4(){
    int n=0,j=0;
    for(int d=1;d<=4;d++)for(int a=-4;a<=4;a++)for(int b=-4;b<=4;b++)for(int c=-4;c<=4;c++){
        Point y{a,b,c};if(norm(y)!=d)continue;
        pt4[n]=y;idx4[y]=n;
        if(norm(plus_pt(y,standard[0]))<=4)inherited|=One<<n;
        else {
            free4|=One<<n;outer[y]=j;
            for(int t=0;t<256;t++)if(t>>(j%8)&1)arriving4[j/8][t]|=One<<n;
            j++;
        }
        n++;
    }
    assert(n==128&&j==41&&weight(inherited)==87&&~inherited==free4);
    for(int p=0;p<5;p++)for(int a=0;a<5;a++){
        auto&e=D[p][a];Point x=step(standard,direction(a));
        auto f=turn(standard,p,a);
        e.front=m4(x);
        e.clear=m4({-1,0,0});
        for(char k:string(orders[p])){
            if(k-'0'==direction(a))break;
            e.clear|=m4(step(standard,k-'0'));
        }
        auto pt=[&](Point y){
            Point z=x;
            for(int b=0;b<3;b++)for(int k=0;k<3;k++)z[k]+=f[b][k]*y[b];
            return z;
        };
        for(int i=0;i<128;i++){
            Point z=pt(pt4[i]);
            if(norm(z)==0||norm(z)>4)continue;
            int r=idx4.at(z);
            for(int t=0;t<256;t++)if(t>>(r%8)&1)e.mv[r/8][t]|=One<<i;
        }
        for(int i=1;i<63;i++){
            auto z=pt(P[i]);if(outer.count(z))
                for(int t=0;t<256;t++)if(t>>(i%8)&1)e.votes[i/8][t]|=ONE<<outer.at(z);
        }
        auto axis=[](int d){Point q{};q[d/2]=1-2*(d%2);return q;};
        int d=a?a+1:0;
        Point X=axis(d),Y=axis(a?0:2),Z=axis(a?6-2*(d/2)+((32262998>>(5*p+a))&1):4);
        auto dot=[](Point x,Point y){return x[0]*y[0]+x[1]*y[1]+x[2]*y[2];};
        assert(X==x);
        e.from=m4(x);
        for(int i=0;i<128;i++){
            Point q=pt4[i];for(int k=0;k<3;k++)q[k]-=X[k];
            if(norm(q)==0||norm(q)>4)continue;
            int t=idx4.at({dot(q,X),dot(q,Y),dot(q,Z)});
            e.from|=One<<i;
            for(int h=0;h<256;h++)if(h>>(t%8)&1)e.back[t/8][h]|=One<<i;
        }
        assert(weight(e.from)==87);
        assert(e.inverse(inherited)==e.from);
        for(int i=0;i<128;i++){
            Mask z=e.front|(One<<i);
            assert(e.inverse(e.carry(z))==(z&e.from&~e.clear));
            assert(!(e.carry(z)&~inherited));
        }
    }
}
