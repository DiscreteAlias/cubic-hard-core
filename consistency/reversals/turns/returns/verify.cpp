// Two integer calculations of the relaxed first-charge bound.
#include <cmath>
#define TURNS_VERIFY_LIBRARY
#include "../audit/certify.cpp"
using I=int64_t;
using Vec=array<I,5>;
constexpr I unit=1000000000,den=1000000;
constexpr I A[]={0,166667,211786,229981,240369,247088};
int pop(int mask){return __builtin_popcount(unsigned(mask));}
int marked[5][5][32];
bool eligible[5][32];

int formula(int prev,int hole,int j){
    if(!j || !prev)return 0;
    if(!hole)return 2;
    if((hole<=2)==(j<=2))return 1;
    return 3+int((hole%2==0)^bool(orientation&(1u<<(5*prev+j))));
}
void tables(){
    for(int l=0;l<5;l++)for(int y=1;y<32;y++){
        eligible[l][y]=target(l,y);
        for(int j=0;j<5;j++)if(y>>j&1){
            marked[l][j][y]=marking(l,j,y);
            if(pop(y)==4)assert(marked[l][j][y]==formula(l,__builtin_ctz(31^y),j));
        }
    }
}

// For b in units of 1e-9, a directed root is an integer on the scale
// sqrt(den*b). The double approximation only proposes the integer.
template<bool upper> I directed(I b){
    assert(0<=b && b<=100*unit);
    I z=b*den,r=I(sqrt(double(z)));
    assert(0<=r && r<=316227767);
    if(upper && r*r<z)r++;
    if(!upper && r*r>z)r--;
    assert(r>=0 && r<=316227767);
    assert(upper ? (r*r>=z && (!r || (r-1)*(r-1)<z)) :
                   (r*r<=z && (r+1)*(r+1)>z));
    return r;
}
constexpr I discount_milli[]={0,0,376,279,229,197};
template<bool curved,bool upper> struct Sum {
    I s=0,r=0;
    Sum& add(I b){
        s+=b;
        if(curved)r+=directed<upper>(b);
        return *this;
    }
    void replace(const Sum& gain){s+=gain.s;r+=gain.r;}
    I value(int d)const{
        if(!curved || d<2)return A[d]*s;
        I c=discount_milli[d];
        I eq=min(s,(r*r+(upper?den*d-1:0))/(den*d));
        I combined=((1000-c)*s+c*eq+(upper?999:0))/1000;
        return A[d]*combined;
    }
};

// Try every actual nonempty subset. At each allowable completion
// the relaxation can stop or continue independently on that edge.
template<bool curved,bool upper>
Vec exhaustive(const Node& v,const vector<I>& w,const vector<Vec>& dp){
    using Terms=Sum<curved,upper>;
    Vec best{};
    for(int y=v.mask;y;y=(y-1)&v.mask){
        int d=pop(y);
        Terms sum,gain[5]{};
        for(int z=y;z;z&=z-1){
            int j=__builtin_ctz(unsigned(z)),s=v.dest[j];
            I value=dp[s][marked[v.incoming][j][y]];
            sum.add(value);
            if(eligible[v.incoming][y] && w[s]>value){
                gain[j].s=w[s]-value;
                if(curved)gain[j].r=directed<upper>(w[s])-directed<upper>(value);
            }
        }
        best[0]=max(best[0],sum.value(d));
        if(eligible[v.incoming][y])for(int f=1;f<5;f++){
            Terms t=sum;
            for(int z=flags[f];z;z&=z-1)t.replace(gain[__builtin_ctz(unsigned(z))]);
            best[f]=max(best[f],t.value(d));
        }
    }
    for(int f=1;f<5;f++)best[f]=max(best[f],best[0]);
    return best;
}

// Use order statistics for each size and test all four-arm sources.
template<bool curved,bool upper>
Vec sorted_choices(const Node& v,const vector<I>& w,const vector<Vec>& dp){
    using Terms=Sum<curved,upper>;
    int mask=v.mask,l=v.incoming,d=pop(mask);
    Vec raw{},stop{},out{};
    for(int j=0;j<5;j++)if(mask>>j&1){
        int x=v.dest[j];
        raw[j]=dp[x][0];
        stop[j]=max(w[x],raw[j]);
    }
    Vec order=raw;
    sort(order.begin(),order.end(),greater<I>());
    I best=0;
    Terms prefix;
    for(int k=1;k<=d;k++)best=max(best,prefix.add(order[k-1]).value(k));
    if(d>=4 && l)for(int h=0;h<5;h++)if((mask|(1<<h))==31){
        Terms terms;
        for(int j=0;j<5;j++)if(j!=h)terms.add(dp[v.dest[j]][formula(l,h,j)]);
        best=max(best,terms.value(4));
    }
    out.fill(best);
    if(!l)return out;
    int skip=l==1?0:l==3?3:-1;
    for(int f=1;f<5;f++){
        I high=0,second=0,x=0,y=0,z=0;
        for(int j=0;j<5;j++){
            I value=(flags[f]>>j&1)?stop[j]:raw[j];
            second=max(second,min(high,value));
            high=max(high,value);
            if(j==skip)continue;
            z=max(z,min(y,value));
            y=max(y,min(x,value));
            x=max(x,value);
        }
        out[f]=max(best,A[1]*high);
        if(d>=2)out[f]=max(out[f],Terms{}.add(high).add(second).value(2));
        if(d-int(skip>=0 && (mask>>skip&1))>=3)
            out[f]=max(out[f],Terms{}.add(x).add(y).add(z).value(3));
    }
    return out;
}


template<bool curved,bool upper>
void verify_horizon(const vector<Node>& g,int n){
    const int passes=upper?4:3;
    vector<Vec> dp(N),next(N);
    vector<I> w(N,unit);
    for(int pass=1;pass<=passes;pass++){
        fill(dp.begin(),dp.end(),Vec{});
        for(int step=1;step<=n;step++){
            #pragma omp parallel for
            for(int r=0;r<N;r++){
                auto a=exhaustive<curved,upper>(g[r],w,dp);
                auto b=sorted_choices<curved,upper>(g[r],w,dp);
                assert(a==b);
                for(int f=0;f<5;f++){
                    I z=(a[f]+(upper?den-1:0))/den;
                    assert(0<=z && z<=100*unit);
                    next[r][f]=z;
                }
            }
            dp.swap(next);
        }
        I largest=0,ratio=upper?0:INT64_MAX;
        for(int i=0;i<N;i++){
            I z=dp[i][0];
            largest=max(largest,z);
            if(upper){
                assert(w[i]>=unit/100 && w[i]<=2*unit);
                ratio=max(ratio,(den*z+w[i]-1)/w[i]);
                if(pass==passes){
                    I rate=curved?9972:(n==12?9100:9920);
                    assert(100*den*z<=rate*rate*w[i]);
                }
                w[i]=max(z,unit/100);
            }else{
                if(w[i])ratio=min(ratio,den*z/w[i]);
                if(pass==passes)assert(100*z>=(curved?104:103)*w[i]);
                w[i]=z;
            }
        }
        assert(largest>0 && ratio!=INT64_MAX);
        cout<<(curved?"curvature ":"degree ")<<"horizon "<<n<<" pass "<<pass<<" maximum "<<largest
            <<(upper?" upper ":" lower ")<<ratio<<"/1000000"<<endl;
    }
}
int main(int argc,char**argv){
    assert(argc==2);
    auto g=read_table(argv[1]);
    tables();
    for(int n:{12,15})verify_horizon<false,true>(g,n);
    verify_horizon<false,false>(g,16);
    verify_horizon<true,true>(g,16);
    verify_horizon<true,false>(g,17);
    cout<<"Both maxima agree on every row, flag, step and pass"<<endl;
}
