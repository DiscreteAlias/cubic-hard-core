#include "state.hpp"
// A geometric exit can be supplemented with stricter shell restrictions.
using Hits=vector<array<int,5>>;
int sphere(int a,int b){
    I n=0;
    for(int j:{a,b})n+=(j>0?1:-1)*(abs(j)==1?1:abs(j)==2?5:25);
    return int(n+62);
}
void patterns(const vector<Node>&g,Hits& wide,Hits& shell){
    int mismatch=0,first=-1,one=-1,two=-1;
    for(int i=0;i<N;i++){
        int l=g[i].incoming,sites[125]{},paths=0,visible=0;
        for(int j=0;j<5;j++)if(g[i].dest[j]>=0){
            auto& w=g[g[i].dest[j]];
            for(int k=0;k<5;k++)if(w.mask>>k&1){
                int z=sphere(axis[j],reorient(axes(l,j),axis[k]));
                visible+=sites[z]++==0;
                paths++;
            }
        }
        bool conflict=false;
        for(int j=0;j<5;j++)if(g[i].dest[j]>=0){
            int y=g[g[i].dest[j]].mask;
            bool eligible=l && size_of(g[i].mask)==4 && j && size_of(y)<=3 &&
                (size_of(y)<3 || !((j==1&&(y&1))||(j==3&&(y&8))));
            for(int k=0;k<5;k++)if(y>>k&1){
                int b=reorient(axes(l,j),axis[k]),z=sphere(axis[j],b);
                bool shared=false;
                for(int e=0;e<5;e++)if(e!=j && (g[i].mask>>e&1) && axis[e]==b){
                    shared=true;
                    if(sites[z]!=2){
                        conflict=true;
                        if(first<0)first=i,one=j,two=e;
                    }
                }
                if(eligible && shared){
                    wide[i][j]|=1<<k;
                    if(paths>=9 && visible>=6 && sites[z]==2)shell[i][j]|=1<<k;
                }
            }
        }
        mismatch+=conflict;
    }
    assert(mismatch==0);
    cout<<"corner conflicts "<<mismatch<<" first "<<first<<" arms "<<one<<" "<<two<<endl;
}
I mean(const Node&v,const List&h,const List&x,bool up){
    I d=sum(v,h);
    Z r=0;
    for(int j:v.dest)if(j>=0)r+=Z(x[j])*h[j];
    return I((r+(up?d-1:0))/d);
}
void freq(const vector<Node>&g,const List&h,const Hits&pattern){
    List l(N),u(N),a(N),b(N);
    for(int i=0;i<N;i++)if(h[i]){
        Z low=0,high=0;
        for(int j=0;j<5;j++){
            int x=g[i].dest[j],m=pattern[i][j];if(!m || !h[x])continue;
            I t=0;
            for(int k=0;k<5;k++)if(m>>k&1)t+=h[g[x].dest[k]];
            I d=sum(g[x],h);
            low+=(Z(T)*t/d)*h[x];
            high+=((Z(T)*t+d-1)/d)*h[x];
        }
        I d=sum(g[i],h);
        l[i]=low/d;
        u[i]=(high+d-1)/d;
    }
    for(int k=1;k<=32;k++){
        I low=T,high=0;
        #pragma omp parallel for reduction(min:low) reduction(max:high)
        for(int i=0;i<N;i++)if(h[i]){
            a[i]=mean(g[i],h,l,false);
            b[i]=mean(g[i],h,u,true);
            assert(0<=a[i] && a[i]<=b[i] && b[i]<=T);
            low=min(low,a[i]); high=max(high,b[i]);
        }
        a.swap(l);b.swap(u);
        if(k==32)assert(low>=14000000000LL && high<=15000000000LL);
        if(k%8==0)cout<<"event "<<k<<" "<<low<<" to "<<high<<" / "<<T<<endl;
    }
}
// Check a concrete inconsistency for every cut, independently of the
// proposed fixed point. Two routes to the corner must share one exterior.
void square(const vector<Node>&g,const List&a){
    int i=0;
    for(char c:string("10214414311")){
        i=g[i].dest[c-'0'];
        assert(i>=0);
    }
    assert(i==250353 && g[i].incoming==1 && g[i].mask==27);
    int u=g[i].dest[0],v=g[i].dest[4];
    assert(u==343938 && v==250354);
    assert(g[u].mask==31 && g[v].mask==2);
    assert(reorient(axes(1,0),axis[4])==axis[4]);
    assert(reorient(axes(1,4),axis[1])==axis[0]);
    int x=g[u].dest[4],y=g[v].dest[1];
    assert(x==343942 && y==343949);
    assert(reorient(axes(1,0),reorient(axes(0,4),axis[2]))==-axis[0]);
    assert(g[x].dest[2]==307788 && g[307788].mask==26);
    cout<<"row 250353 route 042 returns to arm 4 with three children"<<endl;
    // Fixed point occupation errors are at most 10^-9.
    I r=(B+999999999)/1000000000;
    I left=a[x]-r,right=a[y]+r;
    assert(Z(left)*(2*B-right)-Z(B)*right>Z(92)*B/1000*(2*B-right)+(2*B-right));
    cout<<"row "<<i<<" reference discrepancy exceeds 0.092"<<endl;
    constexpr I C=100000000;
    List l(N,C/33),h(N,C/2),b(N),c(N);
    for(int k=1;k<=78;k++){
        #pragma omp parallel for
        for(int j=0;j<N;j++){
            I lo=C,hi=C;
            for(int s:g[j].dest)if(s>=0){
                lo=lo*(C-h[s])/C;
                hi=(hi*(C-l[s])+C-1)/C;
            }
            b[j]=lo*C/(C+lo); c[j]=(hi*C+C+hi-1)/(C+hi);
            assert(0<=b[j] && b[j]<=c[j] && c[j]<=C/2);
        }
        l.swap(b);h.swap(c);
        if(k==62 || k==78){
            I gap=l[x]-(h[y]*C+2*C-h[y]-1)/(2*C-h[y]);
            cout<<"depth "<<k+2<<" lower gap "<<gap<<"/"<<C<<endl;
            assert(gap>=(k==62?58150:1008705));
        }
    }
}
int main(int argc,char**argv){
    assert(argc==2);
    auto g=read_table(argv[1]);
    List a(N),h(N);
    propose(g,a,h);test(g,a,h);
    Hits wide(N),shell(N);
    patterns(g,wide,shell);
    freq(g,h,wide);
    freq(g,h,shell);
    assert(shell[250353][4]==2);
    square(g,a);
}
