#include "geometry.inc"
using I=int64_t;
struct Moves{int bits;vector<int>dest;};
int main(int argc,char**argv) {
 R=3;init();assert(n==62);
 ifstream f(argv[1]);U mask;mpz_class O,N;long old;
 while(f>>mask>>O>>N>>old){
    int i=states.size();assert(insertstate(mask)==i);
 }
 int m=states.size();assert(m==25073);
 vector<Moves>M(m);int high=0;
 for(int i=0;i<m;i++){
    U h=states[i];auto& a=M[i];int bits=a.bits=(~h)&63;
    if(__builtin_popcount(bits)==6){high++;continue;}
    for(int y=(-bits)&bits;y;y=(y-bits)&bits){
        U gone=h|(U(1)<<n)|U(bits^y);
        for(int j=0;j<6;j++)if(y>>j&1)a.dest.push_back(ID.at(canon(transform(j,gone))));
    }
 }
 assert(high==1);
 for(int r=2;r<argc;r++){
   int mode=atoi(argv[r]); int holes=mode<0?4:7; int outer=abs(mode);
   vector<I>w(m,100000000),q(m);
   I cp[]{0,1715729,2117852,2299820,2403688,2000000};
   for(int d=1;d<=5;d++){
     if(d<5){
       double lo=0,hi=.5;
       for(int j=0;j<70;j++){double t=(lo+hi)/2;if(pow(d-t,d+1)>t*pow(d+1,d+1))lo=t;else hi=t;}
       cp[d]=ceil(hi*1e7)+1;
     }
     cout<<cp[d]<<" ";
   }
   double worst=0;int step=0;
   for(int iter=0;iter<=75;iter++){
        worst=0;I big=0;
        for(int i=1;i<m;i++){
            auto& a=M[i];int bits=a.bits;
            I v[64]{},upper=0;size_t k=0;
            for(int y=(-bits)&bits;y;y=(y-bits)&bits){
                v[y]=mode<0?0:INT64_MAX;
                for(int j=0;j<6;j++)if(y>>j&1){
                    int to=a.dest[k++];
                    I x=v[y^(1<<j)]+w[to];
                    v[y]=mode<0?max(x,v[y]):min(x,v[y]);
                }
                int k0=__builtin_popcount(y);I b=(k0==5 && (__builtin_popcountll(states[i])<=holes || __builtin_popcountll(states[i]>>24)<=outer))?2470880:cp[k0];upper=max(upper,v[y]*b);
            }
            assert(k==a.dest.size());
            worst=max(worst,double(upper)/w[i]/1e7);
            q[i]=upper;big=max(big,upper);
        }
        if(iter==75)break;
        for(int i=1;i<m;i++) w[i]=max(I(100000),I(llround(1e8*q[i]/big)));
   }
   cout<<"mode "<<mode<<" worst "<<setprecision(12)<<sqrt(worst)<<" full "<<sqrt(worst*2470880./2000000)<<endl;
   if(worst<1){
        ofstream t("outer"+to_string(mode)+".tsv");
        for(int i=1;i<m;i++)t<<states[i]<<" "<<w[i]<<"\n";
        t.close();assert(t);
   }
 }
}
