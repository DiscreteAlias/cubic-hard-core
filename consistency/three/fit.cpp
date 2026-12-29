#include "geometry.inc"
struct Moves{int active;vector<int> ix;};
using I=int64_t;
I best(const Moves& m, const vector<I>&w, U*order=nullptr){
 I v[64]{},code[64]{};
 int z=m.active;size_t k=0;
 for(int y=(-z)&z;y;y=(y-z)&z){
    v[y]=INT64_MAX;
    for(int j=0;j<6;j++)if(y>>j&1){
        int to=m.ix.at(k++);int sub=y^(1<<j);
        I opt=v[sub]+w[to];
        if(opt<v[y]){v[y]=opt;code[y]=(code[sub]<<3)+j;}
    }
 }
 assert(k==m.ix.size());if(order)*order=code[z];return v[z];
}
double cost(int d,double p){
 if(!d)return 0;
 return d*p*(1-pow(p/(1-p),1./d));
}
int main(int argc,char**argv) {
 R=3;init();assert(n==62);
 ifstream f(argv[1]),s(argv[2]);U mask;mpz_class O,N;long w;
 vector<double>P4,P5;
 map<U,double> high;
 while(s>>mask>>O>>N)high[mask]=O.get_d()/N.get_d();
 int missing=0;
 while(f>>mask>>O>>N>>w){
    int i=states.size();assert(insertstate(mask)==i);
    P4.push_back(O.get_d()/N.get_d());
    U key=canon(mask&~((1ULL<<24)-64));
    if(!high.count(key)&&__builtin_popcountll(mask&63)<=1)missing++;
    P5.push_back(high.count(key)?high[key]:.5);
 }
 int m=states.size();assert(m==25073);cerr<<"missing "<<missing<<endl;
 vector<Moves>M(m);
 for(int i=0;i<m;i++){
    U h=states[i];auto& a=M[i];int bits=a.active=(~h)&63;
    for(int y=(-bits)&bits;y;y=(y-bits)&bits){
        U gone=h|(U(1)<<n)|U(bits^y);
        for(int j=0;j<6;j++)if(y>>j&1)a.ix.push_back(ID.at(canon(transform(j,gone))));
    }
 }
 vector<double> peak(7);
 for(int d=1;d<=6;d++){
    double lo=0,hi=.5;
    for(int j=0;j<70;j++){double p=(lo+hi)/2,q=p/(1-p);if(d>(d+1+q)*pow(q,1./d))lo=p;else hi=p;}
    peak[d]=hi;
 }
 for(int r=3;r<argc;r++){
   int mode=atoi(argv[r]);
   vector<I>w(m,100000000),y(m),b(m);
   for(int i=0;i<m;i++){
        int d=__builtin_popcountll(M[i].active);
        double cut=mode/1000.;
        double c;
        if(mode<0)c=cost(d,peak[d]);
        else if(d<5)c=cost(d,peak[d]);
        else{
            double bottom=P5[i]+cut*(P4[i]-P5[i]),top=P4[i]-cut*(P4[i]-P5[i]);
            c=max(cost(d,min(peak[d],bottom)),cost(d,max(peak[d],top)));
        }
        b[i]=ceil(c*1.e7)+1;
   }
   double bestfactor=1e100;
   double factor=0;double dir=1;
   for(int iter=0;iter<=70;iter++){
        double mx=0,raw=0;
        for(int i=0;i<m;i++){
            I t=best(M[i],w);
            double v=t*(b[i]/1e7);
            raw=max(raw,v/w[i]);
            mx=max(mx,v);
            y[i]=llround(v);
        }
        if(raw<bestfactor){bestfactor=raw;factor=mx/1e8;}
        if(iter%10==0)cerr<<mode<<" it "<<iter<<" factor "<<sqrt(raw)<<" max "<<mx/1e8<<endl;
        if(iter==70)break;
        for(int i=0;i<m;i++) w[i]=max(I(1000000),I(llround(1e8*y[i]/mx)));
   }
   cout<<"mode "<<mode<<" contraction "<<setprecision(12)<<sqrt(bestfactor)<<" center "<<w[0]<<" growth squared "<<factor<<endl;
   if(bestfactor<1 && !missing){
        ofstream t("weights"+to_string(mode)+".tsv");
        for(int i=0;i<m;i++){
            U order=0;auto z=best(M[i],w,&order);
            assert(z*b[i]<10000000LL*w[i]);
            t<<states[i]<<" "<<w[i]<<" "<<b[i]<<" "<<order<<"\n";
        }
        t.close();assert(t);
   }
 }
}
