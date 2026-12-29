#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
struct p {int x,y,z;int s() const{return x+y+z;} int l() const {return abs(x)+abs(y)+abs(z);} int d(p v)const{return abs(x-v.x)+abs(y-v.y)+abs(z-v.z);} bool operator<(p v)const{return tie(x,y,z)<tie(v.x,v.y,v.z);}};
struct cnt {
 uint64_t a[3]={};
 cnt(uint64_t b=0){a[0]=b;}
 void add(const cnt& w,int s){unsigned __int128 c=0; for(int i=0;i<3;i++) {c+=a[i]+((unsigned __int128)w.a[i]<<s); a[i]=c;c>>=64;} assert(c==0);}
 mpz_class Z(){mpz_class z;mpz_import(z.get_mpz_t(),3,-1,8,0,0,a);return z;}
};
using U=uint64_t;
mpz_class count_is(int r,const set<p>& holes) {
 vector<p>A,B;
 for(int i=-r;i<=r;i++)for(int j=-r;j<=r;j++)for(int k=-r;k<=r;k++){p v{i,j,k};if(v.l()<=r && !holes.count(v)) (v.l()%2?B:A).push_back(v);}
 sort(A.begin(),A.end(),[&](p a,p b){return a.s()==b.s()?a.x==b.x?a.y>b.y:a.x>b.x:a.s()>b.s();});
 vector<int> last(B.size(),-1); int t=0;
 for(p a:A){for(int i=0;i<int(B.size());i++)if(a.d(B[i])==1)last[i]=t; t++;}
 vector<int> b(B.size(),-1); U avail=~0ULL;t=0;
 vector<U> K{0},J; vector<cnt>P{cnt(1)}, Q; vector<int> table;
 for(p a:A) {
 U m=0,d=0;
 for(int i=0;i<int(B.size());i++)if(a.d(B[i])==1){
   if(b[i]<0){ assert(avail);b[i]=__builtin_ctzll(avail);avail&=avail-1;}
   m|=1ULL<<b[i]; if(last[i]==t)d|=1ULL<<b[i];
 }
 Q.clear();J.clear(); size_t size=1;while(size<P.size()*4)size*=2;table.assign(size,-1);
 auto add=[&](U k,const cnt& w,int s){size_t h=((k*11400714819323198485ULL)>>(64-__builtin_ctzll(size)));while(table[h]>=0 && J[table[h]]!=k)h=(h+1)&(size-1);if(table[h]<0){table[h]=Q.size();J.push_back(k);Q.emplace_back();}Q[table[h]].add(w,s);};
 for(size_t i=0;i<P.size();i++){U u=K[i];add(u&~d,P[i],__builtin_popcountll(d&~u));add((u|m)&~d,P[i],0);}
 Q.swap(P);J.swap(K);avail|=d;t++;
 }
 assert(P.size()==1);mpz_class ans=P[0].Z();ans<<=count(last.begin(),last.end(),-1);return ans;
}
mpq_class marginal(int r,set<p> holes={}){
 mpz_class n=count_is(r,holes);holes.insert({0,0,0});mpz_class u=count_is(r,holes);
 mpq_class q(n-u,n);q.canonicalize();
 cout<<"B"<<r<<" "<<n-u<<"/"<<n<<" "<<setprecision(16)<<q.get_d()<<endl;
 return q;
}
