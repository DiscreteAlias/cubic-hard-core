// Activity 1, Z^3. Necessary inner conditions at distance six. Build with g++ -O3 -std=c++17.
// No floating point or external libraries. K is the common denominator.
#ifdef NDEBUG
#error Assertions are part of this verifier. Compile without -DNDEBUG.
#endif
#include <bits/stdc++.h>
using namespace std;
using P=array<int,3>;
using z128=__uint128_t;
using I=long long;
using U=unsigned long long;
int pc(int m) { return __builtin_popcount(m); }
int pc(U m) { return __builtin_popcountll(m); }
int bit(int m) { return __builtin_ctz(m); }
int bit(U m) { return __builtin_ctzll(m); }
vector<P> S[5];
vector<P> V;
int adj(P a,P b) { int d=0; for(int i=0;i<3;i++) d+=abs(a[i]-b[i]);return d==1; }
void init_lattice() {
    for(int i=-4;i<=4;i++) for(int j=-4;j<=4;j++) for(int k=-4;k<=4;k++) {
        int l=abs(i)+abs(j)+abs(k);
        if(l<=4) S[l].push_back({i,j,k});
    }
    for(auto &x:S) V.insert(V.end(),x.begin(),x.end());
}
z128 mul128(z128 x,z128 y){
    z128 z;
    if(__builtin_mul_overflow(x,y,&z))abort();
    return z;
}
z128 add128(z128 x,z128 y){
    z128 z;
    if(__builtin_add_overflow(x,y,&z))abort();
    return z;
}
string str(z128 x) { return x<10?string(1,'0'+x):str(x/10)+char('0'+x%10); }
// Each table eliminates a single spin. The separator records all later
// sites coupled to the eliminated subtree. Added fill edges describe
// dependencies only. The hard-core checks use the original lattice edges.
struct Factor {
    int v, forbidden=0;
    vector<int> sep, child;
    vector<z128> w, rev;
    vector<vector<int>> restriction;
};
vector<Factor> fac;
void build_elimination() {
    int n=V.size();
    vector<set<int>> G(n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(adj(V[i],V[j]))G[i].insert(j);
    vector<int> rank(n,-1);
    for(int j=0;j<n;j++) {
        tuple<int,int,P,int> best={INT_MAX,INT_MAX,{},0};
        for(int i=0;i<n;i++) if(rank[i]<0){
            int cost=0;
            for(int a:G[i])for(int b:G[i])if(a!=b&&!G[a].count(b))cost++;
            best=min(best,make_tuple(cost,(int)G[i].size(),V[i],i));
        }
        int v=get<3>(best);rank[v]=j;
        Factor F;
        F.v=v;
        F.sep.assign(G[v].begin(),G[v].end());
        for(int a:G[v]){
            G[a].erase(v);
            for(int b:G[v])if(a!=b)G[a].insert(b);
        }
        fac.emplace_back(move(F));
    }
    for(int j=0;j<n;j++){
        Factor& f=fac[j];
        sort(f.sep.begin(),f.sep.end(),[&](int a,int b){return rank[a]<rank[b];});
        if(j<n-1)fac[rank[f.sep.at(0)]].child.push_back(j);
        int m=f.sep.size();
        assert(m<=18);
        for(int h=0;h<m;h++)if(adj(V[f.v],V[f.sep[h]]))f.forbidden|=1<<h;
        f.w.resize(1<<m);
        f.rev.resize(1<<m);
        for(int t:f.child) {
            auto& g=fac[t];
            assert(g.sep.at(0)==f.v);
            vector<int> mask(m);
            for(int k=1;k<int(g.sep.size());k++){
                int z=find(f.sep.begin(),f.sep.end(),g.sep[k])-f.sep.begin();
                assert(z<m);
                mask[z]=1<<k;
            }
            vector<int> index(1<<m);
            for(int r=1;r<(1<<m);r++)index[r]=index[r&(r-1)]|mask[bit(r)];
            f.restriction.push_back(move(index));
        }
    }
}
struct Result {
    z128 Z;
    array<z128,38> vacant;
};
Result solve(int hole1,int hole2,bool pinroot){
    auto allowed=[&](int v,int x){
        if(v==0)return x==1||!pinroot;
        if(x==0||v>=25)return true;
        return !(v<=6?hole1>>(v-1)&1:hole2>>(v-7)&1);
    };
    // The forward pass counts extensions inside each eliminated subtree.
    // The reverse pass counts extensions outside it, with the separator fixed.
    // Taking the sum for x = 0 gives the vacancy count at a site.
    Result out{};
    for(auto& f:fac){
        int d=f.child.size();
        fill(f.rev.begin(),f.rev.end(),0);
        for(int y=0;y<(int)f.w.size();y++){
            z128 total=0;
            for(int x=0;x<=1;x++)if(allowed(f.v,x)&&(!x||!(y&f.forbidden))){
                z128 b=1;
                for(int j=0;j<d;j++) b=mul128(b,fac[f.child[j]].w[f.restriction[j][y]|x]);
                total=add128(total,b);
            }
            f.w[y]=total;
        }
    }
    out.Z=fac.back().w[0];
    fac.back().rev[0]=1;
    for(int i=int(fac.size())-1;i>=0;i--){
        auto& f=fac[i];int d=f.child.size();
        z128 counts[2]={};
        for(int y=0;y<(int)f.w.size();y++)if(f.rev[y])
            for(int x=0;x<=1;x++)if(allowed(f.v,x)&&(!x||!(y&f.forbidden))){
                z128 pref[130],suf=1;
                pref[0]=f.rev[y];
                for(int j=0;j<d;j++) pref[j+1]=mul128(pref[j],fac[f.child[j]].w[f.restriction[j][y]|x]);
                counts[x]=add128(counts[x],pref[d]);
                for(int j=d-1;j>=0;j--){
                    auto& g=fac[f.child[j]];
                    int k=f.restriction[j][y]|x;
                    g.rev[k]=add128(g.rev[k],mul128(pref[j],suf));
                    suf=mul128(suf,g.w[k]);
                }
            }
        assert(add128(counts[0],counts[1])==out.Z);
        if(f.v>=25&&f.v<63) out.vacant[f.v-25]=counts[0];
    }
    return out;
}

// A coefficient records occupied-root and total counts on the third-shell
// graph with all sites in mask m touched by occupied sites in shell two.
struct Coeff { U m; I a,b; };
int from1[18],to2[38];
U from2[18], to3[1<<18];
int active1[1<<18];
I base3[1<<18];
const int N=(1<<18);
vector<vector<int>> support;
void init_low(){
    for(int i=0;i<18;i++){
        for(int j=0;j<6;j++) if(adj(S[2][i],S[1][j]))from1[i]|=1<<j;
        for(int j=0;j<38;j++) if(adj(S[2][i],S[3][j])){from2[i]|=1ULL<<j;to2[j]|=1<<i;}
    }
    for(int i=0;i<N;i++){
        if(i){
            active1[i]=active1[i&(i-1)]|from1[bit(i)];
            to3[i]=to3[i&(i-1)]|from2[bit(i)];
        }
        base3[i]=1LL<<(38-pc(to3[i]));
    }
    // A negative coefficient must have a witness T leaving at least
    // four S1 sites unblocked. Its S2 sites touch at most two S1 sites.
    for(int p=0;p<64;p++)if(pc(p)==2){
        int cover=0;
        for(int i=0;i<18;i++) if(!(from1[i]&~p))cover|=1<<i;
        vector<int> z;
        for(U m=to3[cover];m;m&=m-1)z.push_back(bit(m));
        assert(z.size()<=12);
        support.emplace_back(move(z));
    }
}
void zeta(vector<I>& z) {
    int n=z.size();
    for(int j=1;j<n;j*=2)for(int i=0;i<n;i+=2*j)for(int k=i;k<i+j;k++)z[k+j]+=z[k];
}
vector<Coeff> coeffs(int h1,int h2){
    vector<I> a(base3,base3+N),b(N);
    for(int i=0;i<N;i++)b[i]=a[i]*(1LL+(1LL<<(6-pc(h1|active1[i]))));
    zeta(a);zeta(b);
    int avail=N-1-h2;
    vector<Coeff> out;
    // Inclusion-exclusion on which S3 sites are untouched by T.
    auto add=[&](vector<int> const& xs, bool large){
        int n=1<<xs.size();
        vector<int> parents(n);
        vector<U> mask(n);
        vector<I> A(n),B(n);
        for(int i=0;i<n;i++){
            if(i){
                int j=xs[bit(i)];
                parents[i]=parents[i&(i-1)]|to2[j];
                mask[i]=mask[i&(i-1)]|(1ULL<<j);
            }
            A[i]=a[avail&~parents[i]];B[i]=b[avail&~parents[i]];
        }
        for(int j=1;j<n;j*=2)for(int i=0;i<n;i+=2*j)for(int k=i;k<i+j;k++){
            A[k+j]=A[k]-A[k+j];B[k+j]=B[k]-B[k+j];
        }
        for(int i=0;i<n;i++)if(large?pc(i)>=4:i==n-1)out.push_back({mask[i],A[i],B[i]});
    };
    add({},false);
    for(int i=0;i<38;i++){
        add({i},false);
        for(int j=0;j<i;j++){
            add({i,j},false);
            for(int k=0;k<j;k++)add({i,j,k},false);
        }
    }
    for(auto& x:support)add(x,true);
    sort(out.begin(),out.end(),[](auto u,auto v){return u.m<v.m;});
    out.erase(unique(out.begin(),out.end(),[](auto u,auto v){return u.m==v.m;}),out.end());
    return out;
}


using J=__int128_t;
constexpr I K=1000000000LL, D=365326397LL;
I ceildiv(J x, I d) {
    assert(x>=0 && d>0 && (x+d-1)/d<=LLONG_MAX);
    return (x+d-1)/d;
}
I up(z128 x,z128 y,I scale=K){
    assert(x<=y && y>0 && y<=(~z128(0))/(scale+1));
    return (x*scale+y-1)/y;
}
I down(z128 x,z128 y,I scale=K){
    assert(x<=y && y>0 && y<=(~z128(0))/(scale+1));
    return (x*scale)/y;
}
// Simultaneous subset sums give p2 and p3 for every S2 mask.
// Symmetry is the action of all signed coordinate permutations.
struct Local {
    I den;
    array<I,38> loss;
    Local(int f,int g) {
        z128 out4[38]={};
        for(int i=0;i<38;i++)for(int j=0;j<66;j++)if(adj(S[3][i],S[4][j]))out4[i]|=z128(1)<<j;
        vector<int> order;
        for(int t=1;t<=2;t++)for(int i=0;i<18;i++)if(pc(from1[i])==t&&!(g>>i&1))order.push_back(i);
        den=K;loss.fill(0);
        for(int a=0;a<64;a++) if(!(a&f)){
            I W=K;
            array<I,38> temp{};
            int prev=g;
            for(int v:order)if(a&from1[v]){
                prev|=1<<v;
                vector<int> loc;
                for(U m=from2[v];m;m&=m-1)loc.push_back(bit(m));
                int n=loc.size(),all=(1<<n)-1;
                vector<I> z(all+1);
                I one=1LL<<40;
                for(int t=0;t<=all;t++){
                    int par=0; z128 Ch=0;
                    for(int m=t;m;m&=m-1){
                        int x=loc[bit(m)];
                        par|=to2[x];Ch|=out4[x];
                    }
                    int c=pc(par&~prev)+pc(U(Ch))+pc(U(Ch>>64));
                    assert(c<=40);
                    z[t]=one>>c;
                }
                zeta(z);
                for(int i=0;i<n;i++){
                    I d=0;
                    for(int j=0;j<=all;j++)if(!(j>>i&1)){
                        I r=z[j],s=z[j|(1<<i)];
                        J num=J(K)*one*(s-r),q=J(s)*(one+r);
                        d=max<I>(d,(num+q-1)/q);
                    }
                    temp[loc[i]]+=d;
                }
                W=J(W)*z[all]/(one+z[all]);
            }
            den+=W;
            for(int i=0;i<38;i++)loss[i]+=ceildiv(J(W)*temp[i],K);
        }
    }
};
using T=array<int,3>;
const T qty={6,24,8}, xlower={8074,6389,4755}, relative={464,379,291};
const T unit_loss={55000,187000,445000};
constexpr I L=100000000000LL;
int binom(int n,int k){
 if(k>n||k<0)return 0;
 I y=1;
 for(int i=1;i<=k;i++)y=y*(n-i+1)/i;
 assert(y<=INT_MAX);return y;
}
int cn(T n,T k){return binom(n[0],k[0])*binom(n[1],k[1])*binom(n[2],k[2]);}
int wt(T n){return n[0]+n[1]+n[2];}
int typ[38];
// Lower cover probability of each third-shell site, from the induced graph on
// its present fourth-shell neighbors and the odd neighbors of those sites.
void check_cover(){
 for(int r=0;r<38;r++){
  P j=S[3][r];int i=typ[r],d=5-i;
  vector<P> near;
  for(P k:S[4])if(adj(j,k))near.push_back(k);
  assert(near.size()==size_t(d));
  for(int h=0;h<1<<d;h++){
   I Z=0,base=1LL<<30;
   for(int m=h;;m=(m-1)&h){
    set<P> odd;
    for(int a=0;a<d;a++)if(m>>a&1)
     for(int t=0;t<3;t++)for(int s:{-1,1}){
      P v=near[a];v[t]+=s;odd.insert(v);
     }
    Z+=base>>odd.size();if(!m)break;
   }
   assert(J(Z-base)*100000*relative[i] >= J(Z)*xlower[i]*(relative[i]-100*(d-pc(h))));
  }
 }
}
struct Bucket{T shape;vector<tuple<I,I,int>> rows;};
vector<Bucket> buckets;
I V3;
void load_moments(){
 auto all=coeffs(0,0);V3=all[0].b;
 assert(V3==25149948757534LL);
 vector<I> u(base3,base3+N),v(N);
 for(int i=0;i<N;i++)v[i]=u[i]*(1LL+(1LL<<(6-pc(active1[i]))));
 zeta(u);zeta(v);
 int parent[32];parent[0]=0;
 auto add=[&](const vector<int>& xs) {
  I a=0,b=0;U m=0;
  for(auto i:xs)m|=1ULL<<i;
  for(int i=0;i<(1<<xs.size());i++){
   if(i)parent[i]=parent[i&(i-1)]|to2[xs[bit(i)]];
   int s=1-2*(pc(i)&1);
   a+=s*u[N-1-parent[i]];b+=s*v[N-1-parent[i]];
  }
  all.push_back({m,a,b});
 };
 all.erase(remove_if(all.begin(),all.end(),[](auto t){return pc(t.m)==4||pc(t.m)==5;}),all.end());
 for(int i=0;i<38;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)for(int y=0;y<k;y++){
   add({i,j,k,y});for(int z=0;z<y;z++)add({i,j,k,y,z});
 }
 map<T,map<pair<I,I>,int>> freq;
 for(auto t:all){
  assert(t.a>=0&&t.b>=t.a&&t.b<=V3);
  if(pc(t.m)>=6 && 1000*t.a>=86*t.b)continue;
  T k={};
  for(U x=t.m;x;x&=x-1)k[typ[bit(x)]]++;
  freq[k][{t.a,t.b}]++;
 }
 for(auto& [k,f]:freq){
  Bucket h;h.shape=k;int n=0;
  for(auto &[e,t]:f){h.rows.emplace_back(e.first,e.second,t);n+=t;}
  if(wt(k)<=5)assert(n==cn(qty,k));
  buckets.push_back(move(h));
 }
}
struct Upper{
 I p4,c[3]={},w[3]={},den;
 I loss[3]={};
 Upper(){
  auto R=solve(0,0,true),Z=solve(0,0,false);
  p4=up(R.Z,Z.Z);Local local(0,0);den=local.den;
  for(int j=0;j<38;j++){
   int a=typ[j];I t=down(Z.vacant[j],Z.Z);
   I h=up(R.vacant[j],Z.Z)-down(R.Z,Z.Z)*t/K;
   if(w[a])assert(w[a]==t&&c[a]==h);
   w[a]=t;c[a]=h;loss[a]+=local.loss[j];
  }
 }
 I operator()(T m){
   I cov=0,prod=K,delta=0;
   for(int i=0;i<3;i++){
    delta+=ceildiv(J(loss[i])*m[i],qty[i]);
    cov+=c[i]*m[i];for(int j=0;j<m[i];j++)prod=prod*w[i]/K;
   }
   assert(den>delta);
   auto q=min({I(450908116),p4+ceildiv(J(K)*cov,prod),ceildiv(J(K)*K,den-delta)})-D;
   assert(0<=q&&q<86000000);return q;
 }
};
struct Cut{
 I weight;
 T total;
 int n;
 size_t bucket;
};
struct Cert{
 T m;I q;
 J base=0;
 I vmin=L;
 vector<vector<pair<I,int>>> vals;
 vector<Cut> cuts;
 Cert(T m,I q):m(m),q(q){
  for(auto& h:buckets){
   T k=h.shape;int deg=wt(k);
   if(!deg){
    auto [a,b,r]=h.rows.at(0);
    assert(b==V3&&r==1);
    base-=J(((J(q)*b-J(a)*K)*L+J(K)*V3-1)/(J(K)*V3))*L;
    continue;
   }
   vector<pair<I,int>> sorted,den;
   for(auto [a,b,t]:h.rows){
    J raw=(J(a)*K-J(b)*q)*L;
    if(raw<0)base-=J((-raw+J(K)*V3-1)/(J(K)*V3))*t*L;
    if(deg<=5){
     sorted.push_back({raw>0?I(raw/(J(K)*V3)):0,t});
     den.push_back({I(J(b)*L/V3),t});
    }
   }
   if(deg>5)continue;
   sort(den.begin(),den.end());sort(sorted.begin(),sorted.end());
   int n=cn(m,k);
   for(auto [v,t]:den){int r=min(t,n);vmin+=v*r;n-=r;if(!n)break;}
   vector<tuple<I,int,T>> pats;
   for(int r=0;r<=k[0];r++)for(int t=0;t<=k[1];t++)for(int u=0;u<=k[2];u++){
    T sub={r,t,u};int count=1;I y=L;
    for(int i=0;i<3;i++){
     count*=binom(m[i],sub[i])*binom(qty[i]-m[i],k[i]-sub[i]);
     for(int j=sub[i];j<k[i];j++)y=y*xlower[i]/100000;
    }
    if(count>0)pats.emplace_back(y,count,sub);
   }
   sort(pats.rbegin(),pats.rend());
   T costs={};int cum=0;
   for(size_t r=0;r<pats.size();r++){
    auto [y,num,sub]=pats[r];cum+=num;
    for(int i=0;i<3;i++)costs[i]+=num*(k[i]-sub[i]);
    I next=r+1<pats.size()?get<0>(pats[r+1]):0;
    if(y>next)cuts.push_back({y-next,costs,cum,vals.size()});
   }
   assert(cum==cn(qty,k));vals.emplace_back(move(sorted));
  }
 }
 J certify(int f,array<I,4>* result=nullptr)const{
  J score=base,der[3]={};
  for(auto& c:cuts){
   int pos=c.n;
   // Any prefix supplies a valid lower tangent to the sorted sum.
   for(int i=0;i<3;i++)pos-=I(c.total[i])*f*(5-i)/(10*relative[i]);
   if(pos<=0)continue;
   I val=0,slope=0;int need=pos;
   for(auto [v,t]:vals[c.bucket]){
    int cnt=min(need,t);val+=v*cnt;need-=cnt;
    if(!need){slope=v;break;}
   }
   assert(need==0);
   score+=J(c.weight)*(val+J(slope)*(c.n-pos));
   for(int i=0;i<3;i++)der[i]+=J(c.weight)*c.total[i]*slope;
  }
  if(result){
   J den=J(vmin)*(L/K);
   auto ceil_ratio=[](J a,J b){assert(a>=0&&b>0&&a/b<1000000000000LL);return I((a+b-1)/b);};
   (*result)[0]=-ceil_ratio(max(J(0),-score),den);
   for(int t=0;t<3;t++)
    (*result)[1+t]=ceil_ratio(der[t]*100,den*relative[t]*max(1,qty[t]-m[t]));
  }
  for(int i=0;i<3;i++){
   J added=J(vmin)*L*unit_loss[i]*(qty[i]-m[i])/K;
   J charge=(der[i]*100+relative[i]-1)/relative[i];
   score+=min(J(0),(added-charge)*(5-i));
  }
  return score;
 }
 bool pass()const{
  for(int f:{0,1,5,10,30,60,100,200,500,1000})if(certify(f)>0)return true;
  return false;
 }
};
#ifndef R6_INCLUDE_SCREEN
int main(){
 init_lattice();init_low();build_elimination();
 for(int j=0;j<38;j++)typ[j]=pc(to2[j])-1;
 check_cover();load_moments();Upper bound;
 int n=0,seen=0;
 for(int a=0;a<=6;a++)for(int b=0;b<=24;b++)for(int c=0;c<=8;c++){
  T m={a,b,c};if(wt(m)>16)continue;
  I q=bound(m);Cert check(m,q);
  if(!check.pass()){cout<<a<<" "<<b<<" "<<c<<" "<<q<<"\n";n++;}
  seen++;
 }
 cerr<<"Profiles screened "<<seen<<", remaining "<<n<<"\n";
 return 0;
}
#endif
