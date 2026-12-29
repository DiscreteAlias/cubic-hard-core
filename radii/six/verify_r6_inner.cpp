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
struct Candidate{
    int h1,h2;
    I p2up,u3,v3;
};
vector<Candidate> get_candidates(){
    vector<array<int,24>> group;
    P perm={0,1,2};
    do{
        for(int sign=0;sign<8;sign++){
            array<int,24> image;
            for(int j=0;j<24;j++){
                P x=V[j+1],y;
                for(int a=0;a<3;a++)y[a]=x[perm[a]]*(1-2*(sign>>a&1));
                image[j]=find(V.begin()+1,V.begin()+25,y)-(V.begin()+1);
                assert(image[j]>=0 && image[j]<24);
            }
            group.push_back(image);
        }
    }while(next_permutation(perm.begin(),perm.end()));
    assert(group.size()==48);
    auto act=[](const array<int,24>& g,int mask){
        int y=0;
        for(;mask;mask&=mask-1)y|=1<<g[bit(mask)];
        return y;
    };
    vector<I> v2(N),v3(N),u3(base3,base3+N);
    zeta(u3);
    int labeled=0,orbits1=0;
    vector<Candidate> reps;
    for(int f=0;f<64;f++){
        vector<array<int,24>> stab;
        bool canonical=true;
        for(auto& g:group){
            int im=act(g,f);
            if(im<f)canonical=false;
            if(im==f)stab.push_back(g);
        }
        if(!canonical)continue;
        ++orbits1;
        for(int i=0;i<N;i++){
            v2[i]=1+(1LL<<(6-pc(f|active1[i])));
            v3[i]=base3[i]*v2[i];
        }
        zeta(v2);zeta(v3);
        for(int h=0;h<N;h++){
            int i=N-1-h;
            I u2=1LL<<pc(i);
            if(K*(J(u2)*v3[i]-J(u3[i])*v2[i])<=J(D)*v2[i]*v3[i])continue;
            labeled+=48/(int)stab.size();
            bool keep=true;
            for(auto& g:stab)if(act(g,h<<6)<(h<<6)){keep=false;break;}
            if(keep)reps.push_back({f,h,up(u2,v2[i]),u3[i],v3[i]});
        }
    }
    cout<<"B1 masks up to symmetry = "<<orbits1<<"\n";
    cout<<"B1,B2 passing p2 - p3 > "<<D<<"/1000000000 = "<<labeled
        <<" labeled, "<<reps.size()<<" orbits\n";
    assert(labeled==10668 && reps.size()==348);
    return reps;
}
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

struct Entry {
    I a,b; int degree;
    vector<int> indices;
};
struct Stats {
    I intervals=0,pair_cert=0,triple_cert=0,base_cert=0;
    I full_paths=0,profiles=0,sets=0;
    int depth=0;
} stats;
struct Check {
    // h[i] is an upper bound on K times Cov(root, vacancy i).
    // w is the sorted list of lower bounds on K times vacancy probabilities.
    static constexpr int C=5;
    vector<I> h,w; vector<int> cls; vector<I> hs[C],ws[C],ds[C]; int lim[C];
    I denom;
    array<int,38> index;
    Local loc;
    bool local_mode=true;
    I fixed_h=0, fixed_w=K, q0,qmax;
    vector<Entry> terms;
    I U,V;
    int n;
    void reset_scores(Candidate c,bool local,bool shapes){
        int f=c.h1,g=c.h2;
        local_mode=local;
        h.clear(); w.clear();
        for(int i=0;i<C;i++){ hs[i].clear(); ws[i].clear(); ds[i].clear(); lim[i]=0; }
        fixed_h=0;fixed_w=K;
        Result R{},Z{};
        if(local){ q0=loc.den; }
        else {R=solve(f,g,true);Z=solve(f,g,false);q0=up(R.Z,Z.Z)-D;}
        denom=loc.den;
        qmax=c.p2up-D;
        assert(qmax>=0 && 9*qmax<K);
        for(int i=0;i<38;i++){
            I t=local?K:down(Z.vacant[i],Z.Z);
            I d=local?loc.loss[i]:up(R.vacant[i],Z.Z)-down(R.Z,Z.Z)*t/K;
            assert(t>0 && d>=0 && d<=K);
            if((to2[i]&~g)==0){
                index[i]=-1;
                fixed_h+=d;
                fixed_w=fixed_w*t/K;
                denom-=loc.loss[i];
            }else{
                index[i]=h.size(); h.push_back(d); w.push_back(t);
                int z=shapes?pc(to2[i])-1+(to2[i]&g?2:0):0;
                assert(z>=0&&z<C);
                if(!local&&cls.size()<=h.size()-1)abort();
                if(local)cls.push_back(z);
                cls[h.size()-1]=z;
                hs[z].push_back(d);ws[z].push_back(t);ds[z].push_back(loc.loss[i]);
            }
        }
        sort(w.begin(),w.end());
        n=h.size();
        for(int j=0;j<C;j++){sort(hs[j].begin(),hs[j].end());sort(ws[j].begin(),ws[j].end());sort(ds[j].rbegin(),ds[j].rend());}
    }
    Check(Candidate c):loc(c.h1,c.h2){
        int f=c.h1,g=c.h2;
        reset_scores(c,true,false);
        auto all=coeffs(f,g);
        assert(all.size()==56758);
        U=all[0].a;V=all[0].b;
        assert(U==c.u3&&V==c.v3);
        for(auto term:all){
            int k=pc(term.m);
            assert(term.a>=0 && term.a<=term.b && term.b<=V);
            if(k==0 || term.b==0)continue;
            if(k>=4 && J(K)*term.a>=J(qmax)*term.b)continue;
            Entry e{term.a,term.b,k,{}};
            for(auto m=term.m;m;m&=m-1){
                int i=index[bit(m)];assert(i>=0);
                e.indices.push_back(i);
            }
            terms.push_back(move(e));
        }
    }
    static J cheapest(vector<J>& a,int s){
        assert(s>=0 && s<=(int)a.size());
        if(s==0)return 0;
        if(s<(int)a.size())nth_element(a.begin(),a.begin()+s,a.end());
        return accumulate(a.begin(),a.begin()+s,J(0));
    }
    // Prove 6 F_q(M) > 0 over size-k active sets with h(M)>=A.
    // Split each coefficient evenly among its indices. A selected i
    // has k-1 incident selected pairs and C(k-1,2) triples.
    bool certify(int,I A,I q,bool triples){
        vector<J> score(n);
        vector<array<vector<J>,C>> pair_cost(n);
        vector<array<vector<J>,C*C>> tri(n);
        for(auto& e:terms){
            J cost=J(K)*e.a-J(q)*e.b;
            if(e.degree==1)score[e.indices[0]]+=6*cost;
            else if(e.degree==2){
                int i=e.indices[0],j=e.indices[1];
                pair_cost[i][cls[j]].push_back(cost);
                pair_cost[j][cls[i]].push_back(cost);
            } else if(e.degree==3 && triples){
                for(int t=0;t<3;t++){
                    int i=e.indices[t],a=cls[e.indices[(t+1)%3]],b=cls[e.indices[(t+2)%3]];
                    tri[i][min(a,b)*C+max(a,b)].push_back(cost);
                }
            }else if(cost<0){
                J share=-((-6*cost+e.degree-1)/e.degree);
                for(int i:e.indices)score[i]+=share;
            }
        }
        for(int i=0;i<n;i++)if(lim[cls[i]]){
            for(int j=0;j<C;j++){
                int a=lim[j]-(cls[i]==j);
                score[i]+=3*cheapest(pair_cost[i][j],a);
                if(triples)for(int l=j;l<C;l++){
                    int b=lim[l]-(cls[i]==l);
                    score[i]+=2*cheapest(tri[i][j*C+l],j==l?a*(a-1)/2:a*b);
                }
            }
        }
        // Any nonnegative integer mu gives a valid lower bound.
        // The search merely finds such a witness efficiently.
        J base=6*(J(K)*U-J(q)*V);
        I lo=0,hi=384*V;
        for(int step=0;step<36;step++){
            I mu=step?(lo+hi)/2:0;
            vector<pair<J,I>> scores[C];
            for(int i=0;i<n;i++)scores[cls[i]].push_back({score[i]-J(mu)*h[i],h[i]});
            J lower=base+J(mu)*A;
            I selected=0;
            for(int j=0;j<C;j++){
                auto& x=scores[j];
                sort(x.begin(),x.end());
                for(int i=0;i<lim[j];i++) { lower+=x[i].first; selected+=x[i].second; }
            }
            if(lower>0)return true;
            if(selected<A)lo=mu;
            else if(step==0)return false;
            else hi=mu;
        }
        return false;
    }
    bool failed=false; void cover(int k,I A,I B,I prod,int depth){
        if(failed)return;
        assert(0<=A && A<=B && prod>0);
        auto q=min(qmax,local_mode?ceildiv(J(K)*K,q0-fixed_h-B)-D:q0+ceildiv(J(fixed_h+B)*K,prod));
        stats.depth=max(stats.depth,depth);
        if(J(U)*K>J(q)*V){++stats.base_cert;}
        else if(k>0&&certify(k,A,q,false)){++stats.pair_cert;}
        else if(k>0&&certify(k,A,q,true)){++stats.triple_cert;}
        else{
            if(A==B || depth>=8){failed=true;return;}
            I mid=(A+B)/2;
            cover(k,A,mid,prod,depth+1);
            cover(k,mid+1,B,prod,depth+1);
            return;
        }
        ++stats.intervals;
    }
    bool attempt(){
        I min_h=0,max_h=0,prod=fixed_w,locden=denom;
        int k=0;
        for(int j=0;j<C;j++)for(int i=0;i<lim[j];i++){
            ++k;
            min_h+=hs[j][i];max_h+=hs[j][hs[j].size()-1-i];
            prod=prod*ws[j][i]/K;locden-=ds[j][i];
        }
        I orig=qmax;
        if(!local_mode)qmax=min(qmax,ceildiv(J(K)*K,locden)-D);
        failed=false;
        cover(k,min_h,max_h,prod,0);
        qmax=orig;
        ++stats.sets;
        return !failed;
    }
    void verify(Candidate c){
        int f=c.h1,g=c.h2;
        vector<int> unresolved;
        for(int k=0;k<=n;k++){
            lim[0]=k;
            if(!attempt())unresolved.push_back(k);
        }
        if(unresolved.empty())return;
        ++stats.profiles;
        reset_scores(c,false,false);
        vector<int> remain;
        for(int k:unresolved){
            lim[0]=k;
            if(!attempt())remain.push_back(k);
        }
        if(remain.empty())return;
        if(f<=1&&g<=1){
            cout<<"remaining B2 masks "<<f<<", "<<g<<" at active cardinalities";
            for(int k:remain)cout<<" "<<k;
            cout<<"\n";
            ++stats.full_paths;
            return;
        }
        cout<<"subdivide B2 masks "<<f<<", "<<g<<" at active cardinalities";
        for(int k:remain)cout<<" "<<k;
        cout<<"\n";
        reset_scores(c,false,true);
        auto rec=[&](auto&&rec,int j,int k)->void{
            if(j==C){if(k==0)assert(attempt());return;}
            for(lim[j]=0;lim[j]<=min(k,(int)hs[j].size());lim[j]++)rec(rec,j+1,k-lim[j]);
        };
        for(int k:remain)rec(rec,0,k);
    }
};
int main(){
    init_lattice();init_low();build_elimination();
    auto candidates=get_candidates();
    for(Candidate c:candidates)Check(c).verify(c);
    assert(stats.full_paths==4);
    cout<<"Second pass B2 orbits = "<<stats.profiles<<"\n"
        <<"PASS. Only the four listed B2 orbits can exceed 0.365326397.\n";
}
