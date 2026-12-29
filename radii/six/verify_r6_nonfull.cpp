// Activity 1, Z^3, three non-full inner cases at distance 6. Build with g++ -O3 -std=c++17.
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
Result solve(int hole1,int hole2,bool pinroot,U hole3=0){
    auto allowed=[&](int v,int x){
        if(v==0)return x==1||!pinroot;
        if(x==0||v>=63)return true;
        if(v>=25)return !(hole3>>(v-25)&1);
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
// Shape classes, with the exceptional direction fixed at negative x.
// Class 6 consists of the four points with first coordinate -2.
int category(int i){return S[3][i][0]==-2?6:pc(to2[i])-1+3*(S[3][i][0]<0);}
struct Check {
    // h[i] is an upper bound on K times Cov(root, vacancy i).
    // w is the sorted list of lower bounds on K times vacancy probabilities.
    static constexpr int C=7;
    vector<I> h,w; vector<int> cls; vector<I> hs[C],ws[C],ds[C]; int lim[C];
    I denom;
    I fixed_h=0, fixed_w=K, q0,qmax;
    vector<Entry> terms;
    I U,V;
    int n;
    Check(Candidate c){
        int f=c.h1,g=c.h2;
        Result R=solve(f,g,true), Z=solve(f,g,false);
        q0=up(R.Z,Z.Z)-D; Local loc(f,g);denom=loc.den;
        qmax=c.p2up-D;
        assert(qmax>=0 && 9*qmax<K);
        array<int,38> index;
        I p4lo=down(R.Z,Z.Z);
        for(int i=0;i<38;i++){
            I t=down(Z.vacant[i],Z.Z);
            I d=up(R.vacant[i],Z.Z)-p4lo*t/K;
            assert(t>0 && d>=0 && d<=K);
            if((to2[i]&~g)==0) {
                // No retained S2 parent means no effect on p3.
                // Take the deletion in the upper bound for p4.
                index[i]=-1;
                denom-=loc.loss[i]; fixed_h+=d;
                fixed_w=fixed_w*t/K;
            }else{
                index[i]=h.size(); h.push_back(d); w.push_back(t);
                int z=category(i);
                cls.push_back(z);hs[z].push_back(d);ws[z].push_back(t);ds[z].push_back(loc.loss[i]);
            }
        }
        sort(w.begin(),w.end());
        n=h.size();
        auto all=coeffs(f,g);
        assert(all.size()==56758);
        U=all[0].a;V=all[0].b;
        assert(U==c.u3&&V==c.v3);
        for(auto term:all){
            int k=pc(term.m);
            assert(term.a>=0 && term.a<=term.b && term.b<=V);
            if(k==0 || term.b==0)continue;
            if(k>=4 && J(K)*term.a>=J(max<I>(qmax,91000000))*term.b)continue;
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
    // Prove F_q > 0 for every marked subset with the current
    // seven class sizes. Scores are scaled by 6 to split pairs and
    // triples exactly among their incident markers.
    bool certify(I q,bool triples){
        assert(q>=0 && q<=91000000);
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
        J lower=6*(J(K)*U-J(q)*V);
        vector<J> by_class[C];
        for(int i=0;i<n;i++)by_class[cls[i]].push_back(score[i]);
        for(int j=0;j<C;j++)lower+=cheapest(by_class[j],lim[j]);
        return lower>0;
    }
    static constexpr I STEP=100000, PROB=1000000000000LL;
    void verify(int f,int g){
        for(int j=0;j<C;j++){sort(hs[j].begin(),hs[j].end());sort(ws[j].begin(),ws[j].end());sort(ds[j].rbegin(),ds[j].rend());}
        // In the one-hole S2 case, where at least three class-6 sites
        // are absent, also recompute p4 and the covariance bound after
        // these exact deletions. Maximize over the possible placements.
        struct Shift {
            I q;
            vector<I> h[C],w[C];
        };
        vector<Shift> shifts[5];
        if(!f&&g){
            vector<int> e;
            for(int i=0;i<38;i++)if(category(i)==6)e.push_back(i);
            assert(e.size()==4 && category(0)==3);
            for(int s=0;s<16;s++)if(pc(s)>=3){
                ::U holes=1;
                for(int j=0;j<4;j++)if(s>>j&1)holes|=1ULL<<e[j];
                Result R=solve(f,g,true,holes),Z=solve(f,g,false,holes);
                Shift sh{};sh.q=up(R.Z,Z.Z)-D;
                for(int i=0;i<38;i++){
                    int j=category(i); if(j==3||j==6)continue;
                    I t=down(Z.vacant[i],Z.Z);
                    I d=up(R.vacant[i],Z.Z)-down(R.Z,Z.Z)*t/K;
                    assert(t>0&&d>=0);
                    sh.h[j].push_back(d);sh.w[j].push_back(t);
                }
                for(int j=0;j<C;j++){
                    sort(sh.h[j].rbegin(),sh.h[j].rend());
                    sort(sh.w[j].begin(),sh.w[j].end());
                }
                shifts[pc(s)].push_back(move(sh));
            }
        }
        I cap=f?91000000:78000000;
        I slope[C];
        for(int j=0;j<C;j++){
            slope[j]=K;
            for(auto& e:terms)if(e.degree==1&&cls[e.indices[0]]==j){
                slope[j]=min(slope[j],down(U+e.a,V+e.b)-up(U,V));
            }
            if(j==3)slope[j]=0;
            if(j==6&&f)slope[j]=1500000;
        }
        // Compensation for each incident deletion of a fourth-shell site.
        // The accompanying tilt lemma gives the three b numerators,
        // 0.38^2 and the integral lower bound 1/4. All weights are
        // minorized by 2^(-|T|). The sum z has denominator 2^18.
        for(int i=0;i<38;i++){
            const int b[4]={0,270,441,879};
            int F=to2[i]&~g,j=category(i),B=b[pc(to2[i])];
            I z=0;
            for(int m=0;m<64;m++)if(!(m&f)){
                int T=0;
                for(int v=0;v<18;v++)if((m&from1[v])&&!(g>>v&1))T|=1<<v;
                if(T&F)z+=1LL<<(18-pc(T|F));
            }
            assert(slope[j]>=0 && slope[j]<K);
            assert(J(65)*K*38*38*B*z>=J(slope[j])*100*100*10000*4*(1<<18));
        }
        cout<<"Slope numerators for ("<<f<<", "<<g<<")";
        for(auto x:slope)cout<<" "<<x;
        cout<<"\n";

        // Upper bound the expected overshoot above the clipping level.
        // Round each incidence sum up to a multiple of STEP and each
        // convolution probability up to the next unit of 1/PROB.
        vector<I> mass{PROB};
        for(auto x:S[4]){
            I a=0;
            for(int i=0;i<38;i++)if(adj(x,S[3][i]))a+=slope[category(i)];
            int t=ceildiv(a,STEP);
            vector<I> mass2(mass.size()+t);
            for(int i=0;i<(int)mass.size();i++){
                mass2[i]+=ceildiv(64*mass[i],65);
                mass2[i+t]+=ceildiv(mass[i],65);
            }
            mass.swap(mass2);
        }
        vector<I> tail(mass.size()+1);
        J acc=0;I weight=0;
        for(int i=(int)mass.size()-1;i>=0;i--){
            acc+=J(weight)*STEP;
            tail[i]=ceildiv(acc,PROB);weight+=mass[i];
        }
        I rho[C];
        for(int j=0;j<C;j++){
            int d=(j==6?4:5-j%3);
            I a=K;
            for(int r=0;r<d;r++)a=ceildiv(a*64,65);
            rho[j]=K-a;
        }
        int size=1,step[C],L[C];
        for(int j=0;j<C;j++){step[j]=size;L[j]=hs[j].size();size*=L[j]+1;}
        // Each state records a required lower bound on p3. Propagate
        // clipped affine increments to all componentwise larger states.
        // Only states with k <= maxk need an initial requirement from p4.
        vector<I> request(size,0);
        int count=0,checks=0;
        int maxk=f?(g?7:9):12;
        for(int a=0;a<size;a++){
            int k=0;
            I H=fixed_h,W=fixed_w,loc=denom,gain=0,ancestor=0;
            for(int j=0;j<C;j++){
                lim[j]=(a/step[j])%(L[j]+1);
                k+=lim[j];
                for(int i=0;i<lim[j];i++){
                    H+=hs[j][L[j]-1-i]; W=W*ws[j][i]/K; loc-=ds[j][i];
                }
                gain+=J(L[j]-lim[j])*rho[j]*slope[j]/K;
                if(lim[j]){
                    I prev=request[a-step[j]];
                    ancestor=max(ancestor,prev);
                    request[a]=max(request[a],min(cap,prev+slope[j]));
                }
            }
            if(k<=maxk){
                I q=min({qmax,q0+ceildiv(J(K)*H,W),ceildiv(J(K)*K,loc)-D});
                if(!shifts[lim[6]].empty()){
                    I top=0;
                    for(auto& sh:shifts[lim[6]]){
                        I a1=0,b1=K;
                        for(int j=0;j<C;j++)if(j!=3&&j!=6)
                            for(int i=0;i<lim[j];i++){
                                a1+=sh.h[j][i];b1=b1*sh.w[j][i]/K;
                            }
                        top=max(top,sh.q+ceildiv(J(K)*a1,b1));
                    }
                    q=min(q,top);
                }
                I r=q-gain;
                while(r<q){
                    I idx=max<I>(0,(cap-r)/STEP);
                    I penalty=idx>=(I)tail.size()?0:tail[idx];
                    I need=q-gain+penalty;
                    if(need<=r)break;
                    r=min(q,need);
                }
                assert(q<=cap);
                if(r<q){
                    I idx=(cap-r)/STEP;
                    I penalty=idx>=(I)tail.size()?0:tail[idx];
                    assert(r+gain-penalty>=q);
                }
                request[a]=max(request[a],r);
            }
            if(request[a]<=ancestor||J(request[a])*V<J(U)*K)continue;
            ++checks;
            if(k&& (certify(request[a],false)||certify(request[a],true)))continue;
            cout<<"survived "<<f<<" "<<g<<" "<<k;
            for(int m:lim)cout<<" "<<m;
            cout<<" "<<request[a]<<" "<<q0+ceildiv(J(K)*H,W)<<" "<<gain<<endl;
            ++count;
        }
        assert(count==0);
        cout<<"case "<<f<<" "<<g<<" size "<<size<<" checks "<<checks<<" failed "<<count<<endl;
    }
};
int main(){
    init_lattice();init_low();build_elimination();
    auto candidates=get_candidates();
    int verified=0;
    for(Candidate c:candidates)if(c.h1<=1&&c.h2<=1&&c.h1+c.h2>0){
        Check(c).verify(c.h1,c.h2);
        ++verified;
    }
    assert(verified==3);
    cout<<"PASS. The three non-full cases have gap <= 0.365326397.\n";
}
