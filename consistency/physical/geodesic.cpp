#include "transfer.hpp"
// Coordinates point backwards along a positive geodesic. At its endpoint
// compute a lower bound on the radius-r truncated marginal.
#include "other.hpp"
map<set<Site>,mpq_class> second;
mpq_class opposite(int r,const set<p>& holes){
    set<Site> canon;array<int,3> a={0,1,2};
    do{
        set<Site> key;
        for(auto u:holes){
            Site x{u.x,u.y,u.z};
            key.insert({x[a[0]],x[a[1]],x[a[2]]});
        }
        if(canon.empty()||key<canon)canon.swap(key);
    }while(next_permutation(a.begin(),a.end()));
    auto [it,add]=second.emplace(canon,0);
    if(add){
        auto n=count_branch(r,true,canon);
        auto z=count_branch(r,false,canon);
        mpq_class q(n,z+n);q.canonicalize();it->second=q;
    }
    return it->second;
}
p moveaxis(p t,int k,int sign){
    if(k==0)t.x+=sign;
    if(k==1)t.y+=sign;
    if(k==2)t.z+=sign;
    return t;
}
map<set<p>,mpq_class> cache;
mpq_class cap(int r,int k,int word,int incoming,int later){
    set<p> holes;
    p t{};
    for(int j=1;j<=k;j++){
        t=moveaxis(t,j==1?incoming:word%3,-1);
        if(j>1)word/=3;
        if(j<=r)holes.insert(t);
        if(j%2){
            for(int i=0;i<3;i++)for(int sign:{-1,1}){
                if(j==1&&sign>0&&(later>>i&1))continue;
                p y=moveaxis(t,i,sign);
                if(y.l()&&y.l()<=r)holes.insert(y);
            }
        }
    }
    auto [it,added]=cache.emplace(holes,0);
    if(added){
        auto cross=opposite(r,holes);
        mpz_class n=count_is(r,holes);
        holes.insert(p{});
        mpz_class u=count_is(r,holes);
        assert(0<u&&u<n);
        mpq_class q(n-u,n);
        q.canonicalize();assert(q==cross);it->second=q;
    }
    return it->second;
}
int main(){
    for(int r:{2,4}){
        cache.clear();second.clear();
        mpq_class root=cap(r,0,0,0,0);
        assert(3*root>mpq_class(123,100));
        cout<<"radius "<<r<<" root "<<root<<endl;
        int count=1;
        for(int k=1;k<=r+1;k++){
            // Minimize the three-child sum over all six local orders.
            mpq_class worst=3;
            for(int w=0;w<count;w++){
                array<int,3> perm={0,1,2};
                mpq_class best=3;
                do{
                    int later=7;
                    mpq_class q=0;
                    for(int a:perm){
                        later^=1<<a;
                        q+=cap(r,k,w,a,later);
                    }
                    if(q<best)best=q;
                }while(next_permutation(perm.begin(),perm.end()));
                if(best<worst)worst=best;

            }
            assert(worst>mpq_class(10738,10000));
            cout<<"depth "<<k<<" histories "<<count<<" masks "<<cache.size()<<" crosschecks "<<second.size()<<" min "<<worst<<endl;
            count*=3;
        }
    }
}
