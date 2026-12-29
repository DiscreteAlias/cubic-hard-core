#include "local.hpp"

int main() {
    const vector<Site> reps{{4,0,0},{3,1,0},{2,2,0},{2,1,1}};
    const int caps[]={74,405,598,1009};
    const int peers[]={0,7,6,8};
    const mpz_class N("25838122265672122154463086309841924194588480");
    const mpz_class Z("538299430260151344327134383639215551021991226");
    assert(N*10000<Z*481);
    for (unsigned h=0;h<reps.size();h++) {
        Site x=reps[h];
        vector<Site> local{x};
        if (!tip(x)) for (Site y:ball())
            if (dist(y)==4 && dist(y,x)==2) local.push_back(y);
        assert(local.size()==size_t(1+peers[h]));
        auto lo=count_table(local,false), hi=count_table(local,true);
        assert(lo.size()==hi.size() && hi.size()==(1u<<local.size()));
        assert(hi[hi.size()-1]+hi[hi.size()-2]==N);
        mpq_class worst=0;
        for (unsigned i=0;i<lo.size();i+=2) {
            assert(lo[i]>0 && hi[i]>0);
            mpq_class a(lo[i+1],lo[i]), b(hi[i+1],hi[i]);
            a.canonicalize();
            b.canonicalize();
            assert(a<=b);
            mpq_class cost=(b-a)/(1+b);
            if (cost>worst) worst=cost;
        }
        assert(48100*worst<caps[h]);
        cout<<x[0]<<x[1]<<x[2]<<" profiles "<<lo.size()/2
            <<" loss below "<<caps[h]<<"/1000000"<<endl;
    }
    cout<<"PASS five-ball deletion costs"<<endl;
}
