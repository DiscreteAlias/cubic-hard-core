// Certify the quotient directly. No forbidden words, raw labels or suffix links.
#include "table.hpp"
using namespace pressure;
constexpr const char* order[5]={"04231","02431","20431","03241","03421"}; // step symbols
using Point=array<int,3>;
Point unit(int a) {
    Point p{};
    p[abs(a)-1]=a>0?1:-1;
    return p;
}
Point pullback(Point p, Frame f) {
    Point z=unit(f[0]);
    for(int i=0;i<3;++i)z[abs(f[i])-1]+=(f[i]>0?p[i]:-p[i]);
    return z;
}
bool deleted(int l,int j,Point p) {
    if(p==Point{} || p==unit(-1))return true;
    for(char a:string(order[l])) {
        int k=a-'0';
        if(k==j)return false;
        if(p==unit(axis[k]))return true;
    }
    abort();
}
struct Requirement{int v; Point site;};
int main(int argc,char** argv) {
    assert(argc==2);
    auto g=read_table(argv[1]);
    vector<vector<int>> pred(N);
    vector<vector<Point>> absent(N);
    vector<Requirement> fifo;
    int radius=0;
    size_t direct=0;
    auto require=[&](int v,Point p) {
        auto& z=absent[v];
        if(find(z.begin(),z.end(),p)!=z.end())return;
        int length=abs(p[0])+abs(p[1])+abs(p[2]);
        assert(length<=13 && length>0 && v!=0);
        radius=max(radius,length);
        z.push_back(p);
        fifo.push_back({v,p});
    };
    for(int v=0;v<N;++v)for(int j=0;j<5;++j) {
        int q=g[v].dest[j];
        if(q<0){require(v,unit(axis[j]));++direct;}
        else pred[q].push_back(v);
    }
    size_t checked=0,discharged=0;
    for(size_t k=0;k<fifo.size();++k) {
        auto [q,p]=fifo[k];
        int j=g[q].incoming;
        for(int v:pred[q]) {
            int l=g[v].incoming;
            auto r=pullback(p,axes(l,j));
            ++checked;
            if(deleted(l,j,r))++discharged;
            else require(v,r);
        }
    }
    size_t width=0;
    for(auto& z:absent)width=max(width,z.size());
    cout<<direct<<" rejected exits, "<<fifo.size()<<" absence requirements, "
        <<"width "<<width<<", radius "<<radius<<"\n";
    cout<<checked<<" pullbacks, "<<discharged
        <<" immediate deletions, no initial condition beyond the missing back neighbor\n";
}
