// Forward check of the prescribed walk. Only the transition table is input.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <queue>
#include <string>
#include <vector>
using namespace std;
using Vec = array<int,3>;
using Codes = vector<int>;
Vec plusv(Vec a, Vec b) { for(int d=0;d<3;++d)a[d]+=b[d]; return a; }
Vec minusv(Vec a, Vec b){ for(int d=0;d<3;++d)a[d]-=b[d]; return a; }
int norm(Vec a) { return abs(a[0])+abs(a[1])+abs(a[2]); }
int dot(Vec a, Vec b) { int s=0;for(int d=0;d<3;++d)s+=a[d]*b[d];return s; }
const Vec X{1,0,0},Y{0,1,0},Z{0,0,1};
const array<Vec,6> direction{X,minusv({},X),Y,minusv({},Y),Z,minusv({},Z)};
const string order[]={"05342","03542","30542","04352","04532"};
int dir(int j) { return j ? j+1 : 0; }
using Basis=array<Vec,3>;
Basis frame(int i,int j) {
    if(j==0)return {X,Y,Z};
    Vec last=j<=2 ? Z:Y;
    if((32262998u>>(5*i+j))&1u)last=minusv({},last);
    return {direction[dir(j)],X,last};
}
Vec express(Vec a,Basis b) {
    return {dot(a,b[0]), dot(a,b[1]), dot(a,b[2])};
}
struct Edge {
    Codes seed,transport;
    Codes image(const Codes& parent) const {
        Codes v=seed;
        for(int z:parent)if(transport[z]>=0)v.push_back(transport[z]);
        sort(v.begin(),v.end());
        v.erase(unique(v.begin(),v.end()),v.end());
        return v;
    }
};
struct Row {
    Codes successors, missing;
    int symbol;
    bool seen=false,pending=false;
};
int main(int argc,char**argv) {
    assert(argc==2);
    ifstream fin(argv[1]);
    int n;
    assert(fin>>n && n==359225);
    vector<Row> r(n);
    for(auto &v:r) {
        int d;
        assert(fin>>v.symbol>>d && v.symbol>=0 && v.symbol<=4 && d>=0 && d<=5);
        v.successors.resize(d);
        for(int &a:v.successors)assert(fin>>a && 0<=a && a<n);
    }
    string tail; assert(!(fin>>tail) && fin.eof() && r[0].symbol==0);
    map<Vec,int> code;
    for(int x=-7;x<=7;x++)for(int y=-7;y<=7;y++)for(int z=-7;z<=7;z++) {
        Vec u{x,y,z};
        if(norm(u)<=7)code.emplace(u,int(code.size()));
    }
    Edge edge[5][5];
    for(int i=0;i<5;i++)for(int j=0;j<5;j++) {
        auto &e=edge[i][j];
        auto b=frame(i,j);
        auto translate=[&](Vec a){return express(minusv(a,b[0]),b);};
        e.transport.resize(code.size(),-1);
        for(auto [a,k]:code) {
            Vec z=translate(a);
            if(norm(z)<=7)e.transport[k]=code.at(z);
        }
        e.seed.push_back(code.at(translate({})));
        for(char c:order[i]) {
            if(c-'0'==dir(j))break;
            e.seed.push_back(code.at(translate(direction[c-'0'])));
        }
    }
    queue<int> todo;
    r[0].seen=r[0].pending=true;
    r[0].missing={code.at(direction[1])};
    todo.push(0);
    while(!todo.empty()) {
        int i=todo.front();todo.pop();
        Row &v=r[i];
        v.pending=false;
        for(int w:v.successors) {
            Row &child=r[w];
            auto a=edge[v.symbol][child.symbol].image(v.missing);
            Codes t;
            if(!child.seen)t.swap(a);
            else {
                set_intersection(a.begin(),a.end(),child.missing.begin(),child.missing.end(),
                                 back_inserter(t));
                if(t.size()==child.missing.size())continue;
            }
            child.missing.swap(t);
            child.seen=true;
            if(!child.pending) {todo.push(w);child.pending=true;}
        }
    }
    // Verify the final invariant directly, without trusting queue scheduling.
    assert(r[0].missing==Codes{code.at(direction[1])});
    long total=0,denied=0,edges=0,reachable=0;
    for(auto &v:r) {
        if(!v.seen)continue;
        ++reachable;
        total+=v.missing.size();
        auto absent=[&](Vec a){return binary_search(v.missing.begin(),v.missing.end(),code.at(a));};
        assert(absent(direction[1]) && !absent({}));
        int mask=0;
        for(int w:v.successors) {
             assert(r[w].seen); int j=r[w].symbol;assert(!(mask&(1<<j)));mask|=1<<j;
            auto a=edge[v.symbol][j].image(v.missing);
            auto &b=r[w].missing;
            assert(includes(a.begin(),a.end(),b.begin(),b.end()));
            ++edges;
        }
        for(int j=0;j<5;j++)if(!(mask&(1<<j))) {
            assert(absent(direction[dir(j)]));++denied;
        }
    }
    cout<<reachable<<" reachable of "<<n<<" rows, "<<edges<<" transitions, "<<denied<<" rejected steps, "
        <<total<<" forward absence marks\n";
    // Check every outgoing mark by measuring distance to each other arm.
    int counter[32]{};
    for(int i=1;i<=4;i++)for(int j=1;j<=4;j++)for(int hole=0;hole<5;hole++)if(j!=hole){
        auto b=frame(i,j);
        int mark=0;
        for(int k=0;k<5;k++){
            Vec u=plusv(b[0], k==0 ? b[0] : (k%2 ? b[(k+1)/2] : minusv({},b[k/2])));
            assert(norm(u)==2);
            for(int l=0;l<5;l++)if(l!=j && l!=hole && norm(minusv(u,direction[dir(l)]))==1)
                mark|=1<<k;
        }
        int predicted=26;
        for(int a:{1,3,4})if(express(direction[dir(hole)],b)==direction[dir(a)])predicted-=1<<a;
        assert(mark==predicted && (mark==26 || mark==24 || mark==18 || mark==10));
        ++counter[mark];
    }
    cout<<"Corner flags";
    for(int mark:{26,24,18,10})cout<<" "<<mark<<"x"<<counter[mark];
    cout<<" PASS\n";
}
