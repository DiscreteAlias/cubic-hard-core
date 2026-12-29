// Construct forbidden words in fixed lattice coordinates.
#ifdef NDEBUG
#error Assertions must be active
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using Point=array<int,3>;
using Frame=array<Point,3>;
using Row=array<int,5>;
constexpr Frame standard={{{1,0,0},{0,1,0},{0,0,1}}};
constexpr const char* orders[]={"05342","03542","30542","04352","04532"};
constexpr int signs=32262998;
Point plus_pt(Point p, Point q) {
    return {p[0]+q[0],p[1]+q[1],p[2]+q[2]};
}
Point flip(Point p,int reverse) {
    if(reverse) for(int& x:p)x=-x;
    return p;
}
Point step(const Frame& f,int d) {
    return flip(f[d/2],d&1);
}
int direction(int symbol) {
    return symbol==0?0:symbol+1;
}
Frame turn(const Frame& f,int previous,int symbol) {
    if(symbol==0)return f;
    int d=direction(symbol);
    return {step(f,d), f[0], flip(f[3-d/2], (signs>>(5*previous+symbol))&1)};
}
// The trie starts at zero. Initially zero means no edge supplied.
// Negative edges forbid the corresponding next step.
vector<Row> trie;
int letters[16];
long long forbidden[16];
void forbid(int start,int length) {
    int node=start<0?0:trie[0][start];
    for(int i=0;i<length-1;i++) {
        int a=letters[i];
        if(!trie[node][a]) {
            assert(trie.size()<30000000);
            trie[node][a]=int(trie.size());
            trie.push_back({});
        }
        node=trie[node][a];
        assert(node>0);
    }
    int &last=trie[node][letters[length-1]];
    assert(last<=0);
    last=-1;
    ++forbidden[length];
}
// Track sites deleted at the initial step separately from later deletions.
int blocked[33][33][33];
int& mark(Point x) {
    for(int i:x)assert(i>=-16&&i<=16);
    return blocked[16+x[0]][16+x[1]][16+x[2]];
}
Point first_sites[6];
int count_first;
int distance_to_first(Point x) {
    int best=100;
    for(int i=0;i<count_first;i++){
        Point y=first_sites[i];
        best=min(best,abs(x[0]-y[0])+abs(x[1]-y[1])+abs(x[2]-y[2]));
    }
    return best;
}
void extend(int start,int limit,int n,Point x,const Frame& f) {
    int previous=letters[n-1];
    for(int a=0;a<5;a++) {
        int d=direction(a);
        Point y=plus_pt(x,step(f,d));
        if(mark(y))continue;
        letters[n]=a;
        int r=distance_to_first(y);
        if(r==0){
            if(start>=0||n==limit)forbid(start,n+1);
            continue;
        }
        if(r>limit-n)continue;
        // Delete x, its parent, and earlier neighbors.
        Point added[6]={x,plus_pt(x,step(f,1))};
        int m=2;
        for(int j=0;orders[previous][j]-'0'!=d;j++){
            assert(j<4);
            added[m++]=plus_pt(x,step(f,orders[previous][j]-'0'));
        }
        for(int j=0;j<m;j++)++mark(added[j]);
        extend(start,limit,n+1,y,turn(f,previous,a));
        for(int j=0;j<m;j++)--mark(added[j]);
    }
}
void words(int memory,bool extra) {
    trie.reserve(memory==12?21000000:100000);
    trie.resize(6);
    for(int a=0;a<5;a++)trie[0][a]=a+1;
    for(int previous=0;previous<5;previous++)for(int a=0;a<5;a++){
        int d=direction(a);
        count_first=2;
        first_sites[0]={};
        first_sites[1]=step(standard,1);
        for(int j=0;orders[previous][j]-'0'!=d;j++){
            assert(j<4);
            first_sites[count_first++]=step(standard,orders[previous][j]-'0');
        }
        letters[0]=a;
        extend(previous,memory,1,step(standard,d),turn(standard,previous,a));
    }
    if(extra){
        // Symbol 1 is +y, always visited last. In the new frame all
        // neighbors of the previous site other than this one are gone.
        letters[0]=1;
        count_first=6;
        first_sites[0]={-1,0,0};
        for(int d=1;d<6;d++)first_sites[d]=plus_pt(first_sites[0],step(standard,d));
        extend(-1,memory+2,1,{},standard);
    }
    for(int i=1;i<=15;i++)if(forbidden[i])cerr<<i<<" steps "<<forbidden[i]<<'\n';
    cerr<<"Trie size "<<trie.size()<<'\n';
}
void complete_automaton() {
    vector<int> suffix(trie.size());
    vector<int> queue={0};
    queue.reserve(trie.size());
    for(size_t j=0;j<queue.size();j++){
        int i=queue[j];
        for(int a=0;a<5;a++) {
            int &v=trie[i][a];
            int fallback=i==0?0:trie[suffix[i]][a];
            if(v>0) {
                assert(fallback>=0);
                suffix[v]=fallback;
                queue.push_back(v);
            } else if(v==0)v=fallback;
        }
    }
    assert(queue.size()==trie.size());
}
Row key(Row e,const vector<int>& classes) {
    for(int& v:e)if(v>=0)v=classes[v];
    sort(e.begin(),e.end());
    return e;
}
void quotient() {
    int n=int(trie.size()),width=1;
    while(width<n)width*=2;
    vector<int> ids(n),next(n),index(width);
    int total=1;
    while(true){
        vector<Row> keys;
        keys.reserve(2*total);
        fill(index.begin(),index.end(),-1);
        for(int i=0;i<n;i++){
            Row e=key(trie[i],ids);
            uint64_t h=0;
            for(int v:e)h=(h+v+3)*11400714819323198485ULL;
            int l=(h^(h>>32))&(width-1);
            while(index[l]!=-1&&keys[index[l]]!=e)l=(l+1)&(width-1);
            if(index[l]==-1){index[l]=int(keys.size());keys.push_back(e);}
            next[i]=index[l];
        }
        next.swap(ids);
        if(total==int(keys.size()))break;
        assert(int(keys.size())>total);
        total=int(keys.size());
    }
    // Verify the quotient directly, including multiplicities.
    vector<int> last(total,-1);
    for(int i=0;i<n;i++)last[ids[i]]=i;
    for(int i=0;i<n;i++)assert(key(trie[i],ids)==key(trie[last[ids[i]]],ids));
    cout<<total<<'\n';
    for(int i:last){
        assert(i>=0);
        cout<<5-count(trie[i].begin(),trie[i].end(),-1);
        for(int v:trie[i])if(v>=0)cout<<' '<<ids[v];
        cout<<'\n';
    }
    cout.flush();
    assert(cout);
    cerr<<"Classes "<<total<<'\n';
}
int main(int argc,char** argv) {
    ios::sync_with_stdio(false);
    assert(argc==3);
    int m=stoi(argv[1]),extra=stoi(argv[2]);
    assert((m==8||m==10||m==12)&&(extra==0||extra==1));
    words(m,extra);
    complete_automaton();
    quotient();
}
