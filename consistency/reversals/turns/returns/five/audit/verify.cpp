// Check untrusted fixed intercept tables on an independent mesh of lower chords.
#ifdef NDEBUG
#error "Assertions are required."
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <vector>

using namespace std;
using I = int64_t;
using Wide = __int128;
constexpr int N=359225, K=16, M=32, B=1<<24;
constexpr I D=1LL<<30, C=1000000, ONE=C*C;
using Line = array<int32_t,K>;
using Heights = array<Line,3>;
static_assert(sizeof(Heights)==4*3*K);
struct Row {
    int letter, degree;
    array<int,5> next;
};
struct Cell {
    I lo, hi, u[2], v[2];
};
constexpr int levels=6;
array<vector<Cell>,levels> cells;
array<I,levels> calls;

struct Test {
    // Five rows in pressure.md and the all-length row in budget.md. Parameters here use units of 1/10000.
    int q, alpha, radius;
    bool turn, start;
    int beta;
};
constexpr Test tests[] = {
    {9925, 8900, 1100, false, false, 10000},
    {9975, 8500, 1300, true,  false, 10000},
    {9925, 7700, 1300, false, true,  10000},
    {11268,12700,10000,false, false, 10000},
    {9999, 7090, 1930, false, true,  10900},
    {10000,9600, 1100, false, false, 10000}
};

vector<Row> read_walk(const char *path) {
    ifstream in(path);
    int n;
    assert(in>>n && n==N);
    vector<Row> rows(N);
    for (auto& r:rows) {
        assert(in>>r.letter>>r.degree);
        assert(0<=r.letter && r.letter<5 && 0<=r.degree && r.degree<=5);
        for (int i=0; i<r.degree; ++i)
            assert(in>>r.next[i] && 0<=r.next[i] && r.next[i]<N);
    }
    in>>ws;
    assert(in.eof() && rows[0].letter==0);
    for (auto& r:rows)
        for (int i=0; i<r.degree; ++i)
            for (int j=0; j<i; ++j)
                assert(rows[r.next[i]].letter!=rows[r.next[j]].letter);
    return rows;
}

// Balanced base five encodes a physical offset x+5y+25z for |x|,|y|,|z|<=2.
// Count shell configurations by which arms they block.
I cap(const Row& r, const vector<Row>& rows) {
    constexpr int step[5]={1,5,-5,25,-25};
    int blocks[101]={};
    for (int i=0; i<5; ++i) {
        const auto& a=rows[r.next[i]];
        int j=a.letter, x=step[j], y=5, z=25;
        if (j) {
            y=1;
            if (j>=3) z=5;
            if ((32262998>>(5*r.letter+j))&1) z=-z;
        }
        int axes[5]={x,y,-y,z,-z};
        for (int h=0; h<a.degree; ++h) {
            int dest=x+axes[rows[a.next[h]].letter];
            assert(-50<=dest && dest<=50 && dest!=0);
            blocks[50+dest] |= 1<<j;
        }
    }
    array<I,32> ways{};
    ways[0]=1;
    for (int mask:blocks) if (mask) {
        auto prev=ways;
        for (int u=0; u<32; ++u) ways[u|mask]+=prev[u];
    }
    I occupied=0,vacant=0;
    for (unsigned u=0; u<32; ++u) {
        occupied+=ways[u];
        vacant+=ways[u]<<(5-__builtin_popcount(u));
    }
    assert(0<occupied && occupied<=(1<<17) && occupied<=vacant);
    return 1+(C*occupied-1)/(occupied+vacant);
}

I multiplier(const Test& test, const Cell& c, I bound, int record, bool turn) {
    if (!record || (test.turn && !turn)) return ONE;
    if (test.start && record==2) return test.beta*(ONE/10000);
    const I center=225000, radius=100LL*test.radius;
    if (c.lo<center-radius || c.hi>center+radius) {
        assert(test.alpha<9000 || (test.alpha==9600 && test.radius==1100));
        return ONE;
    }
    auto cost=[&](I x) {
        return (x-center)*(x-center)+4000*max<I>(0,bound-x);
    };
    return test.alpha*(ONE/10000)+max(cost(c.lo),cost(c.hi));
}

// For the entire cell require one common child line to fit under EVERY
// parent line at both endpoints, with the chord error already removed.
bool verify(const Line& parent, const Line& child, const Test& test,
            I bound, int record, bool turn, int row, int level=0, int start=0, int stop=7*M/2) {
    const I q=test.q*(ONE/10000);
    const int mesh=M<<level;
    calls[level]+=stop-start;
    for (int a=start; a<stop; ++a) {
        const Cell& c=cells[level][a];
        const I m=multiplier(test,c,bound,record,turn);
        I left=numeric_limits<I>::max(), right=left;
        for (int k=0; k<K; ++k) {
            left=min(left,parent[k]*c.u[0]+k*B*c.v[0]);
            right=min(right,parent[k]*c.u[1]+k*B*c.v[1]);
        }
        auto fits=[&](int h) {
            I x=child[h]+I(h)*a*(B/mesh);
            I y=x+h*(B/mesh);
            return Wide(m)*(D*x)<=Wide(q)*left && Wide(m)*(D*y)<=Wide(q)*right;
        };
        int j=0;
        while (j<K && !fits(j)) ++j;
        if (j<K) continue;
        if (level+1<levels) {
            if (!verify(parent,child,test,bound,record,turn,row,level+1,2*a,2*a+2)) return false;
        } else {
            cerr<<"Rejected row "<<row<<" record "<<record<<" cell "<<a
                <<" bound "<<bound<<" multiplier "<<m<<'\n';
            return false;
        }
    }
    return true;
}

void check(const vector<Row>& rows, const vector<I>& caps, int index, const char *path) {
    auto test=tests[index];
    calls.fill(0);
    ifstream in(path,ios::binary);
    vector<Heights> w(N);
    assert(in.read(reinterpret_cast<char*>(w.data()),N*sizeof(Heights)));
    assert(in.peek()==EOF && in.eof());
    for (const auto& h:w) for (const auto& v:h) for (auto a:v)
        assert(B/10000<=a && a<=12*B);
    for (int r=0; r<N; ++r) {
        const auto& row=rows[r];
        Line parent{}, child{};
        for (int k=0; k<K; ++k) {
            parent[k]=min({w[r][0][k],w[r][1][k],w[r][2][k]});
            // Every nonfull subset lies in one of these choices.
            int choices=row.degree==5?5:1;
            for (int option=0; option<choices; ++option) {
                int omit=row.degree==5?option:-1;
                int sum=0;
                for (int h=0; h<row.degree; ++h) if (h!=omit)
                    sum+=w[row.next[h]][0][k];
                child[k]=max(child[k],sum);
            }
        }
        assert(verify(parent,child,test,0,0,false,r));
        if (row.degree==5) for (int i=0; i<3; ++i) {
            child.fill(0);
            for (int v:row.next) for (int k=0; k<K; ++k)
                child[k]+=w[v][min(2,i+1)][k];
            assert(verify(w[r][i],child,test,caps[r],i,row.letter!=0,r));
        }
    }
    cout<<"test "<<index+1<<" q "<<test.q<<" alpha "<<test.alpha<<" PASS";
    for(auto n:calls) cout<<" "<<n;
    cout<<endl;
}

int main(int argc, char** argv) {
    assert(argc==8 || argc==4);
    auto rows=read_walk(argv[1]);
    vector<I> caps(N);
    int full=0;
    for (int r=0; r<N; ++r) if (rows[r].degree==5) {
        caps[r]=cap(rows[r],rows);
        ++full;
    }
    assert(full==115654 && (caps[9]+999)/1000==427);
    ifstream grid(argv[2]);
    for(int level=0;level<levels;++level) cells[level].resize((7*M/2)<<level);
    for(auto& gridcells:cells) for (auto& c:gridcells) {
        assert(grid>>c.lo>>c.hi>>c.u[0]>>c.v[0]>>c.u[1]>>c.v[1]);
        assert(0<c.lo && c.lo<c.hi && c.hi<=C/2);
        for (int a:{0,1}) {
            assert(0<c.u[a] && c.u[a]<35*D);
            assert(0<c.v[a] && c.v[a]<2*D);
        }
    }
    grid>>ws;
    assert(grid.eof());
    cout<<N<<" rows, "<<full<<" possible full, "<<cells[0].size()<<" initial cells, "
        <<(N+3*full)*cells[0].size()<<" initial cell tests per table"<<endl;
    if (argc==4) check(rows,caps,5,argv[3]);
    else for (int i=0; i<5; ++i) check(rows,caps,i,argv[i+3]);
}
