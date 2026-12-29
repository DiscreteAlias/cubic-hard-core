// Independent checker of a witness that the compressed graph covers legal walks.
// Neither completeness of the forbidden-word list nor minimality of the quotient
// is needed. The trie and proposed class assignment are untrusted.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

using V = std::array<int,3>;
using Frame = std::array<V,3>;
using Arc = std::array<int,5>;
using I = long long;
constexpr int N = 20376419;
constexpr int C = 4749044;
constexpr int Max = 15;
static_assert(sizeof(int)==4 && sizeof(Arc)==20);
constexpr V X{1,0,0}, Y{0,1,0}, Z{0,0,1}, Zero{};
constexpr V step[] = {X,Y,{0,-1,0},Z,{0,0,-1}};
// Rank of each symbol among the five directions, for each previous symbol.
constexpr int rank_by_symbol[5][5] = {
    {0,4,2,3,1}, {0,4,1,3,2}, {1,4,0,3,2}, {0,4,2,1,3}, {0,4,3,1,2}
};
// Sign on the remaining axis on turns, indexed by previous and next symbols.
constexpr int orientation[5][5] = {
    {1,-1,-1, 1,-1}, {1,-1, 1,-1,-1}, {1,-1, 1, 1,-1},
    {1, 1, 1,-1,-1}, {1,-1,-1,-1,-1}
};

void need(bool ok, const char* problem) {
    if (!ok) throw std::runtime_error(problem);
}

V add(V a,V b) { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
V times(int x,V a) { return {x*a[0],x*a[1],x*a[2]}; }
V embed(const Frame& f,V a) {
    return add(add(times(a[0],f[0]),times(a[1],f[1])),times(a[2],f[2]));
}
int norm(V a) { return std::abs(a[0])+std::abs(a[1])+std::abs(a[2]); }
int det(const Frame& a) {
    auto [x,y,z]=a;
    return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])
          +x[2]*(y[0]*z[1]-y[1]*z[0]);
}

// Express a final point q, given in the frame after the step, in the frame
// before the step. Compose these affine maps from the end of the word.
V back(V q,int prev,int symbol) {
    auto [x,y,z]=q;
    int w=orientation[prev][symbol]*z;
    switch (symbol) {
        case 0: return {1+x,y,z};
        case 1: return {y,1+x,w};
        case 2: return {y,-1-x,w};
        case 3: return {y,w,1+x};
        default: return {y,w,-1-x};
    }
}

// Verify all affine basis images against the order and frame rules, including
// every reflected frame. Check the last-choice deletion set in its new frame.
void orientations() {
    constexpr const char* order[5]={"05342","03542","30542","04352","04532"};
    int direct=0, reflected=0, tests=0, extra=0;
    std::array<int,3> perm{0,1,2};
    do {
        for (int mask=0; mask<8; ++mask) {
            Frame f{};
            for (int i=0; i<3; ++i) f[i][perm[i]]=(mask&(1<<i))?-1:1;
            int sign=det(f);
            need(std::abs(sign)==1, "frame determinant");
            (sign==1 ? direct : reflected)++;
            for (int p=0; p<5; ++p) for (int a=0; a<5; ++a) {
                int direction=(a==0 ? 0 : a+1);
                need(order[p][rank_by_symbol[p][a]]-'0'==direction,"order rank");
                V move=times(direction%2 ? -1:1,f[direction/2]);
                Frame next=f;
                if (a!=0) {
                    int zsign=(32262998 & (1<<(5*p+a))) ? -1 : 1;
                    next={move,f[0],times(zsign,f[3-direction/2])};
                }
                need(std::abs(det(next))==1,"nonorthogonal turn");
                for (V q : {Zero,X,Y,Z}) {
                    need(embed(f,back(q,p,a))==add(move,embed(next,q)),"frame mismatch");
                }
                ++tests;
                if (a==1) {
                    need(rank_by_symbol[p][a]==4,"extra step must be last");
                    std::set<V> deleted{Zero,times(-1,f[0])};
                    for (int b=0; b<5; ++b) if (b!=a) deleted.insert(embed(f,step[b]));
                    V parent=times(-1,X);
                    std::set<V> after;
                    for (V delta : {Zero,times(-1,X),Y,times(-1,Y),Z,times(-1,Z)}) {
                        after.insert(add(move,embed(next,add(parent,delta))));
                    }
                    need(deleted==after && deleted.size()==6, "extra deletion set");
                    ++extra;
                }
            }
        }
    } while(std::next_permutation(perm.begin(),perm.end()));
    need(direct==24 && reflected==24,"frame count");
    std::cout << "Frames " << direct << " proper, " << reflected << " reflected\n"
              << "Affine frame checks " << tests << ", last-choice set checks " << extra << '\n';
}

using Word = std::array<int,Max>;
std::array<I,Max+1> lengths{};
I direct_count=0, inherited=0, accepted=0;

// All recorded prohibitions must hit a site known absent at the first step.
// Shorter words include a previous symbol. The length-15 words start with 1.
void rejection(const Word& word,int n) {
    need(n>=4 && n<=Max && (n%2==0 || n==Max), "unexpected forbidden length");
    V end=Zero;
    for (int j=n-1; j>=1; --j) end=back(end,word[j-1],word[j]);
    if (n==Max) {
        need(word[0]==1 && end!=Zero && norm(add(end,X))<=1, "invalid extra rejection");
    } else {
        int prev=word[0], first=word[1];
        bool absent=(end==Zero || end==times(-1,X));
        for (int a=0; a<5; ++a)
            if (rank_by_symbol[prev][a]<rank_by_symbol[prev][first] && end==step[a])
                absent=true;
        need(absent,"invalid first-deletion rejection");
    }
    ++lengths[n];
    ++direct_count;
}

template<class A> std::vector<A> read_vector(const char* name) {
    std::ifstream in(name,std::ios::binary);
    std::vector<A> out(N);
    need(bool(in.read(reinterpret_cast<char*>(out.data()),out.size()*sizeof(A))),
         "binary input too short");
    need(in.peek()==EOF && in.eof() && !in.bad(),"trailing binary input");
    return out;
}

std::vector<Arc> read_graph(const char* name) {
    std::ifstream in(name);
    int n;
    need((in>>n) && n==C,"wrong graph size");
    std::vector<Arc> graph(C);
    for (Arc& r:graph) {
        int d;
        need((in>>d) && d>=0 && d<=5,"wrong graph degree");
        r.fill(-1);
        for (int j=0;j<d;++j)
            need((in>>r[j]) && r[j]>=0 && r[j]<C,"invalid class target");
        std::sort(r.begin(),r.end());
    }
    in>>std::ws;
    need(in.eof() && !in.bad(),"trailing graph data");
    return graph;
}

struct Audit {
    const std::vector<Arc>& raw;
    const std::vector<int>& id;
    const std::vector<Arc>& graph;
    std::vector<int> suffix;
    Word word{};

    // Find the longest proper suffix which is itself a raw prefix. This
    // rescans the raw trie from its root instead of completing transitions.
    int proper(int n) const {
        for (int shift=1; shift<n; ++shift) {
            int v=0;
            for (int i=shift; i<n; ++i) {
                v=raw[v][word[i]];
                if (v<=0) break;
            }
            if (v>0) return v;
        }
        return 0;
    }

    void visit(int v,int depth) {
        need(depth<Max && suffix[v]==-1,"bad trie depth, duplicate or cycle");
        suffix[v]=proper(depth);
        for (int a=0; a<5; ++a) {
            word[depth]=a;
            int u=raw[v][a];
            if (u>0) visit(u,depth+1);
            else if (u==-1) rejection(word,depth+1);
        }
    }

    void run() {
        suffix.assign(N,-1);
        for (int u : raw[0]) need(u>0,"missing one-letter prefix");
        std::vector<bool> classes(C);
        for (int v=0; v<N; ++v) {
            for (int u:raw[v]) need(u>=-1 && u<N,"trie index");
            need(id[v]>=0 && id[v]<C,"unknown class");
            classes[id[v]]=true;
        }
        need(std::find(classes.begin(),classes.end(),false)==classes.end(),"unused class");
        visit(0,0);
        need(std::find(suffix.begin(),suffix.end(),-1)==suffix.end(),"unvisited prefix");
        for (int v=0; v<N; ++v) {
            Arc actual;
            for (int a=0; a<5; ++a) {
                int state=v;
                while (raw[state][a]==0) state=suffix[state];
                int u=raw[state][a];
                if (u<0) {
                    actual[a]=-1;
                    if (state!=v) ++inherited;
                } else {
                    actual[a]=id[u];
                    ++accepted;
                }
            }
            std::sort(actual.begin(),actual.end());
            need(actual==graph[id[v]],"child multiset mismatch");
        }
        for (int i=0; i<=Max; ++i)
            if (lengths[i]) std::cout << "Forbidden words of length " << i << ": " << lengths[i] << '\n';
        need(direct_count+inherited+accepted==5LL*N,"transition count mismatch");
        std::cout << "Direct rejections " << direct_count << "\nInherited rejections " << inherited
                  << "\nAllowed transitions " << accepted << "\nInitial class " << id[raw[0][0]]
                  << "\nPASS " << N << " prefixes, " << C << " classes\n";
    }
};

int main(int argc,char** argv) try {
    need(argc==4,"usage: geometry trie.bin class.bin candidate.txt");
    orientations();
    const auto raw=read_vector<Arc>(argv[1]);
    const auto id=read_vector<int>(argv[2]);
    const auto graph=read_graph(argv[3]);
    Audit audit{raw,id,graph,{}};
    audit.run();
    return 0;
} catch (const std::exception& e) {
    std::cerr << "ERROR " << e.what() << '\n';
    return 1;
}
