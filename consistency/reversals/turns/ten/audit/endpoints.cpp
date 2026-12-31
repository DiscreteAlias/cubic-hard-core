// Independent check of the nine-path inequalities on a supplied height table.
// Input order is walk, mesh, catalog, intercepts. All rounding is integral.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <tuple>
#include <vector>

using namespace std;
using I = int64_t;
constexpr int N = 359225, K = 71, H = 50;
constexpr int B = 100000000, step = B/200, rate = 99985000;
constexpr int arm_pad = 750, parent_pad = 700;
constexpr array<int,5> starts{161,175,189,205,222};
constexpr I inf = numeric_limits<I>::max();
using Profile = array<I,H>;
using LineSet = array<int32_t,K>;
using Heights = array<LineSet,5>;

void require(bool condition, const char* what) {
    if (!condition) {
        cerr << "FAIL " << what << '\n';
        exit(1);
    }
}
int number(ifstream& input, int lo, int hi) {
    int x;
    require(bool(input >> x) && lo <= x && x <= hi, "bad integer or missing field");
    return x;
}
void finish(ifstream& input) {
    input >> ws;
    require(input.eof() && !input.bad(), "trailing data or read error");
}

struct Row {
    int symbol, exits;
    array<int,5> to;
};
struct Node { int p, t; };
struct Pattern {
    unsigned required;
    int group;
    array<int,4> arm;
    array<int,4> mask;
};
struct Data {
    vector<Row> rows;
    array<Node,695> mesh;
    array<vector<Pattern>,5> cases;
    unique_ptr<Heights[]> table;
    explicit Data(char** argv) : rows(N), table(new Heights[N]) {
        ifstream walk(argv[1]), grid(argv[2]), labels(argv[3]), heights(argv[4],ios::binary);
        number(walk,N,N);
        for (Row& r : rows) {
            r.symbol = number(walk,0,4);
            r.exits = number(walk,0,5);
            r.to.fill(-1);
            for (int j=0; j<r.exits; ++j) r.to[j] = number(walk,0,N-1);
        }
        finish(walk);
        for (Row& r : rows) {
            auto input = r.to;
            r.to.fill(-1);
            r.exits = 0;
            for (int w : input) if (w >= 0) {
                int j = rows[w].symbol;
                require(r.to[j] < 0, "repeated symbol");
                r.to[j] = w;
                r.exits |= 1 << j;
            }
        }
        for (Node& n : mesh) {
            n.p = number(grid,3000000,B/2);
            n.t = number(grid,0,69314800-1);
        }
        finish(grid);
        for (int n=0; n<28465; ++n) {
            int incoming = number(labels,1,4);
            int hole = number(labels,0,4);
            number(labels,1,1<<20);    // geometric mask, independently audited upstream
            int first = number(labels,starts[0],555);
            Pattern p{};
            p.group = int(upper_bound(starts.begin(),starts.end(),first)-starts.begin())-1;
            int count = 0, i = 0;
            for (int j=0; j<5; ++j) {
                int m = number(labels,0,31);
                if (j == hole) {
                    require(m == 0,"exit on absent arm");
                    continue;
                }
                p.arm[i] = j;
                p.mask[i++] = m;
                // The presence bit distinguishes a leaf from a missing arm.
                p.required |= unsigned(32+m) << (6*j);
                count += __builtin_popcount(m);
            }
            require(count == 9, "path count");
            for (int j=0; j<5; ++j) number(labels,0,694);  // do not use arm cutoffs
            cases[incoming].push_back(p);
        }
        finish(labels);
        static_assert(sizeof(Heights)==1420 && sizeof(unsigned)>=4);
        uint32_t one = 1;
        require(*reinterpret_cast<unsigned char*>(&one)==1,"need little endian");
        heights.read(reinterpret_cast<char*>(table.get()),N*sizeof(Heights));
        require(heights && heights.peek()==EOF && !heights.bad(), "height length");
        for (int v=0; v<N; ++v) for (const auto& flag : table[v])
            for (int x : flag) require(-2*B <= x && x <= 2*B, "height range");
    }

    template<class F> void compatible(int v, F visit) const {
        const Row& r = rows[v];
        if (!r.symbol || __builtin_popcount(r.exits)<4) return;
        unsigned available = 0;
        for (int j=0; j<5; ++j) if (r.to[j]>=0)
            available |= unsigned(32+rows[r.to[j]].exits) << (6*j);
        for (const Pattern& p : cases[r.symbol])
            if ((available & p.required) == p.required) visit(p);
    }

    // At fixed mesh node j, w is an upper ordinate scaled by 16 B.
    void sample(Profile& out, int j, I w) const {
        const auto [p,t] = mesh[j];
        I y = (p*max(I{0},w)+B-1)/B + 16*arm_pad;
        #pragma omp simd
        for (int h=0; h<H; ++h) {
            int a = h-37;
            out[h] = max(out[h], y+a*I(t)+max(0,a));
        }
    }

    Profile support(int w, int m) const {
        Profile out;
        if (!m) {
            for (int h=0; h<H; ++h)
                out[h] = I(h-37)*mesh[0].t + max(0,h-37);
            return out;
        }
        out.fill(-inf);
        array<I,K> d{};
        for (int j=0; j<5; ++j) if ((m>>j)&1) {
            int u = rows[w].to[j];
            require(u>=0, "bad terminal");
            for (int k=0; k<K; ++k) d[k] += 16LL*table[u][0][k];
        }
        int degree = __builtin_popcount(m), end = min(139*degree,694);
        I previous = 0;
        for (int j=6*degree; j<end; ++j) {
            // Choose one whole line. Searching the exact midpoint only
            // makes this bound tighter and is not required for validity.
            I x = I(j)*step + step/2;
            I best = inf;
            // Encode a tie-break by index in the low seven bits.
            #pragma omp simd reduction(min:best)
            for (int k=0; k<K; ++k) {
                I mid = d[k] + (k-18)*x;
                best = min(best,128*mid+k);
            }
            int index = int(uint64_t(best) & 127);
            best = (best-index)/128;
            I half = I(index-18)*(step/2);
            sample(out,j,max(previous,best-half));
            previous = best+half;
        }
        sample(out,end,previous);
        return out;
    }

    // Compute rho times the least parent line, less the interpolation
    // reserve, in units of 1/(16 B^2). No division or rounding here.
    array<I,556> allowances(int v) const {
        array<I,556> allowed{};
        LineSet d = table[v][0];
        for (int f=1; f<5; ++f) for (int k=0; k<K; ++k)
            d[k] = min(d[k],table[v][f][k]);
        for (int j=starts[0]; j<=555; ++j) {
            I lower = inf;
            for (int k=0; k<K; ++k)
                lower = min<I>(lower,16LL*d[k]+I(k-18)*mesh[j].t+min(0,k-18));
            allowed[j] = rate*lower - 16LL*B*parent_pad;
        }
        return allowed;
    }
};

using Location = tuple<I,int,int,int>; // slack, walk row, group start, cell
struct Report {
    Location worst{inf,-1,-1,-1};
    I rows = 0;
    array<I,5> instances{}, groups{};
};

int main(int argc,char** argv) {
    require(argc==5,"supply walk grid catalog heights");
    const Data data(argv);
    // Collect exactly the arm problems requested. A mask is one bit in
    // needed[w]. Each profile is then computed once and never modified.
    vector<unsigned> needed(N);
    #pragma omp parallel
    {
        vector<unsigned> local(N);
        #pragma omp for schedule(dynamic,128)
        for (int v=0; v<N; ++v) {
            data.compatible(v,[&](const Pattern& p) {
                for (int i=0; i<4; ++i)
                    local[data.rows[v].to[p.arm[i]]] |= 1u << p.mask[i];
            });
        }
        #pragma omp critical
        for (int w=0; w<N; ++w) needed[w] |= local[w];
    }
    vector<array<int,32>> ids(N);
    int count = 0;
    for (int w=0; w<N; ++w) for (int m=0; m<32; ++m)
        ids[w][m] = ((needed[w]>>m)&1) ? count++ : -1;
    unique_ptr<Profile[]> profiles(new Profile[count]);
    #pragma omp parallel for schedule(dynamic,16)
    for (int w=0; w<N; ++w) for (int m=0; m<32; ++m)
        if (ids[w][m]>=0) profiles[ids[w][m]] = data.support(w,m);
    cout << "arm profiles " << count << endl;
    Report total;
    #pragma omp parallel
    {
        Report result;
        #pragma omp for schedule(dynamic,32)
        for (int v=0; v<N; ++v) {
            array<Profile,5> envelope;
            for (auto& x : envelope) x.fill(-inf);
            data.compatible(v,[&](const Pattern& p) {
                ++result.instances[p.group];
                const auto get = [&](int i) -> const Profile& {
                    int ix = ids[data.rows[v].to[p.arm[i]]][p.mask[i]];
                    require(ix>=0,"missing arm profile");
                    return profiles[ix];
                };
                const auto& a=get(0);
                const auto& b=get(1);
                const auto& c=get(2);
                const auto& d=get(3);
                auto& y = envelope[p.group];
                #pragma omp simd
                for (int h=0; h<H; ++h)
                    y[h] = max(y[h],a[h]+b[h]+c[h]+d[h]);
            });
            if (all_of(envelope.begin(),envelope.end(),
                       [](const Profile& p){ return p[0]==-inf; })) continue;
            ++result.rows;
            const auto allowed = data.allowances(v);
            for (int g=0; g<5; ++g) {
                const auto& y=envelope[g];
                if (y[0]==-inf) continue;
                ++result.groups[g];
                for (int j=starts[g]; j<555; ++j) {
                    // A single h must work at BOTH endpoints of this cell.
                    I slack = -inf;
                    #pragma omp simd reduction(max:slack)
                    for (int h=0; h<H; ++h) {
                        I slope = I(h-37)*step;
                        I w = y[h]-j*slope;
                        I left = allowed[j]-data.mesh[j].p*max(I{0},w);
                        I right = allowed[j+1]-data.mesh[j+1].p*max(I{0},w-slope);
                        slack = max(slack, min(left,right));
                    }
                    result.worst = min(result.worst,Location{slack,v,starts[g],j});
                }
            }
        }
        #pragma omp critical
        {
            total.rows += result.rows;
            total.worst = min(total.worst,result.worst);
            for (int g=0; g<5; ++g) {
                total.instances[g] += result.instances[g];
                total.groups[g] += result.groups[g];
            }
        }
    }
    I combinations = 0, cells = 0;
    for (int g=0; g<5; ++g) {
        cout << "start " << starts[g] << " instances " << total.instances[g]
             << " groups " << total.groups[g] << '\n';
        combinations += total.instances[g];
        cells += total.groups[g]*(555-starts[g]);
    }
    cout << "rows " << total.rows << " instances " << combinations
         << " cells " << cells << '\n';
    auto [slack,v,g,j] = total.worst;
    cout << "least slack " << slack << '/' << 16LL*B*B << " row "
         << v << " start " << g << " cell " << j << '\n';
    require(combinations==241181776 && cells>0 && slack>=0, "coverage or inequality");
    cout << "largest passing parent reserve " << parent_pad+slack/(16LL*B)
         << '/' << B << '\n';
    cout << "PASS nine paths at " << rate << '/' << B << '\n';
}
