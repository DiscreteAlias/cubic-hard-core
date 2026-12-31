#include "examples.hpp"

#include <cmath>
#include <limits>

using namespace walk;
namespace {
using Int = std::uint64_t;
using Weights = vector<Int>;
constexpr Int unit = 1000000000, million = 1000000;
constexpr Int A[] = {0,166667,211786,229981,240369,247088};
constexpr Int C[] = {0,0,376,279,229,197};

struct Pair {
    Int u, root;
};
Pair operator+(Pair a, Pair b) { return {a.u+b.u,a.root+b.root}; }
Pair larger(Pair a, Pair b) { return a.u > b.u ? a : b; }
Pair smaller(Pair a, Pair b) { return a.u > b.u ? b : a; }
void order_pair(Pair &a, Pair &b) {
    Pair h = larger(a,b);
    b = smaller(a,b);
    a = h;
}

template<bool up> Pair make_pair_value(Int u) {
    check(u <= 100*unit, "state bound");
    Int x = u*million;
    // Floating point only guesses the floor. Check both adjacent inequalities.
    double guess = std::sqrt(double(x));
    check(guess >= 0 && guess <= 316227767, "root guess");
    Int r = Int(guess);
    if (r*r > x) --r;
    check(r*r <= x && (r+1)*(r+1) > x, "integer square root");
    return {u,r+Int(up && r*r < x)};
}

template<bool up> inline Int divide(Int x, Int d) {
    return (x + (up ? d-1 : 0))/d;
}
template<bool up, int d> inline Int score(Pair total) {
    if constexpr (d==1) return total.u*A[1];
    Int equal = divide<up>(total.root*total.root,d*million);
    equal = std::min(total.u,equal);
    Int projected = divide<up>((1000-C[d])*total.u+C[d]*equal,1000);
    return A[d]*projected;
}

// A small subset never emits a flag. At degree three a single exit can
// be banned. Sort the other four or five; put the banned one back only
// for degrees one and two. Absent symbols have value zero.
template<bool up> Int small(const Pair* a, int banned, int d, int t) {
    Pair s0{}, s1{}, s2{}, extra{};
    for (int j=0; j<5; ++j) {
        Pair x = a[j];
        if (j==banned) { extra=x; continue; }
        order_pair(s0,x);
        order_pair(s1,x);
        s2 = larger(s2,x);
    }
    Pair first = larger(s0,extra);
    Int best = score<up,1>(first);
    if (d>=2)
        best = std::max(best,score<up,2>(first+larger(s1,smaller(s0,extra))));
    if (t>=3)
        best = std::max(best,score<up,3>(s0+s1+s2));
    return best;
}

struct Four {
    int step[4], next_flag[4];
};
using Level = vector<array<Pair,5>>;
struct Solver {
    const vector<Row>& rows;
    vector<Four> fours[5][32];
    vector<int> needed;
    explicit Solver(const vector<Row>& r) : rows(r), needed(n,1) {
        for (int i=0; i<5; ++i) for (int live=0; live<32; ++live)
            for (int y=live; y; y=(y-1)&live) if (pop(y)==4) {
                Four f{};
                int k=0;
                for (int j=0; j<5; ++j) if (y & bit(j)) {
                    f.step[k]=j;
                    f.next_flag[k++]=flag(i,y,j);
                }
                fours[i][live].push_back(f);
            }
        for (const Row& v : rows)
            for (const Four& f : fours[v.in][v.allowed])
                for (int k=0; k<4; ++k)
                    needed[v.next[f.step[k]]] |= bit(f.next_flag[k]);
        int count=0;
        for (int f : needed) count += pop(f);
        std::cout << "row and flag pairs needed " << count << std::endl;
    }

    template<bool up> Weights apply(int horizon, const Weights& w) const {
        vector<Pair> terminal(n);
        for (int v=0; v<n; ++v) terminal[v]=make_pair_value<up>(w[v]);
        Level in(n), out(n);
        for (int t=1; t<=horizon; ++t) {
            #pragma omp parallel for schedule(static)
            for (int v=0; v<n; ++v) {
                const Row& r=rows[v];
                int d=pop(r.allowed);
                if (d==0) continue;
                Pair plain[5]{}, pay[5]{};
                for (int j=0; j<5; ++j) if (r.next[j]>=0) {
                    int m = r.next[j];
                    plain[j]=in[m][0];
                    pay[j]=larger(plain[j],terminal[m]);
                }
                Int large = 0;
                if (d==5)
                    large=score<up,5>(plain[0]+plain[1]+plain[2]+plain[3]+plain[4]);
                for (const Four& f : fours[r.in][r.allowed]) {
                    Pair total{};
                    for (int k=0; k<4; ++k)
                        total = total + in[r.next[f.step[k]]][f.next_flag[k]];
                    large = std::max(large,score<up,4>(total));
                }
                // The degree-three rule governs permission to stop, not
                // permission to continue. Test all plain continuations.
                large = std::max(large,small<up>(plain,5,d,d));
                int banned = r.in==1 ? 0 : r.in==3 ? 3 : 5;
                int eligible = pop(r.allowed & ~bit(banned));
                int want = t==horizon ? 1 : needed[v];
                for (int f=0; f<5; ++f) if (want & bit(f)) {
                    int mark = r.in==0 ? 0 : masks[f];
                    Pair values[5];
                    for (int j=0; j<5; ++j) values[j]=(mark & bit(j)) ? pay[j] : plain[j];
                    Int best=mark ? std::max(large,small<up>(values,banned,d,eligible)) : large;
                    out[v][f]=make_pair_value<up>(divide<up>(best,million));
                }
            }
            in.swap(out);
        }
        Weights ans(n);
        for (int v=0; v<n; ++v) ans[v]=in[v][0].u;
        return ans;
    }
};

template<bool upper> void compare(const Weights& w, const Weights& out,
                                  const Mark& support, const char *tag, Int target) {
    int count=0, arg=-1;
    Int ratio=upper ? 0 : std::numeric_limits<Int>::max();
    for (int v=0; v<n; ++v) if (support[v] && w[v]) {
        if constexpr (upper)
            check(w[v]>=unit/100 && w[v]<=2*unit, "terminal bounds");
        ++count;
        Int r=divide<upper>(out[v]*million,w[v]);
        if (arg<0 || (upper ? r>ratio : r<ratio)) { ratio=r; arg=v; }
    }
    check(count && (!upper || count==walk::size(support)), "empty or incomplete support");
    std::cout << tag << " positive " << count << " ppm " << ratio << " row " << arg
              << " input " << w[arg] << " output " << out[arg] << std::endl;
    check(upper ? ratio<=target : ratio>=target, "failed comparison");
}
}

int main(int argc, char** argv) {
    check(argc==2 || argc==3, "supply a pinned walk file and optional output mask");
    auto rows=read(argv[1]);
    check_absence(rows);
    Mark all(n,1), starts=reachable(rows,0);
    std::cout << "reachable from row zero " << walk::size(starts) << std::endl;
    Mark four=reachable(rows,4), deep=reachable(rows,5);
    auto stop=endpoints(rows,deep);
    auto broad=census(rows,four,endpoints(rows,four),4,75959);
    auto witnessed=census(rows,deep,stop,5,75475);
    for (int v=0; v<n; ++v) if (witnessed[v]) check(broad[v], "endpoint nesting");
    if (argc==3) {
        std::ofstream out(argv[2],std::ios::binary);
        out.write(reinterpret_cast<const char *>(witnessed.data()),n);
        out.close();
        check(bool(out), "writing endpoint mask");
    }
    Solver solver(rows);
    Weights w(n,unit);
    for (int k=1; k<=3; ++k) {
        w=solver.apply<true>(16,w);
        for (Int& u : w) u=std::max(unit/100,u);
        std::cout << "upper pass " << k << std::endl;
    }
    auto upper=solver.apply<true>(16,w);
    compare<true>(w,upper,all,"upper 16",994263);
    check(994263*Int(100) < 9972*Int(9972), "upper factor");
    Weights z(n,unit);
    for (int k=1; k<=2; ++k) {
        z=solver.apply<false>(17,z);
        std::cout << "lower pass " << k << std::endl;
    }
    auto lower=solver.apply<false>(17,z);
    compare<false>(z,lower,all,"lower 17",1045162);
    compare<false>(z,lower,starts,"reachable 17",1045162);
    compare<false>(z,lower,four,"five preceding edges 17",1045162);
    compare<false>(z,lower,deep,"deep 17",1045162);
    compare<false>(z,lower,stop,"relaxed endpoints 17",1046292);
    for (int v=0; v<n; ++v) if (!witnessed[v]) z[v]=0;
    auto projected=solver.apply<false>(17,z);
    compare<false>(z,projected,all,"witnessed endpoints 17",1034790);
    // Fit directly on D, with zero terminal value on every other row.
    for (int v=0; v<n; ++v) z[v]=witnessed[v] ? unit : 0;
    for (int k=1; k<=3; ++k) {
        z=solver.apply<false>(17,z);
        for (int v=0; v<n; ++v) if (!witnessed[v]) z[v]=0;
        std::cout << "projected pass " << k << std::endl;
    }
    auto refit=solver.apply<false>(17,z);
    compare<false>(z,refit,all,"refitted endpoints 17",1049296);
    std::cout << "PASS" << std::endl;
}
