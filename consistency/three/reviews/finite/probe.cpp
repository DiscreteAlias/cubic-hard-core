// check.py supplies the public walk definitions and the original coord.inc.
#include <fstream>
#include "fast.inc"
struct State { U bits; int u; };
struct Data {
    vector<Row> G;
    vector<State> states;
    vector<unsigned char> last;
};
#include "finite_gap.inc"

int main() {
    setup();
    for (const auto& row : E) for (const auto& e : row) {
        cout << e.start << ' ' << e.deleted;
        for (int j=0;j<63;j++) cout << ' ' << e.carry(ONE<<j);
        cout << '\n';
    }
    {
        Stop stop;
        // Force all nonempty subproblems into the same slot.
        vector<Stop::Cell>(1).swap(stop.cache);
        U bits;
        int p;
        while (cin >> p >> bits) {
            auto v=stop.get(p,bits);
            cout << v.l << ' ' << v.u << '\n';
        }
    }
    // A synthetic arithmetic control. Two copies of one quotient row
    // have different stops. The last row is terminal and has L > U.
    const U star=ONE | (shell[1] & ~site({-1,0,0}));
    Data x;
    x.last={0,1,2,3};
    x.states={{star,0},{star,1},{star|site({2,0,0}),2},{ONE,3}};
    x.G={{1,3,1,2,2},{1,1,2,1,2},{2,1,1,2,1},{-1,-1,-1,-1,-1}};
    ends_test.compress(x);
    assert(x.G.size()==3);
    vector<Cert> c={{13*scale/100,18*scale/100},
                    {17*scale/100,28*scale/100},
                    {51*scale/100,49*scale/100}};
    rigorous_test(x.G,c);
    auto dump=[](){
        for(int i=0;i<3;i++)
            cout<<"bounds "<<i<<' '<<ends_test.high[i]<<' '<<ends_test.low[i]<<'\n';
    };
    dump();
    ends_test.test(x.G,c);
    dump();
}
