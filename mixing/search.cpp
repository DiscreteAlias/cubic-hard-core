// Numerical candidate generator. Every accepted result is rechecked in verify.cpp.
#include "band.hpp"

int main(int argc, char** argv) {
    if (argc != 6) {
        cerr << "usage: search graph low high iterations output-or-dash\n";
        return 2;
    }
    lambda_low = stoi(argv[2]) / 1e8;
    lambda = stoi(argv[3]) / 1e8;
    load(argv[1]);
    setup();
    auto x = search_weights(stoi(argv[4]));

    ofstream saved;
    if (string(argv[5]) != "-") saved.open(argv[5], ios::binary);
    ostream& out = string(argv[5]) == "-" ? cout : saved;
    for (const auto& v : x) {
        array<int32_t, K> a;
        for (int k = 0; k < K; ++k) {
            if (!(abs(v[k]) < 4)) throw runtime_error("candidate out of range");
            a[k] = lround(double(v[k])*100000000.0);
        }
        out.write(reinterpret_cast<const char*>(a.data()), sizeof(a));
    }
    out.flush();
    if (!out) throw runtime_error("write failed");
}
