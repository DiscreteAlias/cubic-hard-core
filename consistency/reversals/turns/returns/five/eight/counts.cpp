// Integer independent-set counts on at most 127 vertices.
// Build with g++ -std=c++17 -O3 -fPIC -shared counts.cpp -o counts.so
#include <cassert>
#include <cstdint>

using Word = uint64_t;
using Mask = __uint128_t;
struct Entry { Mask mask, count; };
static Entry table[1 << 20];
static Mask adj[128];

static Mask count(Mask m) {
    if (!m) return 1;
    // Cache collisions only evict a previously computed value.
    Word hash = Word(m)*0x8750adc180e38395ULL + Word(m >> 64)*0xedf7086c6266791fULL;
    hash ^= hash >> 24;
    auto &e = table[(hash * 0x9e3779b97f4a7c15ULL) >> 44];
    if (e.mask == m) return e.count;
    int i = Word(m) ? __builtin_ctzll(Word(m)) : 64 + __builtin_ctzll(Word(m >> 64));
    Mask rest = m & (m-1);
    Mask value = count(rest) + count(rest & ~adj[i]);
    e = {m, value};
    return value;
}

extern "C" void setup(int n, const Word* words) {
    assert(n <= 127);
    for (int i=0; i<n; ++i)
        adj[i] = words[2*i] | (Mask(words[2*i+1]) << 64);
    for (auto &e: table) e = {};
}

extern "C" void independent(Word lo, Word hi, Word* out) {
    assert((hi >> 63) == 0);
    Mask result = count(lo | (Mask(hi) << 64));
    out[0] = Word(result);
    out[1] = Word(result >> 64);
}
