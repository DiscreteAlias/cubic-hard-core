// The signed frame is encoded by the new positive axes, each in old coordinates.
// A signed integer r in -3,...,-1,1,...,3 denotes +/- one coordinate axis.
#pragma once
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
namespace pressure {
using namespace std;
constexpr int N=359225;
struct Node {
    int incoming,mask=0;
    array<int,5> dest{{-1,-1,-1,-1,-1}};
};
inline vector<Node> read_table(const char* path) {
    ifstream in(path);
    int n;
    assert(in>>n && n==N);
    vector<Node> g(n);
    vector<vector<int>> next(n);
    for(int i=0;i<n;++i) {
        int degree;
        assert(in>>g[i].incoming>>degree);
        assert(g[i].incoming>=0 && g[i].incoming<=4 && degree>=0 && degree<=5);
        next[i].resize(degree);
        for(int& q:next[i])assert(in>>q && q>=0 && q<n);
    }
    string tail;
    assert(!(in>>tail) && in.eof() && g[0].incoming==0);
    for(int i=0;i<n;++i)for(int q:next[i]){
        int j=g[q].incoming;
        assert(g[i].dest[j]==-1);
        g[i].dest[j]=q;
        g[i].mask|=1<<j;
    }
    return g;
}
constexpr int axis[5]={1,2,-2,3,-3};
using Frame=array<int,3>;
constexpr int orientation=32262998;
inline Frame axes(int i, int j) {
    if(!j)return {1,2,3};
    int last=5-abs(axis[j]);
    if(orientation & (1<<(5*i+j)))last=-last;
    return {axis[j],1,last};
}
inline int reorient(Frame f,int a) {
    return (a<0?-1:1)*f[abs(a)-1];
}
}
