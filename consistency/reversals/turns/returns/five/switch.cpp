// Compare heights after either event, with both flags reset.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
using namespace std;
using I=int64_t;
using Wide=__int128_t;
using V=array<int,16>;
constexpr int N=359225,B=1<<24;

V read_fresh(ifstream& f,int flags){
    V v,skip;
    assert(f.read((char*)v.data(),64));
    for(int x:v)assert(x>=B/10000 && x<=12*B);
    for(int j=1;j<flags;j++)assert(f.read((char*)skip.data(),64));
    return v;
}

// At t=j/128, return B times the lower envelope.
I height(const V& v,int j){
    I y=v[0];
    for(int k=1;k<16;k++)y=min(y,I(v[k])+k*j*(B/128));
    return y;
}

int main(int argc,char**argv){
    static_assert(sizeof(V)==64);
    assert(argc==4);
    ifstream iso(argv[1],ios::binary),start(argv[2],ios::binary),joint(argv[3],ios::binary);
    I fwd=0,rev=0;
    for(int r=0;r<N;r++){
        auto x=read_fresh(iso,1),y=read_fresh(start,3),z=read_fresh(joint,3);
        I a=height(x,3),b=height(y,3),c=height(z,3);
        for(int j=4;j<=89;j++){
            I A=height(x,j),C=height(z,j),D=height(y,j);
            // Weighted arithmetic means for the ratio and its reciprocal.
            I den=801*a;
            fwd=max(fwd,((200*D+601*C)*1000000+den-1)/den);
            Wide d=Wide(801)*b*c;
            rev=max(rev,I((Wide(A)*(200*c+601*b)*1000000+d-1)/d));
            a=A;b=D;c=C;
        }
    }
    for(auto f:{&iso,&start,&joint})assert(f->peek()==EOF);
    cout<<N<<" rows, fresh B/I and I/B upper bounds in millionths "<<fwd<<" "<<rev<<endl;
}
