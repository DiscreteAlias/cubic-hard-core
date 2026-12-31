// Compare the outgoing heights where a change of event type occurs.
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
constexpr int B=1<<24;

V read_height(ifstream& f){
    V v;
    assert(f.read((char*)v.data(),64));
    for(int x:v)assert(x>=B/10000 && x<=12*B);
    return v;
}
I height(const V& v,int j){
    I y=v[0];
    for(int k=1;k<16;k++)y=min(y,I(v[k])+k*j*(B/128));
    return y;
}
int main(int argc,char** argv){
    static_assert(sizeof(V)==64);
    assert(argc==5);
    ifstream iso(argv[1],ios::binary),pair_price(argv[2],ios::binary),
             start(argv[3],ios::binary),joint(argv[4],ios::binary);
    I gb=0,ig=0,bg=0;
    for(int r=0;r<359225;r++){
        V x=read_height(iso),p[3],a[3],b[3];
        for(int f=0;f<3;f++){
            p[f]=read_height(pair_price);
            a[f]=read_height(start);
            b[f]=read_height(joint);
        }
        for(int j=4;j<=89;j++){
            // After a marked pair the true flags are both two.
            I y=height(a[2],j),z=height(b[2],j),d=801*height(p[2],j-1);
            gb=max(gb,((200*y+601*z)*1000000+d-1)/d);
            // After a nonfull step the flags are all zero.
            I u=height(p[0],j),v=height(x,j-1);
            ig=max(ig,(u*1000000+v-1)/v);
            I w=height(a[0],j-1),t=height(b[0],j-1);
            Wide e=Wide(801)*w*t;
            bg=max(bg,I((Wide(u)*(200*t+601*w)*1000000+e-1)/e));
        }
    }
    for(auto f:{&iso,&pair_price,&start,&joint})assert(f->peek()==EOF);
    cout<<"upper ratios in millionths B2/h2, h0/I0, h0/B0 "<<gb<<" "<<ig<<" "<<bg<<endl;
}
