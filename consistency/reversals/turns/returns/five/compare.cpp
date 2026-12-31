// Two sided comparison with the first pressure height for every flag.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
using namespace std;
using I=int64_t;
constexpr int B=1<<24;
// Numerator is one line between successive changes of its minimizing
// slope. The denominator is the minimum of positive lines. Work in u = B*t.
I compare(const int* a,const int* b){
    I bound=1000000,n=B,d=33;
    int previous=16;
    for(;;){
        int i=0;
        I x=a[0]*d,y=b[0]*d;
        for(int k=1;k<16;k++){
            I value=a[k]*d+k*n;
            if(value<x){x=value;i=k;}
            y=min(y,b[k]*d+k*n);
        }
        assert(i<previous && y>0);
        bound=max(bound,(x*1000000+y-1)/y);
        if(!i)return bound;
        previous=i;
        n=a[0]-a[i];d=i;
        for(int k=1;k<i;k++)if((a[k]-a[i])*d<n*(i-k)){
            n=a[k]-a[i];d=i-k;
        }
        assert(n>0);
    }
}
int main(int argc,char**argv){
    assert(argc==3 && sizeof(int)==4);
    ifstream old(argv[1],ios::binary),now(argv[2],ios::binary);
    I forward=1000000,reverse=1000000;
    for(int row=0;row<359225;row++)for(int f=0;f<3;f++){
        int a[16],b[16];
        assert(old.read((char*)a,64) && now.read((char*)b,64));
        for(int k=0;k<16;k++){
            assert(a[k]>=B/10000 && a[k]<=12*B);
            assert(b[k]>=B/10000 && b[k]<=12*B);
        }
        forward=max(forward,compare(b,a));
        reverse=max(reverse,compare(a,b));
    }
    assert(old.peek()==EOF && now.peek()==EOF);
    cout<<"new/old and old/new upper bounds in millionths "<<forward<<" "<<reverse<<endl;
    cout<<"spread upper bound in millionths "<<(forward*reverse+999999)/1000000<<endl;
}
