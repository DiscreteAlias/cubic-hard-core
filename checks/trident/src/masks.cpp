#include "space.hpp"
using namespace one;
int main(int argc,char **argv){
 assert(argc==2);
 int k=atoi(argv[1]);
 Space all(k,false),z(k,k<10||k>=16);
 cout<<"domain "<<k<<" anchors "<<all.anchor<<" "<<all.other<<" "<<all.third<<" group "<<all.ng<<" compatible "<<popcount(z.L)<<" support_orbits "<<all.sizes[8]<<" moments "<<(k>=10&&k<=15?0:z.order[9])<<endl;
 for(int i=0;i<=8;i++)cout<<"size "<<i<<" joint "<<(k>=10&&k<=15?0:z.sizes[i])<<" unrestricted "<<all.sizes[i]<<endl;
 if(k<10||k>=16){
    auto m=z.masks();
    if(getenv("OUTPUT_FD")){
       FILE *f=fdopen(atoi(getenv("OUTPUT_FD")),"wb");assert(f&&fwrite(m.data(),8,m.size(),f)==m.size()&&!fclose(f));
    }
 }
 cout<<"PASS prefix census "<<k<<endl;
}
