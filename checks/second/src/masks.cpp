#include "space.hpp"
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
using namespace one;
int main(int argc,char**argv){
 assert(argc==2);int k=atoi(argv[1]);Space a(k),b(k,false);
 cout<<"domain "<<k<<" anchor "<<a.anchor<<" group "<<a.ng<<" compatible "<<popcount(a.L)<<" support_orbits "<<b.sizes[9]<<" moments "<<a.order[10]<<endl;
 string file=name(k)+".masks";
 int fd=open(file.c_str(),O_RDWR|O_CREAT|O_EXCL,0600);assert(fd>=0);
 auto len=a.order[10]*8;
 assert(!ftruncate(fd,len));
 auto *out=(Word*)mmap(nullptr,len,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0);
 assert(out!=MAP_FAILED);unsigned int got[11]{};
 a.each(9,[&](int t,Word w){
    assert(got[t]<a.sizes[t]);out[a.order[t]+got[t]++]=w;
 });
 for(int j=0;j<=9;j++){cout<<"size "<<j<<" joint "<<got[j]<<" unrestricted "<<b.sizes[j]<<endl;assert(got[j]==a.sizes[j]);}
 assert(munmap(out,len)==0);assert(close(fd)==0);
 cout<<"PASS prefix census "<<k<<endl;
}
