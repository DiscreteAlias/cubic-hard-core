// Count structural zeros on two first-shell sites, one second-shell site and eight third-shell sites.
#include "../work/disconnect.hpp"
void inspect(M fixed,int kind){
 const int n=8;
 M allowed=fixed|A.shell[3]|root;
 Rows cls[4]{},lab[4]{},ct{},lt{};
 I calls=0;
 while(allowed){
   int q=lo(allowed);M ask=bit(q);
   vector<int> group;
   for(int g=0;g<48;g++)if(A.image(fixed,g)==fixed){
      allowed&=~A.s[g][q];if(ask&A.fixed[g])group.push_back(g);
   }
   assert(48%group.size()==0);
   for(int r=0;r<4;r++)if((q==62)==(r==3)){
     Rows avg{};
     for(int h:group){
       Cutter c(q,h);
       Rows z;
       M shell=A.shell[3]&~ask;
       int k=n-bool(A.shell[3]&ask);
       if(r==3)z.support=c.poly(shell,0,k);
       M a=fixed&~ask;
       M b=a;
       do{
          M occ1=b;
          b=b?(b-1)&a:a;
          if(A.image(occ1,h)!=occ1)continue;
          M on=occ1|(r==1?root:0),off=(a^occ1)|(r==0?root:0);
          M ban=A.walk(on);
          if((on|ask)&ban)continue;
          M occ=shell&~(ban|A.adj[q]);

          z.all+=c.poly(shell,occ,k);
          I count=c.solve(off,on,shell,occ,k);
          z.zero+=count;

          if(off&ban&full)continue;
          M empty=shell&~ban,open=occ&~A.walk(off&full);
          z.kept+=c.poly(empty,open,k);
          z.retained_zero+=(empty==shell&&open==occ)?count:c.solve(off,on,empty,open,k);
       }while(b!=a);
       calls+=c.calls;avg.combine(z);if(!h)lab[r].combine(z,48,(int)group.size());
     }
     cls[r].combine(avg,1,(int)group.size());
   }
 }
 for(int k=0;k<4;k++){
   cout<<"type "<<kind<<" status "<<k<<" classes";cls[k].print();cout<<endl;
   cout<<"type "<<kind<<" status "<<k<<" labels";lab[k].print();cout<<endl;
   ct.combine(cls[k]);lt.combine(lab[k]);
 }
 cout<<"type "<<kind<<" all classes";ct.print();cout<<endl;
 cout<<"type "<<kind<<" all labels";lt.print();cout<<endl;
 cout<<"type "<<kind<<" recursion nodes "<<calls<<endl;
}
M pattern(int k){
    static const int ids[][2]={{25,8},{49,8},{25,16},{25,11},{49,3},{25,3},{49,21},{25,29},{25,40},{49,24},{25,53},{25,35}};
    assert(10<=k&&k<=21);
    return bit(12)|bit(ids[k-10][0])|bit(ids[k-10][1]);
}
int main(){for(int k=10;k<=21;k++)inspect(pattern(k),k);}
