// Count structural zeros on two second-shell sites and nine third-shell sites.
#include "../work/disconnect.hpp"
void inspect(M fixed,int kind){
 const int n=9;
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
int main(){
 int u[]={3,3,3,3,3,8,8,8,8};
 int v[]={58,21,8,45,24,53,16,35,11};
 for(int i=0;i<9;i++)inspect(bit(u[i])|bit(v[i]),i+4);
}
