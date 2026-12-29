// Count closed query components with all but at most one nonroot site in shell 3.
// Select any path that would remain to an open shell-4 site if no new pins
// appeared. Partition successful completions by the first action killing that path.
#include "geometry.hpp"
using Pair=array<I,2>;
struct Cutter{
 int q,g;M cyc[63]{},heads=0;
 I calls=0;
 Cutter(int t,int h):q(t),g(h){
   M y=A.shell[3];
   while(y){M c=A.cycle(lo(y),g);y^=c;heads|=least(c);for(M z=c;z;z&=z-1)cyc[lo(z)]=c;}
 }
 I poly(M empty,M occ,int k){
   if(!k)return 1;
   I a[12]={1};
   for(M opt=(empty|occ)&heads;opt;opt&=opt-1){
     M c=cyc[lo(opt)]; int cost=popcount(c);
     int w=bool(c&empty)+bool(c&occ);
     for(int j=k;j>=cost;j--)a[j]+=a[j-cost]*w;
   }
   return a[k];
 }
 // vacancies already fixed in off, occupations in on. New pins may be
 // chosen only in shell 3. The query cannot be chosen or blocked.
 I solve(M off,M on,M empty,M occ,int k){
   calls++;
   M ok=live&~(off|on|A.walk(on));
   M front=bit(q),unseen=ok^front;
   M layer[63];int depth=0;
   assert(front&ok);
   while(front){
     layer[depth]=front;
     for(M r=front&A.shell[3];r;r&=r-1){
       int i=lo(r);
       for(M gate:A.gates[i])if(!(gate&on)){
         if(!k)return 0;
         // One shortest path to this exterior gate.
         M u=bit(i),path=u;
         for(int j=depth-1;j>=0;j--){u=least(layer[j]&A.adj[lo(u)]);path|=u;}
         assert(path&bit(q));
         M mayOcc=(gate|path|A.walk(path))&occ;
         M mayVac=path&empty;
         I val=0;
         for(M v=mayOcc;v;){
           M c=cyc[lo(v)];v&=~c;occ&=~c;int w=popcount(c);
           if(w<=k)val+=solve(off,on|c,empty&~c,occ,k-w);
         }
         for(M v=mayVac;v;){
           M c=cyc[lo(v)];v&=~c;empty&=~c;int w=popcount(c);
           if(w<=k)val+=solve(off|c,on,empty,occ&~c,k-w);
         }
         return val;
       }
     }
     front=A.walk(front)&unseen;unseen^=front;depth++;
   }
   return poly(empty,occ,k);
 }
};
struct Rows{
 I support=0,all=0,kept=0,zero=0,retained_zero=0;
 Rows& combine(Rows a,int mul=1,int div=1){
   auto add=[&](I&x,I y){assert((y*mul)%div==0);x+=y*mul/div;};
   add(support,a.support);add(all,a.all);add(kept,a.kept);add(zero,a.zero);add(retained_zero,a.retained_zero);return *this;
 }
 void print(){cout<<" supports "<<support<<" all "<<all<<" kept "<<kept<<" separated "<<zero<<" retained_separated "<<retained_zero;}
};
void inspect(int x,int kind){
 M fixed=x<0?0:bit(x);
 int n=x<0?11:10;
 M allowed=fixed|A.shell[3]|root;
 // Choose one query per orbit of the subgroup fixing the unique interior site.
 Rows cls[4]{},lab[4]{},ct{},lt{};
 I calls=0;
 while(allowed){
   int q=lo(allowed);M ask=bit(q);
   vector<int> group;
   for(int g=0;g<48;g++)if(!(fixed&~A.fixed[g])){
      allowed&=~A.s[g][q];if(ask&A.fixed[g])group.push_back(g);
   }
   for(int r=0;r<4;r++)if((q==62)==(r==3)){
     Rows avg{};
     for(int h:group){
       Cutter c(q,h);
       Rows z;
       M shell=A.shell[3]&~ask;
       int k=n-bool(A.shell[3]&ask);
       if(r==3)z.support=c.poly(shell,0,k);
       M a=fixed&~ask;
       for(M status:{M(0),M(1)}){
          if(status&&!a)continue;
          M on=(status?a:0)|(r==1?root:0),off=(status?0:a)|(r==0?root:0);
          M ban=A.walk(on);
          if((on|ask)&ban)continue;
          M occ=shell&~(ban|A.adj[q]);
          z.all+=c.poly(shell,occ,k);
          I count=c.solve(off,on,shell,occ,k);
          z.zero+=count;
          // A fixed occupation must meet no fixed vacancy in a retained row.
          if(off&ban&full)continue;
          M empty=shell&~ban,open=occ&~A.walk(off&full);
          z.kept+=c.poly(empty,open,k);
          z.retained_zero+=(empty==shell&&open==occ)?count:c.solve(off,on,empty,open,k);
       }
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
 if(!kind){assert(ct.all==898548754840&&lt.all==43127070801920&&ct.zero*48==63929985504&&lt.zero==63915145364);}
 if(kind==1){assert(ct.kept==1391875063736&&lt.kept==66802952527872);}
}
int main(){
  inspect(-1,0);
  inspect(A.idx.at({-1,0,0}),1);inspect(A.idx.at({-2,0,0}),2);inspect(A.idx.at({-1,-1,0}),3);
}
