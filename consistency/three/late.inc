#include <functional>
void Data::late(){
        struct T{int u,p; U b;};
        auto stepnode=[&](T x,int a){
            assert(x.b&E[x.p][a].start);
            int v=tr[x.u][a];assert(v>=0);
            U y=E[x.p][a].carry(x.b);
            return T{v,a,y|enter[v]};
        };
        T z{1,0,(nextknown&~(site({-1,0,0})|site({-2,0,0})))|enter[1]};
        for(int i=0;i<6;i++){if(!(z.b&E[z.p][0].start))return;z=stepnode(z,0);}
        struct D{string seq;int k;};
        auto detect=[&](T v,string prefix){
            map<Point,D> seen;
            function<bool(T,Frame,Point,string)> dfs=[&](T x,Frame fr,Point X,string s){
                for(int a=0;a<5;a++){
                    Point y=plus_pt(X,step(fr,direction(a)));string r=s+char('0'+a);
                    if(int(r.size())!=norm(y))continue;
                    bool present=x.b&E[x.p][a].start;
                    if(r.size()==4){
                        if(tr[x.u][a]<0)continue;
                        if(seen.count(y)&&seen[y].k!=present){
                            cout<<"mode "<<mode<<" anchor "<<prefix<<" target "<<y[0]<<" "<<y[1]<<" "<<y[2]<<" routes "<<seen[y].seq<<" "<<seen[y].k<<" and "<<r<<" "<<present<<" both legal"<<endl;
                            return true;
                        }
                        seen[y]={r,present};
                    }else if(present && dfs(stepnode(x,a),turn(fr,x.p,a),y,r))return true;
                }
                return false;
            };
            return dfs(v,standard,Point{},string());
        };
        function<bool(T,string,int)> scan=[&](T v,string s,int d){
            if(!d)return detect(v,s);
            for(int a=0;a<5;a++)if(v.b&E[v.p][a].start)
              if(scan(stepnode(v,a),s+char('0'+a),d-1))return true;
            return false;
        };
        bool found=false;
        for(int k=0;k<=7&&!found;k++)found=scan(z,"000000",k);
}
