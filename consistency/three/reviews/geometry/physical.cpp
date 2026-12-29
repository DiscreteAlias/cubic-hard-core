// Local reconstruction from the public *unlabelled* graph.
// The first digit in a word is the seed symbol, not a step.
#ifdef NDEBUG
#error Build with assertions.
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
using namespace std;

using Point = array<int,3>;
Point operator+(Point p, Point q){
    for(int i=0;i<3;++i)p[i]+=q[i];
    return p;
}
Point operator-(Point p){return {-p[0],-p[1],-p[2]};}
int dist(Point p, Point q={}){
    int d=0;
    for(int i=0;i<3;++i)d+=abs(p[i]-q[i]);
    return d;
}
ostream& operator<<(ostream& out, Point p){
    return out<<"("<<p[0]<<","<<p[1]<<","<<p[2]<<")";
}
constexpr Point X{1,0,0},Y{0,1,0},Z{0,0,1};
constexpr int order[5][5]={
    {0,4,2,3,1},{0,2,4,3,1},{2,0,4,3,1},{0,3,2,4,1},{0,3,4,2,1}};
struct Deleted {
    array<Point,6> sites{};
    int size=0;
    void add(Point p){assert(size<6);sites[size++]=p;}
    bool contains(Point p)const{
        for(int i=0;i<size;++i)if(sites[i]==p)return true;
        return false;
    }
};
struct Node {
    Point p,x,y,z;
    int s;
    Deleted removed;  // deletions made on the incoming step
    Point next(int a)const{
        return p+array<Point,5>{x,y,-y,z,-z}[a];
    }
    Node child(int a)const{
        Point q=next(a), r=a<3?z:y;
        if(32262998&(1<<(5*s+a)))r=-r;
        Node c{q,q+(-p),a?x:y,a?r:z,a,{}};
        c.removed.add(p);
        c.removed.add(p+(-x));
        for(int b:order[s]){
            if(b==a)break;
            c.removed.add(next(b));
        }
        return c;
    }
};
using Path=vector<Node>;
Path start(int s){
    Node n{{},X,Y,Z,s,{}};
    if(s==1)for(Point p:{-X, -X+(-X), -X+Y, -X+(-Y), -X+Z, -X+(-Z)})
        n.removed.add(p);
    return {n};
}
// At step t, a deletion from step i is tested for t-i <= 12.
// A step with symbol 1 has an additional test at t-i = 14,
// but only if it is the first hit of its initial deleted set.
bool legal(const Path& h, Point q){
    int t=int(h.size());
    for(int i=t-1;i>=max(1,t-12);--i)
        if(h[i].removed.contains(q))return false;
    if(t>=14 && h[t-14].s==1 && h[t-14].removed.contains(q)){
        for(int i=t-13;i<t;++i)
            if(h[t-14].removed.contains(h[i].p))return true;
        return false;
    }
    return true;
}
Path read_word(const string& w){
    Path h=start(w[0]-'0');
    for(size_t i=1;i<w.size();++i){
        Node c=h.back().child(w[i]-'0');
        assert(legal(h,c.p));
        h.push_back(c);
    }
    return h;
}

// A raw state is a proper prefix of a forbidden word. Decide this by
// continuing directly toward the initial deleted set, without a trie.
bool can_finish(Path& h, int first, int last){
    int t=int(h.size());
    if(t>last)return false;
    auto initial=h[first].removed;
    for(int a=0;a<5;++a){
        Node c=h.back().child(a);
        bool later=false;
        for(int i=first+1;i<t;++i)later|=h[i].removed.contains(c.p);
        if(later)continue;
        if(initial.contains(c.p)){
            if(first==1 || t==last)return true;
            continue;
        }
        bool near=false;
        for(int i=0;i<initial.size;++i)
            near|=dist(c.p,initial.sites[i])<=last-t;
        if(!near)continue;
        h.push_back(c);
        bool yes=can_finish(h,first,last);
        h.pop_back();
        if(yes)return true;
    }
    return false;
}
string history(const string& w){
    for(size_t i=w.size()-min(w.size(),size_t(14));i+1<w.size();++i){
        string suffix=w.substr(i);
        Path h=read_word(suffix);
        if(can_finish(h,1,13))return suffix;
        if(h.front().s==1){
            bool first=true;
            for(size_t j=1;j<h.size();++j)
                first &= !h[0].removed.contains(h[j].p);
            if(first && can_finish(h,0,14))return suffix;
        }
    }
    return w.substr(w.size()-1);
}

struct Row {int n; int child[5];};
vector<Row> graph;
void read_graph(const char* filename){
    ifstream f(filename);
    int n;
    assert(f>>n && n==4749044);
    graph.resize(n);
    for(auto& r:graph){
        assert(f>>r.n && r.n>=0 && r.n<=5);
        for(int i=0;i<r.n;++i)
            assert(f>>r.child[i] && r.child[i]>=0 && r.child[i]<n);
    }
    f>>ws; assert(f.eof());
    assert(graph[0].n==5);
    for(int i=0;i<5;++i)assert(graph[0].child[i]==i+1);
}

using Count=long long;
Count count_paths(Path& h, int d){
    if(!d)return 1;
    Count s=0;
    for(int a=0;a<5;++a){
        Point p=h.back().next(a);
        if(!legal(h,p))continue;
        if(d==1){++s; continue;}
        h.push_back(h.back().child(a));
        s+=count_paths(h,d-1);
        h.pop_back();
    }
    return s;
}
Count count_paths(int q, int d){
    if(!d)return 1;
    auto& r=graph[q];
    Count s=0;
    for(int i=0;i<r.n;++i)s+=count_paths(r.child[i],d-1);
    return s;
}

// The output graph gives a multiset of child classes. For a symbol to
// lead to one such class, the continuation counts at every depth must
// agree. Fail if the finite tests leave any assignment ambiguous.
map<string,int> classes;
int largest_depth=0;
int index_of(const string& w){
    if(w.size()==1)return w[0]-'0'+1;
    auto it=classes.find(w);
    if(it!=classes.end())return it->second;
    string prefix=w.substr(0,w.size()-1);
    const Row& row=graph[index_of(prefix)];
    Path h=read_word(prefix);
    int n=row.n;
    vector<int> actions;
    for(int a=0;a<5;++a)if(legal(h,h.back().next(a)))actions.push_back(a);
    assert(int(actions.size())==n);
    array<array<bool,5>,5> match{};
    for(auto& m:match)m.fill(true);
    for(int d=0;d<=12;++d){
        largest_depth=max(d,largest_depth);
        vector<Count> qcounts(n),pcounts(n);
        for(int i=0;i<n;++i){
            qcounts[i]=count_paths(row.child[i],d);
            h.push_back(h.back().child(actions[i]));
            pcounts[i]=count_paths(h,d);
            h.pop_back();
        }
        bool unique=true;
        vector<int> ids(n,-1);
        for(int i=0;i<n;++i){
            for(int j=0;j<n;++j){
                match[i][j]&=pcounts[i]==qcounts[j];
                if(match[i][j]){
                    if(ids[i]!=-1 && ids[i]!=row.child[j])unique=false;
                    ids[i]=row.child[j];
                }
            }
            if(ids[i]<0)cerr<<"bad match "<<prefix<<" "<<actions[i]<<" depth "<<d<<endl;
            assert(ids[i]>=0);
        }
        if(unique){
            multiset<int> got(ids.begin(),ids.end()), expected(row.child,row.child+n);
            assert(got==expected);
            for(int i=0;i<n;++i)
                classes[prefix+char('0'+actions[i])]=ids[i];
            return classes.at(w);
        }
    }
    throw runtime_error("ambiguous assignment at "+prefix);
}

struct Ref{double r,v;};
vector<Ref> est;
double rho;
void propose(){
    est.assign(graph.size(),{.3,1});
    vector<Ref> out(est.size());
    for(int n=0;n<62;++n){
        rho=0;
        for(size_t i=0;i<graph.size();++i){
            auto& row=graph[i];
            double f=1,m=0;
            for(int j=0;j<row.n;++j){
                auto u=est[row.child[j]];
                f*=1+u.r;
                m+=u.v;
            }
            out[i]={.44*est[i].r+.56/f,m/(1+f)};
            rho=max(rho,out[i].v);
        }
        for(auto& x:out)x.v/=rho;
        est.swap(out);
    }
    cout<<setprecision(14)<<"rho "<<rho<<" seed "<<est[1].r<<" "<<est[1].v<<endl;
}
double price(const string& w, bool shortest=true){
    string h=shortest?history(w):w;
    double a=1.163;
    for(size_t n=1;n<h.size();++n){
        Ref r=est[index_of(h.substr(0,n))];
        a=1.163+.600*(rho*(r.v/r.r-a)-1.163);
    }
    assert(index_of(h)==index_of(w));
    Ref r=est[index_of(h)];
    return 1.550+.500*(a-1.163)+.300*(r.v/r.r-2.326);
}

// Re-evaluate the full local trial for one site, grouping by target before
// recursion. Illegal *last* moves veto all routes. A distance-three target
// can only be reached by geodesics, so other branches remain unchanged.
struct Trial{
    Ref old,now;
    int valid=0,illegal=0;
};
Trial omit(Path& h, string w, Point site, int d){
    Ref r=est[index_of(w)];
    if(!d)return {r,{0,0},1,0};
    Trial result{r,r};
    double q=1, dv=0;
    for(int a=0;a<5;++a){
        Point p=h.back().next(a);
        if(dist(p,site)!=d-1)continue;
        if(!legal(h,p)){
            if(d==1)++result.illegal;
            continue;
        }
        h.push_back(h.back().child(a));
        Trial c=omit(h,w+char('0'+a),site,d-1);
        h.pop_back();
        result.valid+=c.valid;
        result.illegal+=c.illegal;
        q*=(1+c.old.r)/(1+c.now.r);
        dv+=c.now.v-c.old.v;
    }
    if(!result.valid)return result;
    result.now.r=q*r.r;
    result.now.v=(q*(1+r.r)*r.v+result.now.r*dv/rho)/(1+result.now.r);
    return result;
}

using Mask=set<Point>;
struct Choice{
    int valid,illegal;
    double dv,dt,b;
    double score(int policy)const{return dv-(policy?b:1.540)*dt;}
    bool keep(int policy)const{return valid && !illegal && score(policy)<=0;}
};
map<string,map<Point,Choice>> choices;
double smallest=1;
int trials=0;
const Choice& choose(const string& w, Point site){
    auto& m=choices[w];
    auto i=m.find(site);
    if(i==m.end()){
        Path h=read_word(w);
        Trial t=omit(h,w,site,3);
        Choice c{t.valid,t.illegal,t.now.v-t.old.v,
            log1p(t.now.r)-log1p(t.old.r),price(w)};
        if(c.valid && !c.illegal){
            ++trials;
            for(int p:{0,1})smallest=min(smallest,abs(c.score(p)));
        }
        i=m.emplace(site,c).first;
    }
    return i->second;
}

// Build masks in fixed absolute coordinates. The virtual initial mask
// occupies B3(-X) except for -X and -2X.
map<string,Mask> masks[2];
const Mask& mask(const string& w,int policy){
    auto& cache=masks[policy];
    auto it=cache.find(w);
    if(it!=cache.end())return it->second;
    Path h=read_word(w);
    auto& c=h.back();
    Point prev=c.p+(-c.x);
    const Mask* parent=nullptr;
    if(w.size()>1){
        parent=&mask(w.substr(0,w.size()-1),policy);
        assert(parent->count(c.p));
    }
    int entering=0,carry=0;
    Mask out;
    for(int i=-3;i<=3;++i)for(int j=-3;j<=3;++j)for(int k=-3;k<=3;++k){
        Point q=c.p+Point{i,j,k};
        if(dist(q,c.p)>3)continue;
        if(dist(q,prev)>3){
            ++entering;
            if(choose(w,q).keep(policy))out.insert(q);
        }else{
            ++carry;
            if(parent ? parent->count(q) && !c.removed.contains(q)
                      : q!=-X && q!=-X+(-X))out.insert(q);
        }
    }
    assert(entering==25 && carry==38 && out.count(c.p) && !out.count(prev));
    for(int a=0;a<5;++a)
        if(out.count(c.next(a)))assert(legal(h,c.next(a)));
    return cache.emplace(w,out).first->second;
}

struct Route {string suffix; bool present; Point penultimate;};
using Routes=map<Point,vector<Route>>;
void scan(int policy,const string& anchor,string w,Routes& routes){
    Path h=read_word(w);
    const Mask& present=mask(w,policy);
    int d=int(w.size()-anchor.size())+1;
    for(int a=0;a<5;++a){
        Point q=h.back().next(a);
        if(dist(q,h[anchor.size()-1].p)!=d || !legal(h,q))continue;
        // Deliberately apply *all* earlier deletions, even those outside
        // the finite memory. The virtual seed also lacks -X and -2X.
        if(q==-X || q==-X+(-X))continue;
        bool gone=false;
        for(auto& n:h)gone|=n.removed.contains(q);
        if(gone)continue;
        string u=w+char('0'+a);
        if(d<4){
            if(present.count(q))scan(policy,anchor,u,routes);
        }else{
            auto c=choose(u.substr(0,anchor.size()+1),q);
            assert(c.keep(policy)==bool(present.count(q)));
            routes[q].push_back({u.substr(anchor.size()),c.keep(policy),h.back().p});
        }
    }
}
void check(const Routes& routes,int policy,string anchor,Point target,
           Point penultimate,string yes,string no){
    const auto& group=routes.at(target);
    for(auto s:{yes,no}){
        assert(any_of(group.begin(),group.end(),[&](const Route& r){
            return r.suffix==s && r.present==(s==yes) && r.penultimate==penultimate;
        }));
        string w=anchor+s[0];
        auto c=choose(w,target);
        assert(c.valid);
        cout<<"policy "<<"AB"[policy]<<" prefix "<<anchor.substr(1)<<" suffix "<<s
            <<" via "<<penultimate<<" to "<<target<<" history "<<history(w)
            <<" legal trials "<<c.valid<<" vetoes "<<c.illegal;
        if(!c.illegal)cout<<" price "<<(policy?c.b:1.540)<<" score "<<c.score(policy);
        cout<<" retained "<<c.keep(policy)<<endl;
    }
}
int investigate(int p,const string& anchor){
    Routes routes;
    scan(p,anchor,anchor,routes);
    int conflicts=0,num=0;
    for(auto& [target,rs]:routes){
        int chosen=count_if(rs.begin(),rs.end(),[](const Route& r){return r.present;});
        num+=int(rs.size());
        if(chosen && chosen<int(rs.size())){
            ++conflicts;
            cout<<"conflict "<<"AB"[p]<<" prefix "<<anchor.substr(1)<<" "<<target;
            for(auto& r:rs)cout<<" "<<r.suffix<<"="<<r.present;
            cout<<endl;
        }
    }
    if(anchor=="000000010"){
        assert((read_word(anchor).back().p==Point{6,2,0}));
        assert(num==367 && routes.size()==60 && conflicts==(p?3:1));
        cout<<"policy "<<"AB"[p]<<" prefix "<<anchor.substr(1)<<" routes "<<num
            <<" targets "<<routes.size()<<" conflicts "<<conflicts<<endl;
        if(p)check(routes,p,anchor,{5,0,-1},{5,1,-1},"2430","3241");
        else check(routes,p,anchor,{5,0,1},{5,1,1},"4241","2340");
    }
    if(anchor=="033"){
        Point q{1,0,-1};
        assert((read_word(anchor).back().p==Point{0,1,1}));
        check(routes,p,anchor,q,{1,1,-1},"2043","4303");
        assert(mask("0",p).count(q) && mask("03",p).count(q));
        assert(mask("0332",p).count(q) && !mask("0334",p).count(q));
    }
    return conflicts;
}
int main(int argc,char** argv){
    assert(argc==2);
    read_graph(argv[1]);
    propose();
    for(int p:{0,1}){
        investigate(p,"000000010");
        // Every one- and two-step prefix survives, checked by mask().
        vector<string> anchors={"0"};
        for(int d=0;d<=2;++d){
            int conflicts=0;
            vector<string> next;
            for(auto& w:anchors){
                conflicts+=investigate(p,w);
                for(char a='0';a<='4';++a)next.push_back(w+a);
            }
            cout<<"policy "<<"AB"[p]<<" depth "<<d<<" prefixes "<<anchors.size()
                <<" conflicting prefix-target pairs "<<conflicts<<endl;
            assert(conflicts==(d==2?3:0));
            anchors.swap(next);
        }
    }
    // A trial where using the complete occurrence word in the price
    // recurrence would reverse the shortest-history decision.
    string w="004201";
    Point q{1,-1,-2};
    auto c=choose(w,q);
    double full=price(w,false);
    assert(history(w)=="04201" && mask(w,1).count(q) && c.keep(1));
    assert(c.score(1)<-0.0008 && c.dv-full*c.dt>0.0009);
    cout<<"policy B prefix "<<w.substr(1)<<" site "<<q<<" history "<<history(w)
        <<" price "<<c.b<<" score "<<c.score(1)<<" full-word price "<<full
        <<" full-word score "<<c.dv-full*c.dt<<endl;
    cout<<"mapped words "<<classes.size()<<" maximum distinguishing depth "<<largest_depth
        <<" eligible trials "<<trials<<" minimum absolute score "<<smallest<<endl;
    assert(smallest>1e-9);
}
