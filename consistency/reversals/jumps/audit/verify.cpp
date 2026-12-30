// Check on the parent message t, with a sorted bound for each exact degree.
#ifdef NDEBUG
#error assertions are required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
using I = int64_t;
constexpr I D = 100000000, reserve = 68*8*D;
using Table = array<I,36>;
struct Node {int label; vector<int> children; Table height[2];};
struct Point {I t,p,l,h;};

void verify(const string& name,I q,int restrictTo){
    ifstream graph("walk.txt"), data(name), mesh("mesh.txt");
    int n,m;
    assert(graph>>n && n==29255);
    vector<Node> nodes(n);
    for(auto& row:nodes) {
        int d;
        assert(graph>>row.label>>d && 0<=row.label && row.label<=4 && 0<=d && d<=5);
        row.children.resize(d);
        for(int& v:row.children) assert(graph>>v && 0<=v && v<n);
        for(auto& f:row.height)
            for(I& x:f) assert(data>>x && -2*D<=x && x<=2*D);
    }
    assert(mesh>>m && m>1);
    vector<Point> g(m);
    for(int j=0;j<m;j++){
        auto& z=g[j];
        assert(mesh>>z.t>>z.p>>z.l>>z.h && 0<z.p && z.p<=D);
        assert(-350000000<=z.l && z.l<=z.h && z.h<=350000000);
        assert(j==0 || (z.t>g[j-1].t && z.t-g[j-1].t<=20000));
    }
    assert(g.front().t==3064271 && g.back().t==69314719);
    string tail;
    assert(!(graph>>tail) && !(data>>tail) && !(mesh>>tail));
    I minParent=100*D, count=0, blends=0;
    vector<array<I,2>> parent(m);
    for(auto& row:nodes) {
        const int l=row.label, r=int(row.children.size());
        bool special=false;
        for(int v:row.children)
            special |= (l==1 && nodes[v].label==0) || (l==3 && nodes[v].label==3);
        for(int j=0;j<m;j++) for(int f=0;f<2;f++){
            I val=100*D;
            for(int k=0;k<36;k++) val=min(val,8*row.height[f][k]+(k-9)*g[j].t);
            assert(val>0);
            minParent=min(minParent,val);
            parent[j][f]=100*q*val-reserve;
            assert(parent[j][f]>0);
        }

        // For a fixed d,k take the d largest intercepts, including negative ones.
        for(int d=1;d<=r;d++){
            bool low=(l!=0 && d==4);
            bool high=(d<=2 || (d==3 && !special) || (l==0 && d==4));
            if(restrictTo>=1 && d>3) high=false;
            if(restrictTo==2 && l==0) high=false;
            const I inv=high?(restrictTo?100:10):1;
            Table A{};
            for(int k=0;k<36;k++){
                array<I,5> tmp{};
                for(int a=0;a<r;a++) tmp[a]=nodes[row.children[a]].height[low][k];
                for(int a=0;a<d;a++) {
                    auto it=max_element(tmp.begin()+a,tmp.begin()+r);
                    A[k]+=8*(*it);
                    swap(tmp[a],*it);
                }
            }
            auto margin=[&](int j,int k){
                I line=A[k]+(k-9)*(k<9?g[j].l:g[j].h);
                I rhs=g[j].p*max<I>(0,line);
                I cap=min<__int128_t>(parent[j][0],__int128_t(inv)*parent[j][1]);
                return cap-rhs;
            };
            int k=0;
            for(int j=1;j<m;j++){
                // The choice of witness is heuristic. The exact test uses both ends.
                I mid=(g[j-1].l+g[j].h)/2;
                while(k+1<36 && A[k+1]+mid<=A[k]) k++;
                I a=min(margin(j-1,k),margin(j,k));
                if(a<0){
                    // A convex combination of two child lines also suffices.
                    Table L{},R{};
                    for(int u=0;u<36;u++){
                        L[u]=margin(j-1,u);
                        R[u]=margin(j,u);
                        if(min(L[u],R[u])>=0){
                            k=u;
                            a=min(L[u],R[u]);
                            break;
                        }
                    }
                    if(a<0){
                        for(int u=0;u<36 && a<0;u++) if(L[u]>=0)
                            for(int v=0;v<36;v++) if(R[v]>=0 &&
                                __int128_t(L[u])*R[v]>=__int128_t(L[v])*R[u]){
                                k=v;
                                a=0;
                                blends++;
                                break;
                            }
                    }
                    if(a<0) cerr<<"No witness: "<<name<<" row "<<(&row-&nodes[0])
                                    <<" d "<<d<<" grid "<<j<<endl;
                    assert(a>=0);
                }
                count+=2;
            }
        }
    }
    assert(count==755092334);
    cout<<"Q="<<q<<"/1000000  bit-degree-cell tests "<<count
        <<"  min height "<<minParent<<"/"<<8*D
        <<"  blends "<<blends<<"  endpoint slack >= "<<reserve<<"/"<<8*D*D<<endl;
}
int main(){
    verify("height.txt",996994,0);
    verify("height--drop.txt",998400,1);
    verify("height--turns.txt",999400,2);
}
