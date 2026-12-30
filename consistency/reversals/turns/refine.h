// Word symbols in the frame of a turning child.
// Flag 0 is unarmed. Flag 1 retains all three possible sibling directions.
// Flag 2 loses the old forward direction, 3/4 lose a transverse one.
constexpr int F=5;
constexpr int marked[F]={0,26,24,18,10};
int flag(int incoming,int turn,int hole){
    if(!turn)return 0;
    if(!hole)return 2;
    if((turn<=2)==(hole<=2))return 1;
    int reversed=(32262998>>(5*incoming+turn))&1;
    return 3+((hole%2==0)^reversed);
}
template<class T> struct Line {T x[K];};
template<class T> struct Heights {Line<T> f[F];};
struct StateRow {int l,d; int child[5];};
template<class T> void lines(const StateRow& a,const StateRow* data,const Heights<T>* height,Line<T>* W){
    int l=a.l,full=0,r[5]={};
    for(int j=0;j<a.d;j++){
        int c=a.child[j],b=data[c].l;
        full|=1<<b;r[b]=c;
    }
    for(int i=0;i<=F;i++)for(auto&u:W[i].x)u=sentinel<T>();
    Line<T> selected[F][5];
    for(int j=0;j<5;j++)if(full>>j&1){
        auto &row=height[r[j]].f[0];
        for(int f=0;f<F;f++){
            if(marked[f]>>j&1)
                for(int k=0;k<K;k++)selected[f][j].x[k]=scaled(row.x[M],k);
            else selected[f][j]=row;
        }
    }
    for(int y=full;y;y=(y-1)&full){
        int d=__builtin_popcount(y);
        bool low=d==4&&l;
        bool high=d<=3&&l&&(d!=3||!((l==1&&(y&1))||(l==3&&(y&8))));
        if(high){
            for(int f=0;f<F;f++){
                Line<T> z{};
                for(int m=y;m;m&=m-1){
                    auto& p=selected[f][__builtin_ctz(m)];
                    for(int k=0;k<K;k++)z.x[k]+=p.x[k];
                }
                auto& w=W[f+1];
                for(int k=0;k<K;k++)w.x[k]=max(w.x[k],z.x[k]);
            }
        }else{
            Line<T> z{};
            for(int m=y;m;m&=m-1){
                int j=__builtin_ctz(m);
                auto& p=height[r[j]].f[low?flag(l,j,__builtin_ctz(31-y)):0];
                for(int k=0;k<K;k++)z.x[k]+=p.x[k];
            }
            for(int k=0;k<K;k++)W[0].x[k]=max(W[0].x[k],z.x[k]);
        }
    }
}
