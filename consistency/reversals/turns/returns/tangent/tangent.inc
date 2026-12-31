// T is the common scale of the weight ratios and of the function m(x).
constexpr I S=1<<20, X=741456, R=999900000;
static_assert(2*X*X>=S*S && X<S);
I root_down(Z z){
    assert(0<=z && z<(Z(1)<<80));
    I y=std::sqrt(double(z));
    while(Z(y)*y>z)--y;
    while(Z(y+1)*(y+1)<=z)++y;
    return y;
}
// This formula proposes a point only. The proof for each accepted point
// consists of the integer checks below.
bool tangent(int d,const I* z){
    constexpr I T=1000000000;
    double t[5]{},y[5]{},lo=0,hi=8;
    I a[5]{};
    for(int i=0;i<d;i++){
        a[i]=root_down(Z(z[i])*T)+1;
        assert(a[i]<=210*T);
        t[i]=double(a[i])/R;
    }
    for(int k=0;k<17;k++){
        double l=(lo+hi)*0.5,p=1;
        for(int i=0;i<d;i++){
            double u=t[i];
            y[i]=min(0.7071067811865475,2*u/(l+sqrt(l*l+4*u*u)));
            p*=1-y[i]*y[i];
        }
        if(l*l*p*(1+p)>1)hi=l;else lo=l;
    }
    I u[5],rlo=T,rhi=T;
    for(int i=0;i<d;i++){
        u[i]=I(y[i]*S+0.5);
        assert(0<=u[i] && u[i]<=X);
        I den=S*S-u[i]*u[i];
        rlo=Z(rlo)*S*S/den;
        rhi=(Z(rhi)*S*S+den-1)/den;
        assert(T<=rlo && rlo<=rhi && rhi<=33*T);
    }
    I ml=root_down(Z(T)* (T+rlo)), mh=1+root_down(Z(T)*(T+rhi));
    assert(T<=ml && ml<=mh && mh<=6*T);
    I dl=ml-(T*T+ml-1)/ml,dh=mh-T*T/mh;
    Z sum=0;
    for(int i=0;i<d;i++){
        I den=S*S-u[i]*u[i];
        I l=Z(dl)*S*u[i]/den,h=(Z(dh)*S*u[i]+den-1)/den;
        assert(0<=l && l<=h && h<=10*T);
        sum+=max(Z(R)*h*u[i], Z(T)*a[i]*X-Z(R)*l*(X-u[i]));
    }
    return sum<=Z(R)*ml*S;
}
