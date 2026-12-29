// Independently form all eight suffix entries in the full grid, including
// impossible states. Use the original eleven-direction comparisons as a check.
static atomic<unsigned> audited{0};
__attribute__((noinline)) void verifyCube(OuterGrid &w,VI **p,const Trace &old,const Trace &added){
    Grid11 base;
    Trace tr{};
    base.e.x=w.e.x;
    base.e.n=-1;base.e.errors=0;base.e.high=false;base.e.best=0;
    base.z=&tr;
    for(int j=0;j<256;j++){
        VI a[8];
        for(int i=0;i<8;i++)a[i]=p[i][j];
        for(int d=4;d;d/=2)for(int i=0;i<8;i++)if(!(i&d))a[i]=minusI(a[i],a[i+d]);
        for(int i=0;i<8;i++){
            int b=j+256*i;
            Sm v=base.v[b]=simple(a[i]);
            assert(_mm256_movemask_ps(_mm256_cmp_ps(v,w.entry(b),_CMP_EQ_OQ))==255);
        }
    }
    crossOnly=true;
    base.scan();
    crossOnly=false;
    assert(tr.zero==added.zero-old.zero && tr.labels==added.labels-old.labels);
    assert(base.e.errors==w.e.errors&&base.e.high==w.e.high&&base.e.best==w.e.best);
    audited.fetch_add(1,memory_order_relaxed);
}
