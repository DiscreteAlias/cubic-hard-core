import sys
from pathlib import Path
src = Path(sys.argv[1])
def change(s,a,b):
    assert s.count(a)==1, (a,s.count(a))
    return s.replace(a,b)
# The incoming step is negative exactly at the odd indices.
s=(src/'band.hpp').read_text()
s=change(s,'struct Row{int d,ch[5];};','struct Row{int d,ch[5];float factor;};')
s=change(s,'inline void transformW(const V& a,V& d,int deg){','inline void transformW(const V& a,V& d,int deg,float frow){')
s=change(s,'push(tx,px*','push(tx,frow*px*')
s=change(s,'float y=p[i]*','float y=frow*p[i]*')
s=change(s,'(yes,d,r.d);','(yes,d,r.d,r.factor);')
s=change(s,'(hole,d,r.d-1);','(hole,d,r.d-1,r.factor);')
s=change(s,'for(auto& r:B){in>>r.d;', 'for(auto& r:B){r.factor=((&r-B.data())%2?NEG:1000)/float(RATE);in>>r.d;')
Path('band.hpp').write_text(s)
Path('search.cpp').write_text((src/'search.cpp').read_text())
v=(src/'verify.cpp').read_text()
v=change(v,'94000000<=low&&low<=high&&high<=97770048','low==100000000&&high==100000000')
v=change(v,'endpoint<=683','endpoint<=694')
v=change(v,'pr<rat(1,2)','pr<rat(501,1000)')
v=change(v,'parent[j]=(h+inc)*S-pad;', '''// Round the rescaled parent chord down, including for negative inputs.
  Z denom=(i%2?NEG:1000);
  __int128 numer=(__int128)(h+inc)*S*RATE;
  parent[j]=Z((numer-(numer<0?denom-1:0))/denom)-pad;''')
v=change(v,'constexpr Z S=100000000;', '''constexpr Z S=100000000;
static_assert(750<=NEG && NEG<RATE && RATE<1000);''')
Path('verify.cpp').write_text(v)
