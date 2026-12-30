"""Independent checks for walk soundness, ordinary occupations, scalar claims and the t-grid."""
from fractions import Fraction
from math import ceil, expm1, factorial, floor, log
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run without -O")


def read_table(path):
    return [tuple(map(int, line.split())) for line in Path(path).read_text().splitlines()]


def hit(w):
    # w starts with a preceding symbol. Sites are expressed in moving coordinates.
    order = ('04231','02431','20431','03241','03421')
    steps = ((1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
    absent = {(-1,0,0)}
    if w[0] == 1:  # Always last; all prior neighbors but this one disappeared.
        absent.update({(-2,0,0),(-1,1,0),(-1,-1,0),(-1,0,1),(-1,0,-1)})
    for l,j in zip(w, w[1:]):
        if steps[j] in absent:
            return True
        absent.add((0,0,0))
        absent.update(steps[int(i)] for i in order[l].split(str(j))[0])
        if j == 0:
            absent = {(x-1,y,z) for x,y,z in absent}
        else:
            a = 1 if j in (1,3) else -1
            b = -1 if (32262998 >> (5*l+j)) & 1 else 1
            i = 1 if j <= 2 else 2
            absent = {(a*v[i]-1,v[0],b*v[3-i]) for v in absent}
    return False


def walk(raw_size, longest, quotient_size, rejected):
    # Take the exported automaton ONLY as a table of candidate transitions.
    raw = read_table("raw.txt")
    assert len(raw) == raw_size and all(len(row) == 5 for row in raw)
    words = [None]*len(raw)
    words[0] = ()
    queue = [0]
    for i in queue:
        for a,v in enumerate(raw[i]):
            assert v == -1 or 1 <= v < len(raw)
            if v != -1 and words[v] is None:
                words[v] = words[i]+(a,)
                queue.append(v)
    assert len(queue) == len(raw) and max(map(len, words)) == longest
    bad = 0
    for i,w in enumerate(words):
        for a,v in enumerate(raw[i]):
            h = w+(a,)
            if v >= 0:
                assert words[v] == h[-len(words[v]):]
            else:
                assert w and hit(h)
                bad += 1
    # Check an exact simulation by the quotient, using the successor labels as symbols.
    (n,), *rows = read_table("walk.txt")
    assert len(rows) == n == quotient_size and all(0 <= l < 5 and len(r)==d<=5 and
        all(0 <= v < n for v in r) for l,d,*r in rows)
    q = [{rows[v][0]:v for v in r} for _,_,*r in rows]
    assert all(len(a)==row[1] for a,row in zip(q,rows))
    assert raw[0] == (1,2,3,4,5)
    image = {j+1:j for j in range(5)}
    for i in queue[1:]:
        z = image[i]
        assert rows[z][0] == words[i][-1]
        for a,v in enumerate(raw[i]):
            if v < 0:
                assert a not in q[z]
            else:
                assert a in q[z]
                image.setdefault(v, q[z][a])
                assert image[v] == q[z][a]
    assert bad == rejected and len(image) == len(raw)-1 and len(set(image.values())) == n
    print("Walk:", len(raw)-1, "labels,", bad, "witnessed rejections,", n, "quotient rows")
    return rows, q


def labels():
    rows, q = walk(119124, 10, 29255, 157418)
    masks = low = 0
    high = [0]*3
    for (l,*_),opts in zip(rows,q):
        for m in range(1,32):
            y = {i for i in range(5) if (m>>i)&1}
            if not y <= opts.keys():
                continue
            masks += 1
            d = len(y)
            low += (d == 4 and l != 0)
            if is_high(l,d,opts):
                assert is_high(l,d,y)
                high[0] += 1
                high[1] += (d <= 3)
                high[2] += (d <= 3 and l != 0)
    print("Subsets:", masks, "low", low, "certified high", *high)
    assert (masks,low,*high) == (506922,37514,415011,393529,265774)


def is_high(l,d,exits):
    if d == 3:
        return not ((l == 1 and 0 in exits) or (l == 3 and 3 in exits))
    return d <= 2 or (d == 4 and l == 0)


def stars(path):
    masks, *data = read_table(path)
    C = {(l,d):dict(zip(masks,row,strict=True)) for l,d,*row in data}
    assert len(C) == len(data) and len(masks) == len(set(masks))
    lo,hi = [],[]
    for l in range(5):
        for y in range(32):
            d = y.bit_count()
            c = C.get((l,d),{})
            for free in range(32):
                if free & ~y: continue
                # A center-occupied state contributes only the constant.
                # For center vacant, count subsets containing each mask.
                num = c.get(0,0)+sum(v*2**((free^m).bit_count())
                    for m,v in c.items() if m & ~free == 0)
                val = Fraction(num,1+2**free.bit_count())
                if l != 0 and d == 4: lo.append(val)
                if is_high(l,d,{i for i in range(5) if (y>>i)&1}): hi.append(val)
    assert len(lo) == 320 and len(hi) == 639
    assert max(lo) == Fraction(-1594073,9) and min(hi) == 0
    assert -max(lo)/765 == Fraction(93769,405) > 231
    print("Stars: low",len(lo),"max",max(lo),", high (incl. leaves)",len(hi),"min",min(hi))


def power():
    for q,b,n in ((996994,10,765),(998400,100,2876),(999400,100,7673),(997000,10,767)):
        assert b*q**n < 10**(6*n)
        assert b*q**(n-1) >= 10**(6*(n-1))
        print("Q numerator",q,"first exponent giving Q^n < 1/"+str(b),n)
    assert 145613 > 190*765 and 145613 > 189*767


def grid():
    D = 10**8
    den = factorial(32)*D**32
    coeff = [den//(factorial(i)*D**i) for i in range(32)]
    def bounds(z):
        # |z/D| <= 4. All ratios after the first omitted term are <= 4/33.
        assert abs(z) <= 4*D
        p = 0
        for a in reversed(coeff):
            p = p*z + a
        return p-2*z**32,p+2*z**32
    left,right,width = 3064271,69314719,20000
    assert bounds(right)[0] > 2*den and 5*right < 347000000
    assert (bounds(left)[1]-den)*bounds(347000000)[1] <= den**2
    assert 34*(bounds(left)[0]-den) > bounds(left)[0]
    ts = [*range(left,right,width),right]
    with open('mesh.txt','w') as out:
        print(len(ts),file=out)
        for t in ts:
            a,b = bounds(t)
            # Floating-point guesses are always checked against exact polynomials.
            p = ceil(-expm1(-t/D)*D)+1
            s = floor(-log(expm1(t/D))*D)
            l,h = s-1,s+2
            assert p*b >= D*(b-den)
            assert (b-den)*bounds(l)[1] <= den**2 <= (a-den)*bounds(h)[0]
            assert -350000000 < l <= h < 350000000
            print(t,p,l,h,file=out)
    print("t-grid:",len(ts)-1,"cells bounded by",width,"/ 10^8")


if __name__ == '__main__':
    if sys.argv[1:] == ['--turns']:
        walk(1507393, 12, 359225, 2060510)
        sys.exit(0)
    stars(sys.argv[1])
    power()
    grid()
    labels()
