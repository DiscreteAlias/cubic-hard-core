"""Compare the complete-turn and five-site heights over continuing rows."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from struct import Struct
from sys import argv

if not __debug__:
    raise ArithmeticError("use assertions")

B = 10**8


def digest(p, expected):
    data = Path(p).read_bytes()
    assert sha256(data).hexdigest() == expected
    return data.splitlines()


def compare(walk, table, mesh):
    lines = digest(walk, "61e6f19a5ab0559b38895475dc9bb071fcaa0301550aeb65b7a8230c28611fd6")
    grid = digest(mesh, "221fec68842447db34b1d191d3163409725744c1857de8b7c0c2f939451c468a")
    p, t = zip(*(map(int, row.split()) for row in grid))
    assert len(p) == len(t) == 695
    rows = [list(map(int, row.split()[2:])) for row in lines[1:]]
    assert int(lines[0]) == len(rows) == 359225
    record = Struct("<71i1136x")
    sha = sha256()
    bounds = {}
    count = 0
    with open(table, "rb") as f:
        for row in rows:
            data = f.read(record.size)
            sha.update(data)
            if not any(rows[j] for j in row):
                continue
            count += 1
            key = len(row), max(len(rows[j]) for j in row)
            a = record.unpack(data)
            if key in bounds:
                l, h = bounds[key]
                bounds[key] = list(map(min, l, a)), list(map(max, h, a))
            else:
                bounds[key] = a, a
        assert not f.read(1)
    assert count == 359219
    assert sha.hexdigest() == "acbca93f75a9c515791508f67ad6404425672b86b21362f632e630b8d6c331d8"
    direct, reverse = 0, 0
    for (d, m), (l, h) in bounds.items():
        for j in range(6, min(139*d, 694)):
            # Nonleaf child, and child vacancies at most 2^m/(1+2^m).
            if p[j]*(33+65*2**(d-1)) < 33*B:
                continue
            if (p[j+1]-1)*(1+2**(m+1)) > B*2**m:
                continue
            x, y = t[j+1], t[j]+1
            lo = min(16*a+(k-18)*(x if k>=18 else y) for k, a in enumerate(l))
            hi = min(16*a+(k-18)*(y if k>=18 else x) for k, a in enumerate(h))
            assert 0 < lo <= hi
            # 0.72*s <= sum p_child <= s. Also sum p_child >= 1-exp(-s).
            low_z = max(Q(72*j, 20000), Q(B-2*p[j], B-p[j]))
            high_z = Q(j+1, 200)
            direct = max(direct, Q(16*p[j], lo)**2*high_z)
            reverse = max(reverse, Q(hi, 16*(p[j+1]-1))**2/low_z)
    assert len(bounds) == 23
    assert direct < Q(991, 100)**2 and reverse < Q(312, 100)**2
    print(count, "continuing rows in", len(bounds), "classes")
    print("Squared bounds h/U and U/h", direct, reverse)


def scalars():
    # The chord from 0 to log 2 gives occupation at least 0.72*t.
    assert Q(72, 100)*Q(693148, 10**6) < Q(1, 2)
    C = 1240
    q = Q(99929867, 10**8)
    assert 40*Q(991, 100)*Q(312, 100) < C
    tail = C*q**20001
    assert tail < Q(1, 1000)
    gamma = Q(11153, 10000)
    high, low = Q(1235440, 10**6), Q(741264, 10**6)
    assert high**7 * low**5 < 1
    assert high*low < 1
    assert gamma*Q(947, 1000)**2 > 1
    assert high**2 < (gamma*Q(9878, 10000)**2)**5
    for tau, b, rate, a, budget in [
        (9470, 330000, 95075, 252, 520),
        (9878, 1240000, 98880, 1246, 112),
    ]:
        t, r = Q(tau, 10000), Q(rate, 100000)
        assert t + max(C*q**4/b, tail) <= r
        assert b*r**a < 1
        assert t+tail+Q(budget, 10000) < 1
        print("threshold", gamma*t*t, "fraction >", Q(1, a), "budget", Q(budget, 10000))


if __name__ == "__main__":
    scalars()
    if len(argv) != 4:
        raise SystemExit("usage: python3 -IB excess.py walk.txt five.bin grid.txt")
    compare(*argv[1:])
