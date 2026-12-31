# Independent check of the five pressure comparisons

All five sets of proposed intercepts satisfy [the one-step inequality (2)](../pressure.md#the-path-estimate-behind-1) on the full continuum of child occupations. The [checker](verify.cpp) uses the [verified walk inclusion](../../../audit/README.md#checking-rejected-steps-directly-in-the-quotient) and the [common exterior bound](../pressure.md#the-cost-of-the-common-exterior). It reads the walk and the five fixed tables directly. The fitting procedure, its tangent grid and its shell caps are outside this check.

Each table requires 79,092,944 initial cell tests. The [log](verified.log) gives the number of cells tested at widths $1/32,1/64,1/128,1/256,1/512,1/1024$, in that order. Across five tables, 172 cells required the $1/512$ test. All of those passed.

## Lower bounds on an interval

Put $s=\sum_i t_i$, $P=1/(1+e^s)$, $T=\log(1+e^{-s})$, $U=1/P$ and $V=T/P$. Work over $[0,7/2]$, which includes $[0,5\log 2]$. For $[l,r]$ of width $h$, each of $U,V$ is bounded below by the line joining its endpoint values, reduced by the respective constant
$$
 e^r h^2/8,\qquad P(l)h^2/16.
$$
Indeed $U''=e^s$ and
$$
 V''=e^s(T-P)
     = e^s\sum_{n\ge2}\frac{P^n}{n}
     \le e^s\frac{P^2}{2(1-P)}=P/2.
$$
If $f''\le A$ then $f(s)-As^2/2$ is concave. Thus the excess of the chord over $f$ is at most $A(s-l)(r-s)/2\le Ah^2/8$.

The [rational grid generator](chords.py) encloses $e^s$ by the series through degree 40 and an upper tail of term 41 divided by $1-s/42$. It bounds $T$ below by using
$$
 T=2\sum_{j\ge0}\frac{y^{2j+1}}{2j+1},\qquad y=\frac{1}{1+2e^s},
$$
with $y$ rounded down at scale $2^{60}$ from the upper exponential bound and only the first 16 terms. It uses lower endpoints for the product $UT$ and upper bounds on both chord errors. Each of the four resulting endpoint values is rounded down at scale $D=2^{30}$. We denote the resulting integers by $u,v$ at either end. Interpolating $u/D,v/D$ still gives lower bounds.

## Bounding the multiplier

For a legal five-child row, encode each second-shell site $(x,y,z)$ by $x+5y+25z$. This is injective for coordinates from $-2$ to $2$. The [prescribed frame](../../../../../../mixing/README.md#which-branches-are-impossible) gives the legal contacts of each site with the arms. Process the sites one by one, counting subsets by the union of the arms they block. Each subset blocking $j$ arms contributes one configuration with the source occupied and $2^{5-j}$ with it vacant. For the two totals $a,b$, the unblocked occupation cap rounded up in millionths is $1+\lfloor(10^6a-1)/(a+b)\rfloor$. Write $c$ for this cap in probability units. Adding legal contacts or sites only increases the cap by the arm-subset formula in the common exterior bound.

Enclose $P$ throughout a cell by rounding $P(r)$ down and $P(l)$ up in millionths, using the exponential bounds. When the event applies throughout the enclosure, take the larger of the two endpoint values of
$$
 \alpha+(p-0.225)^2+0.004\max(0,c-p).
$$
Convexity gives a common upper bound $m^+$ for the multiplier. For a discount whose interval fails to contain the whole enclosure, use one. Even inside the interval the discounted factor is bounded by $0.89+0.193^2+0.004/2<1$. On continuations in the start tests use the prescribed constant $\beta$. On steps outside the relevant pair conditions use one.

## Every parent slope and all child subsets

The intercepts are integers in $[\lfloor B/10000\rfloor,12B]$ with $B=2^{24}$. A parent slope $k$ has line $w_k/B+kT$. At a common child slope $j$, let $A_j$ be the sum of the child intercepts in the outgoing record. For a nonfull occurrence the record resets to zero. If five children are legal, take the largest sum over the five ways to omit one child. Otherwise take all legal children. Nonnegative intercepts give an upper bound for every nonfull subset. The minimum parent intercept across incoming records at each slope covers all three records in this case. For each legal full row also check the actual full choice separately for each incoming record $i$, using all five children with record $\min(i+1,2)$.

A cell passes when some $0\le j\le15$ works at **both** ends for **every** $0\le k\le15$ in
$$
 m^+D(A_j+jBs)\le q(w_ku+kBv).
$$
The two sides are affine after interpolation. The bounds on $u,v$ and nonnegativity of $w_k,k$ give $m^+(A_j/B+js)P\le q(w_k/B+kT)$ throughout the cell. The true sum of child heights is at most $A_j/B+js$ for each $j$. This proves (2). If all 16 choices fail, both half-cells must pass recursively. An unresolved cell at width $1/1024$ would reject the table.

The child intercept sums fit signed 32 bits. The parent expression before multiplication by $q$ is below $(12\cdot35+15\cdot2)BD<2^{63}$, and $D(A_j+jBs)\le(60+15\cdot3.5)BD<2^{63}$. The factors $m^+,q$ are exact at scale $10^{12}$ and below two. The final products use signed 128-bit integers.

## Replay

From this directory, with an absolute path to the [canonical walk](../../degree.md#replay), run

~~~sh
tables=$(mktemp -d)/prices
EXPORT_PRICES="$tables" bash ../replay.sh "$walk"
bash replay.sh "$walk" "$tables"/p{1..5}.bin
~~~

The command with `EXPORT_PRICES` creates the output directory and writes the five candidate tables. With those files already available, only the [last command](replay.sh) is needed. The audit uses Bash, GNU core utilities, Python 3.11 or later and GNU C++17. Each binary contains 359,225 rows with three consecutive records per row and 16 native-endian signed 32-bit intercepts per record. The five files total 344,856,000 bytes. The checker reads one file at a time. It compares the cell counts with the recorded replay after the inequalities pass.
