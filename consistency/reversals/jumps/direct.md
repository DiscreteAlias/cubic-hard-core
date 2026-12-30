# Direct check of the jump weights

[The checker](direct.cpp) reads the compiled walk and the final integer heights. It independently computes the transcendental bounds and tests each nonempty subset of exits separately. Run in the directory containing the two exported files, adjusting the source path as needed.

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra direct.cpp -o direct
./direct walk.txt heights.txt
~~~

The graph has 29,255 rows with distinct successor symbols within each row. The low class $L$ consists of four-child subsets with nonzero incoming symbol. The high class $H'$ includes degrees one and two, degree four with incoming zero, and degree three except when incoming 1 permits symbol 0 or incoming 3 permits symbol 3 **in the entire legal row**. Thus $H'$ is contained in the physical high class even with arbitrary omissions. If $f$ records that the previous row was low, set $\beta=1/10$ when $f=1$ and the current row is high, and $\beta=1$ otherwise. Every child receives bit $\mathbf1_L$.

## What is verified

Write $U=10^8$, $m_k=(k-9)/8$ for $0\le k<36$, and let $D_k$ denote an exported intercept divided by $U$. Each height function is $\min_k(D_k+m_k t)$. For $s=\sum_j t_j$, put $p=(1+e^s)^{-1}$ and $t=-\log(1-p)$. The domain $[0,3.47]$ covers $s$ since $5\log 2<3.47$.

For every actual subset of legal exits and every cell of width $1/400$, the program finds **one** child slope $k$ that works at both endpoints, for both bits and all parent lines $r$. The common child line $A(s)=\sum_j D_{j,k}+m_k s$ bounds the sum of child heights from above. The endpoint test with $Q=0.997$ requires

$$
F_r(s)=Q(D_r+m_r t)-\beta p A(s)\ge 625/U.
$$

At each endpoint the code takes the minimum of all 36 parent lines with $t$ rounded against the slope, in units of $1/(8U)$. If that integer is $B$ and $P=\lceil Up\rceil$ or a larger upper enclosure, the allowed integer child sum before the penalty is

$$
\left\lfloor\frac{QUB/8-625U}{P}\right\rfloor .
$$

The numerator is checked positive. A negative child line satisfies the test automatically. For a penalized step the program allows ten times this integer. It then takes the smaller allowance across the two incoming bits. The search tries up to 36 slopes and never assumes the intercepts are convex.

Since $|D_k|\le2$ and $|m_k|\le3.25$, we have $|A|\le10+3.25(3.47)$. Differentiation gives

$$
F_r''=p(1-p)\big[Qm_r-\beta(1-2p)A+2\beta m_k\big],\qquad |F_r''|<8.
$$

The loss below the endpoint chord is at most $8/(8\cdot400^2)=625/U$. This proves the entire cell inequality, including switches of the minimizing parent line. Positivity of all parent lines at the extreme grid points implies positivity throughout the physical message interval.

## Arithmetic and results

The independent grid uses scale $10^{12}$ and rounds each operation outwards. For $e^s$ the upper tail after degree 34 is bounded by the last term since subsequent ratios are below $1/2$. After reciprocal bounds for $p$, sum $\sum_{j=1}^{40}p^j/j$ and allow $p^{40}$ for the remaining tail since $p\le1/2$. Products of two fine-scale values use signed 128-bit integers. Other operations fit signed 64-bit integers, including the parent numerator of magnitude below $6\cdot10^{16}$.

| Quantity | Result |
|---|---:|
| Nonempty masks | 506,922 |
| Low masks | 37,514 |
| High masks | 415,011 |
| Mask and cell pairs | 703,607,736 |
| Cases with both bits | 1,407,215,472 |
| Minimum lower bound on a parent height | $8007/(8\cdot10^8)$ |

The verified bound gives the frequency above $1/767$ using $10\cdot997^{767}<1000^{767}$.

## Optional stronger test

Run `./direct walk.txt heights.txt --tight` separately. This checks every intercept is at least $-0.1$. Then $A\ge-0.5-(9/8)3.47>-4.41$, so $F_r''\le(3.25+4.41+6.5)/4<4$. Only this upper bound is needed for the loss below the chord. The reserve of $320/U$ exceeds $4/(8\cdot400^2)$. The test passes with $Q=0.996994$ on the exported heights, giving frequency above $1/765$ and positive variation above 190 by the same argument.

~~~sh
python3 -I -c 'assert 10*996994**765 < 1000000**765 and 145613 > 190*765'
~~~

## Restricted destinations

The [two restricted tests](README.md#the-jump-must-also-occur-on-consecutive-turns) use the ordinary 625-unit reserve on freshly generated heights. For `--drop`, intersect $H'$ with $d\le3$. For `--turns`, further intersect with $l\ne0$. These yield 393,529 and 265,774 high masks respectively. Both retain all 37,514 low masks. The penalized allowance is one hundred times the unpenalized allowance. In the integer comparison the factor multiplying $B$ becomes $QU/8$, an integer for both $Q=0.9984$ and $Q=0.9994$. All derivative bounds remain valid since $Q\le1$. The script checks $100\cdot9984^{2876}<10000^{2876}$ and $100\cdot9994^{7673}<10000^{7673}$ exactly.
