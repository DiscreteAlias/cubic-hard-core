# Finite endings give exponential response at the root

This deduction uses the positive **row margin** in the finite certificate for policy A. It needs the successful full checks of the labelled graph, probabilities and stopping choices. The [small test](check.py) exercises the proof code on controls. It does not repeat the large run.

**Result.** For every integer $n\ge1$ one finite unpinned tree in the specified three-step class, of height at most $n+41$, satisfies both
$$
D_k>0.0315\left(1+\frac{1}{18\,000\,000}\right)^k
\quad(1\le k\le n),
\qquad
A_{\rm root}>\max\left\{0.0063\sum_{k=1}^{n}\left(1+\frac{1}{18\,000\,000}\right)^k,
\ 0.002(n-1)^{3/2}\right\}.
$$
Here $D_k$ sums, over paths ending at depth $k$, the product of the occupation probabilities of the **strict ancestors**. The response $A_i=p_i(1+\sum_j A_j)$ is the absolute derivative of the log message under alternating log activities. All probabilities in these conclusions are the actual probabilities at unit activity. The tree can depend on $n$. This gives no lower bound for induced regions of the cubic lattice.

In particular, even weights allowed to depend on the whole tree with uniform bounds $0<m\le H_i\le M$ cannot satisfy $p_i\sum_j H_j\le \rho H_i$ throughout the class for any $\rho<1+1/18\,000\,000$. Iteration would give $D_n\le(M/m)\rho^n$.

## Inputs and the role of each occurrence

Let $T(p)=-\log(1-p)$, $p(t)=1-e^{-t}$ and $B=\log(64/33)$. The interval $1/33\le p\le1/2$ follows from at most five children, each with vacancy at least $1/2$. It has width $B$ in the $t=T(p)$ coordinate. Write $S=2^{52}$ and use the finite run's normalized comparison entries $L_i,U_i$. The recorded root width in this coordinate is
$$
w_* = \log\frac{S-947476427420268}{S-1217692405062498}>0.079,
\qquad B<0.663.
$$
Each ordinary row, including terminal rows, satisfies
$$
(1-U_i)\prod_j(1-L_j)-U_i\ge\delta,\qquad
L_i-(1-L_i)\prod_j(1-U_j)\ge\delta,\qquad
\delta=56278/S.
$$
The product ranges over child occurrences, retaining multiplicity. At each depth-$n$ occurrence there are two actual endings of height at most 41 giving probabilities at most $L_i$ and at least $U_i$, respectively. No ordering of the two entries is required off the root.

These facts are the exact hypotheses used below. In particular, a positive gap at the root alone would not give the exponential factor.

* A stopped mask keeps every inherited bit and admits no entering site. Each subsequent mask is the previous one intersected with the next ball after the prescribed deletions, in the new frame. This operation preserves inclusion. Along each surviving path the mask stays inside the corresponding ordinary mask, so every queried edge remains legal. Each step loses the old center, proving the height bound of 37 from at most 38 sites. With no entering bits, only the stopped mask and the previous symbol affect the recursion. A cache hit requires equality of both.
* Each quotient class uses the **minimum** lower estimate over its members for an attainable high and the **maximum** upper estimate for an attainable low. One ordinary step can use an independent continuation at each child occurrence. Equal multisets suffice even when two occurrences have the same label or their stops differ. Each update can also retain the old continuation. The high update uses the old lows, then the low update can use the new highs. Two rounds add at most four levels.
* All products entering the lower row test round down, and those in the upper test round up. For the stopped recursion a lower probability uses upper child probabilities and downward products, followed by downward division in $a/(1+a)$. The upper computation reverses all directions. Reordering the factors can change the rounded integer, while each direction still bounds the exact product. The products plus rounding offsets fit within 105 bits in the 128-bit expressions. The smaller **completion margin** of 45,036 checks coverage of the comparison entries. It is separate from the row margin used above.

## Choose target messages without changing the tree

Retain the ordinary prefix to level $n$. Work in the logarithmic coordinate, where a parent with child sum $s$ has message $g(s)=\log(1+e^{-s})$. Build two closed intervals $I_i,J_i$ at every prefix occurrence from the bottom up.

1. At the cut, $I_i$ spans the two actual ending messages. Above the cut, let $I_i$ be the full image under $g$ of sums of child intervals $J_j$. An early leaf has just $I_i=\{\log 2\}$.
2. If $L_i<U_i$, take $J_i=[T(L_i),T(U_i)]$. Otherwise take $J_i$ to be any singleton in $I_i\cap[T(U_i),T(L_i)]$.

To verify the construction, the cut has the stated coverage. Child lower endpoints in probability are at most $L_j$ and upper endpoints at least $U_j$. The row inequalities therefore imply
$$
\min I_i\le T(L_i)+\log(1-\delta),\qquad
\max I_i\ge T(U_i)+\log(1+\delta)
$$
above the cut. Indeed, $g(s)=\log(1+\prod_j(1-p_j))$. This proves coverage in both orderings. In the active case $L_i<U_i$, $I_i$ extends beyond $J_i$ on **each** side by at least
$$
d=\frac1{81\,000\,000\,000}<\frac{\delta}{1+\delta}\le\log(1+\delta)\le-\log(1-\delta).
$$
All $J_i$ lie within the physical message range because all $I_i$ do. If a comparison equals one, interpret $T(1)$ as $+\infty$ when intersecting.

Select $t_i$ at the midpoint of $J_i$ at the root. Descend recursively. Given $t_i\in J_i$, take the child targets at the **same fractional position** along their respective $J_j$, chosen so their sum is $-f(t_i)$ for $f(t)=\log(e^t-1)$. This is possible because $g$ maps the allowed sums onto $I_i$. If the sum is fixed, take the only child values. These are targets, and need not yet come from discrete choices of endings.

## A strictly expanding quantity

For an interval $K=[l,u]$ and $t\in K$ put
$$
V_K(t)=\frac{(t-l)(u-t)}{u-l}
$$
with value zero for a singleton. Write $V_i=V_{J_i}(t_i)$ and $p_i=p(t_i)$ in this section. Then $0\le V_i\le B/4$, $V_{\rm root}=w_*/4$. We show at every occurrence above the cut that
$$
p_i\sum_j V_j\ge \frac{V_i}{1-\tfrac23 V_i^2},
\qquad
p_i\sum_j V_j\ge\left(1+\frac1{18\,000\,000}\right)V_i .
$$

The case $V_i=0$ is immediate. For the other cases put $I_i=[l,u]$, $t=t_i$, $a=t-l$, $b=u-t$ and $W=ab/(a+b)$. The common fractional choice and $f(t)=-\sum_j t_j$ give the identity
$$
\frac{1}{\sum_j V_j}=\frac{1}{f(t)-f(l)}+\frac{1}{f(u)-f(t)}.
$$
Indeed, the sum of child widths is $f(u)-f(l)$ and each child contributes its width times the common fraction times its complement.

Since $f'=1/p$ and $p''(x)=-e^{-x}\le-1/2$, the harmonic mean of $p$ on $[l,t]$ is bounded by its arithmetic mean, in turn at most $p(t)-p'(t)a/2-a^2/12$. This follows by integrating the tangent bound with remainder $-(x-t)^2/4$. Divide by $a$ to bound the first reciprocal. The other reciprocal is at most $p(t)/b+p'(t)/2-b/12$. Hence
$$
\frac{1}{\sum_j V_j}\le\frac{p_i}{W}-\frac{a+b}{12},
\qquad
p_i\sum_j V_j\ge\frac{W}{1-\tfrac23 W^2}.
$$
The last step uses $a+b\ge4W$ and $p_i\le1/2$. Extending both sides of an interval by $d$ increases $V_K(t)$ by at least $d/2$ since $(a^2+b^2)/(a+b)^2\ge1/2$ is its derivative under simultaneous extension. Thus $W\ge V_i+d/2$. This gives the first claimed bound and also
$$
p_i\sum_j V_j\ge V_i+d/2+\tfrac23 V_i^3.
$$
With $r=1/6000$, the excess over $(1+1/18\,000\,000)V_i$ is at least $\tfrac23(V_i-r)^2(V_i+2r)$, proving the second bound.

## Simultaneous level bounds

Write $P_v$ for the product of target probabilities along the strict ancestors of $v$, $D_k^*=\sum_{|v|=k}P_v$ and $M_k=\sum_{|v|=k}P_vV_v$. For $\gamma=1+1/18\,000\,000$, iteration gives
$$
D_k^*\ge 4M_k/B\ge(w_*/B)\gamma^k.
$$
For a useful bound at moderate depths apply Jensen's inequality with weights $P_v/D_k^*$ to the convex function $x/(1-2x^2/3)$ on $[0,B/4]$. The first local inequality gives
$$
M_{k+1}\ge\frac{M_k}{1-\tfrac23(M_k/D_k^*)^2},
\qquad
\frac1{M_k^2}-\frac1{M_{k+1}^2}\ge
\frac{4/3-(4/9)(M_k/D_k^*)^2}{(D_k^*)^2}\ge\frac1{(D_k^*)^2}.
$$
Consequently $\sum_{k=1}^{n-1}(D_k^*)^{-2}\le M_0^{-2}$. Convexity of $x^{-2}$ yields $\sum_{k=1}^{n-1}D_k^*\ge(w_*/4)(n-1)^{3/2}$ for $n\ge2$.

## Round once to actual endings

A bottom-up induction constructs two actual continuations bracketing each target with separation at most $B/2^h$ in $t$, where $h=n-|v|$. At the cut take the actual endings. At an interior node start with all child lower continuations and change them one at a time to their upper continuations. The desired sum lies between two consecutive sums separated by at most $B/2^{h-1}$. If all sums coincide use that configuration twice. The parent values bracket the target and $|g'|=p\le1/2$ proves the separation. At an early leaf the two values coincide.

Each of these two choices preserves the guarantees at **every** descendant. The error in the parent's $\log p$ is at most $B/2^{h-1}$ because its derivative in the child sum has magnitude $1-p\le1$. Choose either root continuation. Multiplying along any path in this one actual tree gives
$$
D_k\ge D_k^*\exp\big(-B\,2^{1-n}(2^k-1)\big).
$$
The factor is at least $(33/64)^2$ up to level $n$ and at least $33/64$ up to level $n-1$. Finally $5A_{\rm root}\ge\sum_{k=1}^n D_k$ by unrolling $A$ and counting at most five children per parent. These estimates give both displayed conclusions.

## Independent check of the switching argument

For a single changed ending write $x,y$ for its two vacancy probabilities. With the other endings fixed, the root vacancy is $F(x)=(a+bx)/(c+dx)$ with nonnegative coefficients, by composition of maps $q\mapsto 1/(1+Cq)$. Differentiation gives $|F'(x)|=F(x)P_v(x)/x$ using actual path products. Direct subtraction gives
$$
|F(x)-F(y)|=|x-y|\,|F'(x)|\frac{c+dx}{c+dy}
\le \frac{32}{33}\frac{|x-y|}{\min(x,y)}P_v(x)\le \frac{992}{1089}P_v(x).
$$
The same bound holds at the other endpoint. Under independent Bernoulli switches the expectation is a multilinear polynomial in the individual biases. Evaluating its derivative along the common-bias diagonal sums the differences on changing one occurrence, averaged over the other choices. Averaging the endpoint bound over the switched choice also gives an upper bound of $(992/1089)\mathbb E D_n$ for the absolute derivative. Shared labels create no constraint on these choices. The stronger construction above needs no randomization.

## Small replay

From this folder run with Python 3.11 or later and GNU C++17 with OpenMP.

~~~sh
OMP_NUM_THREADS=2 python3 -B check.py
~~~

The optional positional arguments are the directory containing the three-step proof files and the public walks.cpp. The test checks the recorded [finite summary](../../finite.log) and constants by rational arithmetic. For $q>1$ and $z=(q-1)/(q+1)$ it encloses $\log q$ between $2(z+z^3/3)$ and that value plus $2z^5/(5(1-z^2))$.

The [probe](probe.cpp) uses the original carry, stop, quotient and comparison code. A physical-coordinate implementation checks all 1,575 single-site carry images and 215 stopped cases with the stop cache reduced to one slot. A synthetic control uses different stops for two members of one class, repeated child entries and a terminal row with reversed bounds. Other controls test the derivative polynomial exactly over 16 assignments and the bracketing inequalities for a cut of 100 occurrences. These synthetic rows test arithmetic only. No claim of lattice realizability or of a new full-graph replay is made here.
