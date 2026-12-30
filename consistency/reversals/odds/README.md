# A conditional bound on the turn-2 coefficient

At unit activity take symbol 2 from a parent with incoming symbol 0, and suppose the new row has five children. Use its ordinary potential $V$ and write $C=p\sum_i p_i$, where $p$ is the current occupation probability and $p_i$ are the ordered child probabilities. The following bounds hold in every finite induced cubic region and its physical closure. They apply in particular to all twelve [one-hole cases](../holes/holes.md) with this turn.

| Hypothesis | Strict upper bound on $C$ |
|---|---:|
| $V\ge-4000$ | 0.2467 |
| $V\ge0$ | 0.246486 |
| $V\ge0$ and all four possible second-shell neighbors of $+Y$ are present | 0.246325 |

The last condition holds when the entire allowed fourteen-site shell is present. A [physical example](../holes/witness.md) gives $C>0.2452236$ with $V>0$, and another with the entire shell gives $C>0.24503$. The physical optimum remains open.

[An obstruction to averaging](mixture.md) uses two nested physical regions with the same radius-three neighborhood. Their mixture passes the earlier odds checks but a three-site test one shell farther out excludes it.

The [independent reconstruction](audit/README.md) excludes the same mixture using only single and pair probabilities within radius two. It also tightens the three upper bounds above to 0.24667751, 0.246485353 and 0.246324125, respectively, by computing the tangent corrections exactly.

## A finite conditional relaxation

Use coordinates in the **destination** frame. Write $A=Y$ and $B=Z$. The order in symbols is $(2,0,4,3,1)$, with $A$ last. The four inaccessible offsets at distance two are $-2X,-X-Y,-X+Y,-X+Z$ as in the [turn calculation](../turn2.md). The back-axis site $-2X$ is outside the visible shell even if present. Of the fourteen remaining offsets, precisely
$$
Y-Z,\quad Y+Z,\quad 2Y,\quad X+Y
$$
touch $A$. Let $D$ be their actual present subset. Fix $D$ before taking any averages.

Retain the center, its five neighbors, the visible shell and every possible third-shell neighbor of $D$. Condition on everything else. No exterior pin can now block any member of $D$. Let $F$ be the available subset of the other ten shell vertices and $T$ the available subset of the retained third shell. Given occupied shell sites $M$, the factor from $T$ is $2^{|T\setminus N(M)|}$. Thus for any unblocked $z\in D$, switching it on has odds
$$
2^{-|[T\cap N(z)]\setminus N(M)|}
$$
given the other retained spins through shell two. This imposes all these comparisons with a **common** $T$, including effects of coincident exterior neighbors. We allow arbitrary averaging of the resulting conditional laws for a fixed $D$. The relaxation forgets how the exterior generates $F,T$.

For each conditional graph let $E_i$ count vacancy of the center and the first $i$ neighbors, $0\le i\le5$. Let $N$ be the unnormalized sum of the potential polynomial $-200206+994072\mathbf1_A-483356\mathbf1_B$ using occupation indicators. An occupied center contributes another $E_5$ configurations. After averaging, one may instead use probabilities for $E_i$ and the corresponding expectation for $N$. In either convention put

$$
y_i=E_i/E_0,\quad y_0=1,\quad p=\frac{y_5}{1+y_5},\quad
p_{i+1}=1-y_{i+1}/y_i\quad(0\le i<5),\qquad
N/E_0=(1+y_5)V .
$$

Here child subscripts are ordinal positions. Each ratio $y_{i+1}/y_i$ is at most $32/33$ by the vacancy bound at degree at most five after the earlier deletions. This inequality persists under averaging.

For $|D|\le1$ the last child probability $a$ is at least $1/3$. The [one-fixed-child argument](../audit/balls/README.md) gives $C<0.244$ since $(1-a)((4+a-0.244)/5)^5$ is decreasing there and is below 0.244 at $1/3$.

## Linear certificates for a nonlinear objective

For $c>0$ write
$$
 f_c(y)=c(1+1/y_5)+\sum_{i=0}^4 y_{i+1}/y_i-5=(c-C)/p .
$$
Fix a positive reference point $x$ with $x_0=1$. Set $q_i=x_{i+1}/x_i$ for $i<5$ and $q_5=c/x_5$. The tangent is
$$
 L(y)=f_c(x)+\sum_{i=1}^5(q_{i-1}-q_i)(y_i-x_i)/x_i .
$$
In this problem we can certify the tangent is a global lower bound. Write $e_i=y_i/x_i-1$, $e_0=e_6=0$, $w_i=q_i/(1+e_i)$. Direct subtraction gives
$$
 f_c(y)-L(y)=\sum_{i=1}^5 w_i(e_i^2-e_i e_{i+1}) .
$$
The tridiagonal form has diagonal $w_i$ and off-diagonal $-w_i/2$. Its successive elimination pivots, divided by the corresponding $w_i$, start at one. Since $w_{i-1}/w_i=(y_i/y_{i-1})/q_i\le32/(33q_i)$, lower bounds for the normalized pivots are
$$
 d_1=1,\qquad d_i=1-\frac{8}{33 q_i d_{i-1}},\quad 2\le i\le5 .
$$
The [checker](checkcap.py) verifies all five are positive for each row of [the certificate](tables.txt).

Each row gives the mask of $D$ in the displayed four-site order, its mask in the full lexicographic fourteen-site list, then $x_1,\dots,x_5,\kappa,c$ in units of $10^{-8}$. The numbers came from optimizing ratios on small sets of active conditional laws, adding constraints by linear optimization. Only the displayed rational numbers are needed. Put $\delta=20\cdot10^{-8}$. The checker certifies
$$
 E_0\big(L(y)+2\delta\big)-\kappa N/10^6>0 .
$$
This comparison is linear in the counts. It uses coefficients scaled by $10^{14}$, rounded down on nonnegative counts and exact on $N$. With an occupied subset $S\subseteq T$, the remaining free shell is $(D\cup F)\setminus N(S)$. Sum the comparison over these subsets by a subset transform. The initial counts for each free shell follow by enumerating the 32 neighbor masks with the center vacant and using the occupied-center flip. This checks 10,747,904 choices across all eleven patterns. The strict inequalities pass to mixtures and limits because the lists are finite.

Since $1+1/y_5\ge2$, we get the stronger tradeoff
$$
 C<c+\delta-\kappa y_5 V/10^6 .
$$
For $V\ge0$ drop the last term. For $V\ge-4000$ use $y_5\le (161/200)^5$ directly in each row with the worst sign. Above this threshold put $q=y_5^{1/5}$. AM–GM gives $C\le5q^5(1-q)/(1+q^5)$, decreasing for $q\ge161/200$ by the sign of $5-6q-q^6$. Its endpoint value is below $0.2467$.

## How much is lost in this relaxation?

The supremum over the conditional relaxation at $V\ge0$ lies strictly between 0.2464853 and 0.246486. With all four sites required it lies between 0.2463241 and 0.246325. [Six-block combinations](lower.py) prove the lower bounds. For each listed column the quotient and remainder upon division by the number of exterior masks specify $F,T$, respectively, using the given subset order. The combinations average after normalization by $E_0$. Equivalently, mix the probability laws with weights proportional to the listed weights times $(E_0+E_5)/E_0$. The first coefficient is solved for to make $V=0$. These are witnesses for the relaxation only. The bounds do not identify the physical supremum.

Run `python3 -B checkcap.py` and `python3 -B lower.py` in this directory with Python 3.11 or later. Both [checks](verified.log) use only the standard library and exact comparisons.
