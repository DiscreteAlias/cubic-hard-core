# A quadratic cost on 94,748 nonleaf rows

Use the [two walk labels and square-root correction](../reference/shifts.md) at unit activity. A tangent test proves a one-step factor at most $0.9999$ on **58,764 additional rows**. Every success of the earlier degree test also passes. The test includes every subset of available exits. The counts are over rows of the reachable joint walk and do not give their stationary frequencies.

| Available exits | Earlier test | Tangent test | Added |
|---:|---:|---:|---:|
| 0 | 62,868 | 62,868 | 0 |
| 1 | 792 | 792 | 0 |
| 2 | 231 | 339 | 108 |
| 3 | 721 | 1,572 | 851 |
| 4 | 11,922 | 22,069 | 10,147 |
| 5 | 22,318 | 69,976 | 47,658 |

## A tangent with a remainder

Write $x_j=\sqrt{p_j}$ for the actual conditional occupation on an available exit, setting $x_j=0$ if absent. For the reference occupations $P,P_j$ and weights $W,W_j$, set
$$
a_j=\frac{W_j}{W}\sqrt{P/P_j},\quad
Z(x)=-\sum_j\log(1-x_j^2),\quad
M(x)=\sqrt{1+e^{Z(x)}} .
$$
The parent odds equation gives $M(x)=1/\sqrt p$. For $H=W\sqrt{p/P}$ the one-step ratio is $a\cdot x/M(x)$.

Put $\rho=0.9999$. At any trial point $y$ with $0\le y_j<1$, let
$$
g_j=\partial_j M(y)=\left(M(y)-\frac1{M(y)}\right)\frac{y_j}{1-y_j^2}.
$$
For any $X\ge1/\sqrt2$, the sufficient test is
$$
\sum_j \max\{\rho g_j y_j,\ a_j X-\rho g_j(X-y_j)\}\le\rho M(y). \tag{1}
$$
Indeed this maximizes $a\cdot x-\rho g\cdot(x-y)$ on $[0,X]^d$. Moreover the Hessian of $Z$ dominates $2I$. The function $z\mapsto\sqrt{1+e^z}$ is convex and its derivative on $z\ge0$ is at least $1/(2\sqrt2)$. Thus the Hessian of $M$ dominates $I/\sqrt2$ throughout the segment from $y$ to $x$. For physical $x$, $M(x)\le\sqrt{33}$. The tangent remainder in (1) proves
$$
\frac{p\sum H_j}{H}\le\rho\left(1-\frac{\|x-y\|_2^2}{2\sqrt{66}}\right).
$$
Consequently on each passing nonleaf of the [signed test](../reference/shifts.md#one-step),
$$
A_s-L_s\le 2\log(\rho/c)-\frac{\|x-y\|_2^2}{\sqrt{66}} .
$$
The remainder can be kept when adding signed costs over a return. This supplies a bound on a subset of rows. It leaves unrestricted returns open.

## Reproducible checks

The [replay](replay.sh) uses the [reference checker](../reference/physical.cpp) through its rounded upper bounds on $a_j^2$. It inserts the [tangent test](tangent.inc) and [counts](census.inc) before updating $W$ at the final step, so the same $w_{31}$ is used throughout.

Take $T=10^9$, $S=2^{20}$ and $X=741456/S$. The integer bound $z_j\ge T a_j^2$ gives $a_j\le(1+\lfloor\sqrt{Tz_j}\rfloor)/T$. Floating point proposes the point only. Use the rounded $y_j=u_j/S$ after checking $0\le u_j\le741456$. Compute bounds on $T e^{Z(y)}$ by multiplying successively by $S^2/(S^2-u_j^2)$ and rounding both ways. If these integers are $l,h$, bound $T M(y)$ below by $\lfloor\sqrt{T(T+l)}\rfloor$ and above by $1+\lfloor\sqrt{T(T+h)}\rfloor$. All square roots are checked by integer squares.

The map $m\mapsto m-1/m$ increases, so the code rounds it and each derivative outwards at scale $T$. In (1) it uses the upper derivative in the first term and the lower derivative in the second, since $X\ge y_j$. The right side uses the lower bound on $M(y)$. The square-root arguments are below $2^{80}$. Reciprocal products scaled by $T$ stay below $33T$, rounded derivatives below $10T$ and rounded coefficients at most $210T$. The final comparison in units of $1/(T^2 S)$ uses signed 128-bit products below $2^{92}$.

Run from this directory with the [canonical walk](../degree.md#replay), GNU C++17, OpenMP, Python 3.11 or later, Bash and GNU core utilities. Allow 2 GiB of memory.

~~~sh
bash replay.sh walk.txt
~~~

See the [recorded replay](verified.log).
