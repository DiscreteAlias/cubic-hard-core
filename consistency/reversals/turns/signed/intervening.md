# A named intervening arm in all 34 cutoff geometries

Use the [five-site classification](five.md) at unit activity, with the [joint signed critical lift](../../../joint/flow.md) obtained from staggered responses, or a normalized staggered perturbation at one distant site. In each of the 34 exceptional geometries exactly one arm $m$ lies between $i$ and $k$. The [census](intervening.py) gives the following inequalities, whether or not $a_k$ vanishes.
$$
a_i\le c\,a_k+a_m/C,\qquad a_i\le A\,a_m.
$$

| Exits $(d_k,d_m)$ | Count | $c$ | $C$ | $A$ |
|---|---:|---:|---:|---:|
| $(3,3)$ | 18 | $320/63$ | $27/2$ | 173 |
| $(3,2)$ | 10 | $32/7$ | 26 | 103 |
| $(4,2)$ | 6 | $576/65$ | 26 | 174 |

Thus $a_k=0$ forces $a_m\ge27a_i/2$ and $a_i\le2/29$. The estimates do not assert sharpness or the existence of a stationary equality law with such a cutoff.

## Restoring the two arms

Work in $K$ just before choosing $k$, and $H=K+m$ just after deleting $i$. Use the [common parent normalization](../response.md#conditioning-a-response). The sole exit $x$ of $i$ touches $k$. The exits $M$ of $m$ miss $x$ and have just one site $u$ adjacent to $k$. Put
$$
D=2^{d_k-1},\quad b=2^{-d_m},\quad
p=P_K(x=1),\quad z=P_K(M\text{ vacant}),\quad
t=P_K(x=1\mid M\text{ vacant}),\quad g=\dot p.
$$
Throughout, vacancy pins preserve association in staggered order and nonnegative response of each positive occupation bit. These facts hold in finite volume and pass to the lift. Every vacancy denominator on $j$ sites is at least $2^{-j}$. Local activity derivatives vanish by the critical flip equations or by remoteness of the field. In particular, restoring $m$ multiplies weights by $1+\mathbf1_{M\text{ vacant}}$ with no explicit derivative. Thus
$$
a_m=-\dot z/(1+z),\qquad q=P_H(x=1)=(p+zt)/(1+z).
$$
Restoring $i$ gives $a_i=\dot q/(2-q)$, so
$$
T a_i=g+z\dot t+(p-t)a_m,\qquad T=2-p+z(2-t). \tag{1}
$$
By association $t\le q\le p$. Write $r_w$ for occupation odds and $R_w=|\dot p_w|/(1-p_w)$ in $K$. The [edge comparison](five.md#seven-cases-with-a-retained-connection) gives $a_k=R_k\ge r_k R_x$. Since $p_k=(1-p)P_{K-x}(k=1)\ge(1-p)/(1+D)$ and $p\le(1-p_k)/2$,
$$
p\le U=\frac D{2D+1},\qquad g\le (D+p)a_k.
$$

## Keeping the between-branch covariance

Put $s=\min_{y\in M}P_K(x=1\mid M\setminus\{y\}\text{ vacant})$. Then $t\le s\le p$. We claim
$$
g-z\dot t\ge (1+z)(s-t)a_m. \tag{2}
$$
Pin the members of $M$ vacant one at a time. At the step pinning $y$, let $w$ be the probability of the preceding pins, $h$ the current occupation probability of $y$, $R=\dot h/(1-h)$, and $V$ the current covariance of the occupation bits of $x,y$. In the derivative of the current mean of $x$, the between-branch term is $\dot h V/[h(1-h)]$. Both within-branch terms are nonnegative. All single-site occupied probabilities here are bounded below by $1/65$.

Decompose $V$ by pinning the remaining members of $M$ other than $y$ one by one, keeping only the all-vacant branch. All discarded terms are nonnegative by conditional association. If $h'$ is the probability at $y$ given every other member vacant, that branch has weight $z/[w(1-h')]$ and covariance at least $(1-h')(s-t)$. Hence $wV\ge z(s-t)$. Multiplying the derivative decomposition by $w$, the between-branch term contributes at least $z R(s-t)$ since $h\le1$. Sum over the pins, keeping the final within-vacancy derivative $z\dot t$, and use $\sum R=-\dot z/z$. This proves (2).

By (1) and (2),
$$
T a_i\le2g+(p-s)a_m.
$$
Since $T\ge(1+b)(2-p)$, the coefficient on $a_k$ is at most $2(D+U)/[(1+b)(2-U)]=c$.

## Bounding the remaining coefficient

Choose $L=M\setminus\{y\}$ attaining $s$, put $Z=P_K(L\text{ vacant})$, $B=2b$. We have $z\ge Z/2$, so $T\ge2+Z-p-Zs/2$. Two bounds hold simultaneously.
$$
Zs\ge Bp,\qquad D(1-Z)\ge (2D+1)p-2(D+1)Zs. \tag{3}
$$
The first follows by conditioning on $x$ occupied. For the second, fix all negative spins except $k$. For each such exterior where $x$ is unblocked by those spins, the branches with $k$ vacant and $x$ either occupied or vacant have equal weight and identical conditional law on $L$. Write $e$ for the chance that $L$ is vacant there. The branch with $k$ occupied has at least $1/D$ times the weight of the $x$ occupied branch, since at most $d_k-1$ other positive spins are newly blocked. Its chance of $L$ vacant is at most $2e$ since $k$ touches at most one member of $L$. This counts at least $2(1-e)+(1-2e)/D$ units of nonvacancy per unit of $x$ occupied weight. Other exteriors only add nonnegative weight. The argument is a finite-volume count before taking limits.

To show $C(p-s)\le2+Z-p-Zs/2$, multiply by $Z$ and substitute the larger lower bound for $Zs$ in (3). For fixed $Z$ the resulting difference is piecewise linear in $p$. At zero it is nonnegative. At $p=U$ the second bound gives $s\ge J=D/(2D+2)$ and $C(U-J)\le2-U$. At the crossing $p=V(1-Z)$ with $V=D/[2D+1-2(D+1)B]$, the difference is
$$
Z(2+Z)-V(1-Z)\big[(C+1+B/2)Z-CB\big].
$$
Its leading coefficient is positive and its discriminant is $-116/169$ in the first row and $-95/16$ in both others. This proves the first inequality.

## A positive fraction on the named arm

Let $\alpha=P_{K-u}(k=1)$ and $h=r_u$. Since $u$ has lost $m$, vacancy association gives $(1-\alpha)/16\le h\le1$. Also $p_k=\alpha/(1+h)$. Pinning $u$ first in $M$ and comparing the edge $uk$ gives
$$
a_m\ge\frac{z}{1+z}R_u\ge\frac{h}{1+L_0(1+h)}a_k,\qquad L_0=2^{d_m-1},
$$
using $z\ge1/[L_0(1+h)]$. Therefore
$$
g\le\frac{1-p}{\alpha}
\left(\frac{1-\alpha}{h}+1\right)[1+L_0(1+h)]a_m.
$$
The product in parentheses and brackets is convex in $h$ and at both endpoints bounded by $W=17(1+L_0+L_0/16)$. After deleting $u$, the occupation of $x$ is at most $p$, so $\alpha=(1-P_{K-u}(x=1))P_{K-u-x}(k=1)\ge (1-p)/(1+D/2)$.

Finally $q=p\,\mathbb E_K(1+\mathbf1_{M\text{ vacant}}\mid x=1)/(1+z)$. The conditional multiplier is at most $1+z$ by association and has nonpositive derivative. Hence $(2-q)a_i=\dot q\le g+q a_m$. Substituting $q\le p$ gives
$$
a_i\le\frac{W(1+D/2)+p}{2-p}a_m\le A a_m,
$$
where the fraction increases up to $p=U$.

Run `python3 -IB consistency/reversals/turns/signed/intervening.py` from the repository root for the [exact checks](intervening.py) and [recorded output](intervening.log).

The [entropy bound](../shell/entropy.md) uses these coefficients with a path comparison and the joint odds of the five visible sites.
