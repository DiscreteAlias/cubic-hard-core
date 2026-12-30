# The other arm must respond, but it can miss the corner

Use the [signed critical construction](../../../joint/flow.md) at unit activity. Take a four-child source $v$ with exactly two visible second neighbors $x,y$. Suppose a child $i$ has only one exit $x$, and this site is also adjacent to child $k$. Use any order of the four children. Denote their signed action probabilities by $a_j$. Then

$$
\boxed{a_k\ge a_i/7.}
$$

This identifies the particular competing arm. The [sharp total competition result](two.md) gives a larger fraction for **all** other arms combined. In the broader class of normalized responses to a single remote site, the two-step mass $F_{kx}$ can vanish even with $F_{ix}=a_i>0$. We give an induced example with long continuations below.

## One joint exterior

Vacate $v$ and all four children. In this graph use relative weights

| Occupied sites among $x,y$ | Weight | Logarithmic derivative |
|---|---:|---:|
| Neither | $1$ | $0$ |
| Only $x$ | $R$ | $r$ |
| Only $y$ | $S$ | $s$ |
| Both | $W$ | $w$ |

All derivatives use the **same** parent normalization. On a signed state these are first derivatives of ratios in $P+\epsilon D$ at zero. Every required pin has positive mass by the finite energy bounds. The sites are on the positive sublattice. Conditional association, the local flip identities and monotonicity under the staggered perturbation give
$$
RS\le W\le\min(R,S),\quad 0<R,S\le1,\quad
r,s\ge0,\quad w\ge\max(r,s).
$$
For example $W/S$ is the odds at $x$ when $y$ is occupied, so $w-s\ge0$. At least two neighbors of $x$ have been removed. Thus $R\ge1/16$, and the same holds for $S$ if $y$ is shared.

A useful additional constraint comes from the [vacancy comparison](../response.md#conditioning-a-response). Conditional on $y$ vacant, vacate all its neighbors. This event has probability $(S+W)/(1+R)$, the odds at $y$. The resulting response at $x$ equals the one conditional on $y$ occupied, by deletion. Thus
$$
\frac{Rr}{(1+R)^2}\ \ge\
\frac{S+W}{1+R}\frac{SW(w-s)}{(S+W)^2},
\qquad W(w-s)\le 2Rr. \tag{1}
$$
All signs and this comparison pass from finite volumes by pinning before taking limits. No factorization of the two exterior spins is assumed.

For a set of arms $B$ still present, each of the four weights is multiplied by $2^{n_B}$ where $n_B$ counts arms in $B$ touching no occupied site of that assignment. Let $Z_B$ be the sum. The ordinary source odds are $Z_\varnothing/Z_{\rm all}$, and the action of the next arm $j$ is the derivative of $\log(Z_{B-\{j\}}/Z_B)$. These statements follow by counting allowed spins conditional on the two sites. The multipliers have zero derivative by the critical flip equations. The same formulas apply for a remote field supported outside the core.

## When both arms have only one exit

The other arms are leaves after deleting $v$, or touch only $y$. When $m$ of the latter remain, put $t=2^{-m}$. After removing both $x$ arms the effective odds at $x$ are
$$
u(t)=\frac{R+tW}{1+tS},\qquad
\dot u(t)=\frac{G(t)}{(1+tS)^2},
$$
where
$$
G(t)=(1+tS)Rr+t(1+tS)W(w-s)+t(W-RS)s.
$$
Thus $u$ is nondecreasing, $R\le u\le1$, and $G$ has nonnegative coefficients. Let $t,t'$ be the values when taking the earlier and later $x$ arms, so $t\le t'$ and $t'/t\in\{1,2,4\}$. The ordered vacancies give
$$
a_e=\frac{2\dot u(t)}{(4+u(t))(2+u(t))},\qquad
a_l=\frac{\dot u(t')}{(1+u(t'))(2+u(t'))}.
$$
Either both derivatives vanish or both are positive. In the latter case their action ratio is
$$
\frac{a_e}{a_l}
=2\frac{G(t)}{G(t')}
\left(\frac{1+t'S}{1+tS}\right)^2
\frac{(1+u(t'))(2+u(t'))}{(4+u(t))(2+u(t))}.
$$
This is at most $2\cdot4\cdot6/8=6$. The last fraction is at least $(1+R)/(4+R)\ge17/65$. If $t'/t\le2$, compare the three nonnegative summands to get $G(t)/G(t')\ge(t/t')(1+tS)/(1+t'S)$, giving $a_e/a_l\ge17/65$.

Otherwise $t=1/4,t'=1$ and $y$ is shared. Write $A=Rr$ and $B=W(w-s)$. By (1), $0\le B\le2A$, so $A+B/4\ge(A+B)/2$. Since $1+S/4\ge(1+S)/2$, the first two terms together give $G(1/4)\ge G(1)/4$ after adding the linear term. Consequently
$$
a_e/a_l\ge\frac{17}{130}\left(\frac{68}{65}\right)^2>\frac17,
$$
using $S\ge1/16$. This covers both orders.

## When the competitor touches both sites

There is at most one other arm touching $y$. Let $t$ at $i$ and $T$ at $k$ discount the remaining $y$-only arms as above. Write $X=1/2$ if $k$ precedes $i$, otherwise $X=1$. Put
$$
A=1+XR+TS+XTW,\qquad
a_k=\frac{XRr+TSs+XTWw}{A(A+1)}.
$$
Here the two possibilities at $k$ have weights $A$ and $1$ since occupation blocks both sites. At $i$ put $m=2$ if $k$ is still present and $m=1$ otherwise. Then
$$
u=\frac{R+tW}{m+tS},\qquad
a_i=\frac{\dot u}{(1+u)(2+u)}
\le\frac{Rr+tWw}{(m+tS)(1+u)(2+u)}.
$$
If $i$ comes first, $X=1$, $t\le T$, $m=2$ and $A\le4$. This gives $a_k\ge a_i/5$.

If $k$ comes first, $X=1/2$, $t/2\le T\le t$ and $m=1$. Write $d=1+tS\le2$. The numerator at $k$ is at least $(Rr+tWw)/4$ and $A\le d(1+u/2)$. Hence
$$
a_k\ge \frac{d(1+u)(2+u)}{4d(1+u/2)[1+d(1+u/2)]}a_i
\ge\frac{1+u}{2(3+u)}a_i\ge a_i/6.
$$
These cases exhaust the geometry because no other child touches $x$.

## A cutoff on the second step

Use the source frame and incoming history of the [sharp two-site example](two.md#sharpness-under-remote-perturbations). Keep $v=0$, the children $X,k=Z,-Z,i=Y$ in that order, and
$$
x=Y+Z,\qquad y=2Z,\qquad b=Y+2Z.
$$
Add the two rays $x+jY$ and $y+jZ$ for $1\le j\le n$ and take the induced graph. The visible sites are $x,y$. Their exterior connection is $x,b,y$. The incoming approach along $-X-Y+jZ$ followed by $+Y,+X$ misses the added sites in its deletions. At $Z$ exit 0 to $y$ precedes exit 4 to $x$. At $Y$ the only exit goes to $x$.

Perturb log activity at the tip $y+nZ$ with the staggered sign. Let $t$ be the common initial odds of the two paths with $b$ removed. The value starts at one for length zero and iterates $t\mapsto1/(1+t)$. The two choices of $b$ are available precisely when both sites are vacant. Thus $R=S=t/2$, $W=t^2/2=2RS$, and up to a common positive scale $(r,s,w)=(0,1,1)$. Here $k$ precedes $i$. At $i$, $\dot u=(W-RS)/(1+S)^2>0$ in that scale. Both arms respond.

On the ordered path through $k$ to $x$ the earlier vacancy of $y$ disconnects the perturbed tip. Thus $F_{kx}=0$ while $F_{ix}=a_i>0$. The ray from $x$ survives on both paths. These statements persist in the limit of normalized finite responses since $t\to(\sqrt5-1)/2$ and the normalized action formulas are continuous with positive denominator there. This example gives no stationary equality law.

Run `python3 -B consistency/reversals/turns/signed/joint.py` for the [exact tests](joint.py). They compare the formulas with independent enumeration across the four contact patterns and every arm order, and compute the remote derivative from graph counts through length 33. The algebra proves the continuous inequalities. See the [recorded output](joint.log).

The [three-site threshold](threshold.md) shows why the two-site assumption matters. In the remote-field class even the entire response on the other arm can vanish with three visible sites. This remains possible with five visible sites and nine paths.
