# Two routes into the same component near the sharp bound

Use the unit-activity [turn geometry](README.md) and the [signed vacancy increments](../../../joint/flow.md#extra-constraints). Suppose an $L$ source has arbitrarily long past and future and
$$
V>-184294.
$$
Then the entire signed action vector is determined by one ordinary odds ratio. In particular,
$$
a_2>\frac{1866992}{1940355}>0.962>\frac{43}{45},\qquad a_3=1-a_2,\qquad a_0=a_4=0.
$$
The step at 2 makes a turning jump $J_T$. Thus at least 96.2% of the mass of such sources takes this jump under the signed kernel. The derivation needs the local signed flips and normalization only. We do not assert that a stationary law charges these sources.

## The two paths

The [reduction to a single connection](README.md#reduction-to-a-single-connection) gives $(l,h)=(3,1)$, exits in order $0,3,2,4$, and visible shell
$$
A\cup\{z\},\qquad A=\{Z-X,Z-Y,2Z,Y+Z\},\qquad z=-2Y.
$$
No third-shell site touching $A$ is present. Write $y=-Y$, $b=Z-Y$. After removing $y$ the component of $z$ has no other contact with the center, its exits or $A$. Write $s$ for the odds at $z$ in this component, equivalently the odds at $z$ conditional on $y=0$. The potential formula gives
$$
V=-\frac{22110786+15549565s}{120+84s},\qquad
0<s<\frac{4494}{68869}.
$$

The only routes from the center into the component at $z$ are as follows. A position in a path denotes the corresponding lattice vertex.

| Symbols | Path | Incoming symbol at $z$ |
|---|---|---:|
| 20 | $0,y,z$ | 0 |
| 3321 | $0,Z,b,y,z$ | 1 |

The direct step to $y$ deletes $X$ and $Z$ along with the center. The two children of $y$ are $b,z$, with $b$ a leaf. The step to $Z$ deletes $X$ and the center. At $Z$ all children except $b$ are leaves. The choice of $b$ deletes $2Z$, and the subsequent choices encounter only already absent earlier neighbors. In both cases the deletion of $y$ leaves the very same component at $z$. Its walk labels need not agree.

Let $p_2,p_3$ be the ordered child probabilities and let $p_b,p_y$ refer to the visits after $Z$ on the longer path. With $p$ at the source, direct counting gives
$$
p=\frac{4(1+s)}{30+21s},\quad p_0=p_4=\frac12,\quad
p_2=\frac1{3+2s},\quad p_3=\frac{2+s}{26+17s},\quad
p_b=\frac{1+s}{3+2s},\quad p_y=\frac1{2+s}.
$$
Indeed after deleting the center and $X$, occupying $Z$ leaves weight $2+s$ from $y,z$. Vacating $Z$ leaves $8(3+2s)$ from its three leaves and the chain $b,y,z$. Here the exterior weight with $z$ vacant has been divided out and disconnected components cancel. Deleting $Z$ gives the same three-site chain for the choice of $y$ on the shorter path.

The sum of the products of probabilities on the strict ancestors of $z$ is
$$
p(p_2+p_3p_bp_y)=\frac{9p}{26+17s}
=\frac{36(1+s)}{(30+21s)(26+17s)}\le\frac3{65}.
$$
The last inequality follows by expanding and using $s\ge0$. The paths have different lengths.

## Deriving the signed split

Retain the center, exits, $A$ and $z$. For each fixed value of $z$, all compatible configurations on the other retained sites have equal masses under $P$, and equal signed masses under $D$. Indeed every other retained site has all neighbors retained or absent, and repeated occupied-to-vacant flips connect every configuration to the empty one at that fixed value of $z$.

On this finite marginal consider $P+\epsilon D$. For small $\epsilon$ the same count formulas therefore hold with just $s$ replaced by $s(\epsilon)$, since the ratio of the two per-configuration masses is the odds at $z$ conditional on $y=0$. A dot denotes differentiation at zero. The derivative of any log event probability is its score $S$. Root normalization gives
$$
1=\frac{d}{d\epsilon}\log\frac{p}{1-p}\bigg|_0
=\frac{9\dot s}{(1+s)(26+17s)} .
$$
In particular the conditional score difference
$$
S(y=0,z=1)-S(y=0,z=0)=\frac{\dot s}{s}
=\frac{(1+s)(26+17s)}{9s}>49.
$$
The right side decreases on $0<s\le1$ and exceeds 49 even at $4494/68869$.

Each signed increment $a_i$ is the derivative of $\log(1-p_i)$ with the ordered earlier vacancies imposed. Hence $a_0=a_4=0$ and
$$
a_2=\frac{\dot s}{(1+s)(3+2s)}
=\frac{26+17s}{27+18s},\qquad
a_3=\frac{1+s}{27+18s}.
$$
The first fraction decreases with $s$. Even $s\le1$ gives $a_2\ge43/45$. Substituting the strict bound above gives the stated improvement. The two routes have this same ratio of path weights, $p_2:(p_3p_bp_y)=(26+17s):(1+s)$.

## A finite check

The [checker](sharp.py) counts independent sets and the sum of staggered occupations on the induced examples in the [sharpness construction](README.md#attaining-the-four-limits) for turn 2. It verifies both ordered deletion histories, equality of the terminal components, all the probabilities above and the finite signed response recursion, for spine lengths $3,5,9,17,33$.

At length three, $z$ has four leaves after removing $y$, giving $s=1/16$, $V=-369322141/2004$ and log-odds derivatives $C=20373/7361$, $C_z=3$. The two products of finite response increments $p_i C_i/C_{\rm parent}$ down to $z$ are $3464/169775$ and $136/169775$. Their **conditional** split is $433/450$ to $17/450$, as predicted by the fractions in $s$. Finite responses have a source term, so these two products do not sum to one. This verifies the transport calculation without assuming a finite example is a critical signed state.

Run `python3 -B sharp.py` in this directory with Python 3.11 or later.

The [recorded run](sharp.log) includes the example at length three.
