# Recovering fourth-shell responses from third-shell data

> Restore the tables before running the shell commands below. The [replay guide](../../VERIFICATION.md) gives commands that run from a fresh checkout.

Lunars Research · Research note · 28 December 2026 · Cubic hard-core model at unit activity

## Result

**Theorem 1 (a finite family obstruction).** Let the positive law on the radius-three ball be any convex combination of the ten component laws in Table 1. Let the signed law on that ball be any real linear combination of the same ten. The coefficients may vary independently. Even a zero probability weight may have a nonzero signed coefficient. Suppose the two laws extend to a common hard-core specification with unit weights on the first four shells and at the origin, as detailed below. If the response lies in $[0,1]$ on the 49 comparisons in [rows.json](rows.json), the unpinned root response satisfies

$$
 R_o < 0.99841 .
$$

Thus no normalized pair with $R_o=1$ in this entire family passes those tests. The 49 include four ordinary comparisons and 45 fourth-shell comparisons identified from radius-three data. The largest uses 50 other pins. The original ten-pin test at radius three does not include these fourth-shell tests. This is a certificate against one family of representations. Feasibility in a larger family and strong spatial mixing on the cubic lattice at activity one remain open here.

At the **specific positive weights** of the ten-pin refit, the [nine tests](nine.json) in Theorem 2 below are enough to force $R_o\le0$ using only nonnegativity. For the **specific pair** at the refit, a single fourth-shell test with just four pins gives $R>2.61$. The proof of this last statement fits in a few lines.

## 1. Specification and normalization

Write $L_j=\{u\in\mathbb Z^3:\|u\|_1=j\}$ and $B_j=\bigcup_{h=0}^j L_h$. Edges have lattice distance one. An independent set encodes the occupied sites. $P$ is a probability law, $D$ a signed law. Write $S(F)=D(F)/P(F)$ for an event of positive mass. For the two branches of the query define

$$
 R_q(E)=(-1)^{\|q\|_1}\big[S(E,q=1)-S(E,q=0)\big].
$$

We require positive masses in both branches of a comparison. For an extension, both measures obey the same linear local specifications. Equivalent for our calculations, the mass of a complete independent configuration on $B_4$ is a function of just its occupied set on $L_4$, with one such function for $P$ and one for $D$. The function for $P$ is nonnegative. This formulation includes arbitrary boundary weights, shared mixtures and signed changes in exterior weights. It follows by flipping eligible interior sites one by one at activity one. Missing exterior sites can be enforced vacant. The proof only needs the equal-weight flips inside $B_4$ and the stated tests.

The component laws $p_i$ are probability laws on $B_5$ restricted to $B_3$. All activities through shell four are one. The five entries below are activities on $L_5$ by decreasing sorted absolute coordinate type. Each law is invariant under all 48 signed permutations. Their mixture is the given form of the marginal. The extension beyond shell three need not use these components.

**Table 1. Terminal activities** (indices from the 51-field dictionary)

| $i$ | 500 | 410 | 320 | 311 | 221 |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1/2 | 1 | 1/16 |
| 1 | 1 | 1 | 1/4 | 1 | 0 |
| 2 | 1 | 1 | 1/2 | 1 | 1/8 |
| 3 | 1 | 1 | 19/28 | 1 | 1/17 |
| 4 | 0 | 0 | 1 | 1 | 0 |
| 5 | 1 | 1 | 1/2 | 1 | 0 |
| 6 | 1 | 1 | 1/2 | 1 | 1/32 |
| 7 | 0 | 1 | 1 | 1 | 0 |
| 8 | 1 | 1 | 13/34 | 1 | 0 |
| 37 | 1 | 0 | 1 | 1 | 0 |

Let $P=\sum w_i p_i$ and $D=\sum d_i p_i$ on $B_3$, with $w\ge0$, $\sum w_i=1$. The special point uses columns six and seven of [fields.txt](fields.txt). At this point two stars are solved from $\sum_i d_i=D(o=1)=P(o=1)$. Hence $S(o=1)=1$ and $S(o=0)=0$. The family proof only uses the nonnegative probability weights, their sum and the indicated spans.

## 2. A four-pin witness and a one-pin warning

Pin $(2,\pm1,0)$ and $(2,0,\pm1)$ occupied. Let $x=(3,0,0)$, $y=(4,0,0)$. Each neighbor of $x$ except $y$ is blocked. In either measure the masses of $(x,y)=(0,0)$ and $(1,0)$ agree by flipping $x$. The state $(1,1)$ is illegal. If $P_j,D_j$ are the branch masses at $x$, then the branches $y=0,1$ have masses $(2P_1,P_0-P_1)$ and $(2D_1,D_0-D_1)$ respectively. Consequently

$$
 R_y=\frac{P_0}{P_0-P_1}R_x,\qquad
 R_y\le1\ \Longrightarrow\ R_x\le 1-P_1/P_0.
$$

The root is free. The [integer check](leaf.log) gives $R_x=0.164019459511252555\ldots$, while $1-P_1/P_0=0.062751291283753118\ldots$. It follows that

$$
 2.613802141052015105 < R_y < 2.613802141052015106 .
$$

This is intrinsic to the two radius-three marginals. Changing the representation of their exterior cannot repair it. The occupied and vacant root versions also fail. A direct count pinning $y$ and a separate count pinning $x$ give the same identities field by field.

**Several available neighbors.** Let $x$ be a unit-activity site with $k$ available neighbors $y_j$ after conditioning on $E$. Starting at $E,x=0$, successively pin $y_j=0$. Let $a_j$ be the conditional probability of $y_j=1$ at step $j$. A forced vacancy contributes zero. All-vacant neighbors allow the flip to $x=1$. Telescoping the positive probabilities and the conditional signed scores gives

$$
 P_1/P_0=\prod_j(1-a_j),\qquad R_x=\sum_j a_j R_{y_j}(E,x=0,y_1=\cdots=y_{j-1}=0).
$$

The signs agree because all neighbors have opposite parity. For an upper bound $C\ge0$ on those neighbor responses, arithmetic–geometric mean gives

$$
 R_x\le C k\left[1-(P_1/P_0)^{1/k}\right].
$$

The telescoping follows the standard hard-core recursion, as in [Weitz, 2006, pp. 6–7](https://web.stanford.edu/~montanar/TEACHING/Stat375/papers/weitz2.pdf). The application here is a consistency test on the observable pair of measures.

With **only** $(2,1,0)$ occupied, $k=4$ and $R_x>0.3034743319$ at the refit, whereas the right side for $C=1$ is below $0.3032007917$. Every ordering requires some fourth-shell response above $1.0009021751$. The single pin refers to the observed event. The telescoping comparisons can have up to five other pins. The checker uses rational powers after clearing the fourth root.

## 3. Recovering an entire family of hidden events

Call a site of $L_4$ a gate and write $N_j(h)$ for its neighbors on $L_j$. For a set $V$ of vacancies on $L_3$, fix every site of $B_2$ vacant and occupy $L_3\setminus V$. The available gates are
$$
 F(V)=\{h\in L_4:N_3(h)\subseteq V\}.
$$
Write $m(H)$ for the mass of a single compatible configuration on $B_4$ with exact occupied gate set $H$. For either measure, the observed configuration has mass
$$
 Z(V)=\sum_{H\subseteq F(V)}m(H).
$$
The same equation works after summing the interior and dividing by the known positive number of compatible interior configurations.

Let $S$ be a set of switchable gates and $K$ a disjoint set left free. For $T$ a set of gates put $V(T)=\bigcup_{h\in T}N_3(h)$. We check two properties.

1. $F(V(S\cup K))=S\cup K$.
2. Each $h\in S$ has a contact in $N_3(h)$ outside $V((S\cup K)\setminus\{h\})$.

For every $U\subseteq S$ these imply $F(V(U\cup K))=U\cup K$. Indeed removing switches cannot open extra gates, and each omitted switch loses a private contact. Möbius inversion now identifies
$$
 M(U,K)=\sum_{J\subseteq K}m(U\cup J)
       =\sum_{T\subseteq U}(-1)^{|U|-|T|}Z(V(T\cup K)).
$$
In particular this number is fixed even if the exterior realization is changed.

For the row $(S,K,q)$, take $V=V(S\cup K)$ and prescribe the entire third shell accordingly. Pin $S\setminus\{q\}$ occupied. Query $q\in S$, keeping $B_2$ free. The two branch masses, up to the same positive interior factor, are $M(S,K)$ and $M(S\setminus\{q\},K)$. All gates are even. The number of other pins is $38+|S|-1$. The variables $K$ are summed out. Both branches are positive at every component.

**Exact columns.** Let $a_i(t)$ be terminal activities and $Z_i$ the field partition count with numerator and denominator weights for occupation and vacancy. Write $b_i(t)$ for the denominator in lowest terms. For an exact gate set $H$, the component value of $m(H)$ is
$$
 \frac{\prod_{t\in L_5} b_i(t)(1+a_i(t))}{Z_i}
 \prod_{t\in \cup_{h\in H}N_5(h)} (1+a_i(t))^{-1}.
$$
A terminal shared by several gates is counted just once. The fifth shell is independent given the fourth. [events.py](events.py) computes the finite sum over $K$ for each event, with exact fractions.

## 4. A nine-row obstruction at fixed positive weights

**Theorem 2.** Keep $w$ fixed at the refit and allow all real $d$ on the ten fields. If all nine gate responses in [nine.json](nine.json) are nonnegative, then $R_o\le0$. If also $R_o\ge0$, all nine vanish and $D$ is proportional to $P$ on $B_3$.

For a comparison let $a,b$ be the component mass vectors in the positive and negative branch order of the signed response. Define $f=a/(a\cdot w)-b/(b\cdot w)$. Then $R=f\cdot d$. The [exact solve](fixed.py) verifies that $-f_o=\sum_{j=1}^9 c_j f_j$ with every $c_j>0$. It solves nine coordinates and checks all ten. The nine functionals have rank nine, and each annihilates $w$. This proves both assertions. [Coefficient intervals](fixed.log) give the scale.

## 5. Proof of Theorem 1 with variable positive weights

For each of the 49 rows use $a,b$ as above. Take the occupied branch first for even queries, the vacant branch first for odd ones. The four ordinary rows have free root. Two are unconditioned queries at $(0,0,2)$ and $(0,1,1)$. The other two are the eight-pin row A and the ten-pin row T1 defined explicitly in [branches.py](branches.py). The counters enumerate both branches and the unconditional data independently. Table 1 fixes the field order. Divide each of $a,b$ separately by its own arithmetic mean over fields. This leaves the scores unchanged.

Use the 45 coordinates $m_{ij}=d_iw_j-d_jw_i$ for $i<j$ and set
$$
 h_{ij}=a_i b_j-a_j b_i,\qquad g_{ij}=(a_i b_j+a_j b_i)/2,\qquad
 Q_g(w)=\sum_{i,j}g_{ij}w_iw_j.
$$
The response is $h\cdot m/Q_g(w)$. Every test therefore gives $0\le h\cdot m\le Q_g(w)$. Let $r,z$ be the root analogues of $h,g$.

**Bounding the effect of rounding.** Stack the 49 rows $h$ into $H$. The checker verifies that the supplied rational left inverse approximation $L$ satisfies
$$
 \|L\|_\infty<10^6,\qquad \|\mathrm{Id}-LH\|_\infty<1/2
$$
in maximum absolute row sum. Every normalized entry of $a,b$ is at most ten. Thus $\|Hm\|_\infty\le100$ and $\|m\|_\infty\le 2\cdot10^8$. This step uses both sides of each tested comparison.

**Cubic certificate.** Multiplying each inequality by $w_k\ge0$ allows the exact cancellation relations
$$
 m_{ij} w_k-m_{ik} w_j+m_{jk} w_i=0,\quad i<j<k.
$$
These relations follow by expansion. They are the reason to work in degree three. For a row $j$ let $\sigma_j=+1$ select its upper bound and $-1$ its lower bound. The [certificate](dual.json) has a common denominator $10^{36}$, 341 positive multipliers $y_{kt}$ indexed by field and test, 120 signed coefficients on the cancellation relations, and the matrix $L$. JSON indices are zero-based and the last field position means field 37.

The checker multiplies out $\sum_{k,t}y_{kt} w_k \sigma_t (h_t\cdot m)$ plus the signed multiple of the exact zero relations. Every coefficient differs from that of $(\sum w_k)r\cdot m$ by less than $10^{-30}$, including all rational rounding errors. Consequently
$$
 r\cdot m\ \le\ \sum_{k,t:\sigma_t=+1}y_{kt}w_k Q_{g_t}(w)
       +45(2\cdot10^8)10^{-30}(\textstyle\sum w_i)^3 .
$$
In the actual comparison the checker uses the slightly tighter measured residual including all allowances. It expands the right side over **ordered** triples and then groups identical monomials, retaining the multiplicity of off-diagonal products. Comparing each of the 220 coefficients to that in $(\sum w_k)Q_z(w)$ gives a maximum ratio below $0.998409344120371$. All monomials in $w$ are nonnegative. $Q_z(w)>0$. This proves the result. [verify.py](verify.py) uses integers and rational numbers throughout, with one unit of rounding allowance at scale $10^{36}$ for each converted coefficient.

The search used a linear relaxation in antisymmetric variables followed by multiplication by the probability weights and the displayed cancellation identities. Floating-point optimization selected the rows and multipliers. Neither optimality nor the numerical solver is assumed by the proof.

## 6. A distinct test for deterministic domains

Keep only the positive marginal. Fix all third-shell sites occupied except $x=(3,0,0)$, $y=(0,2,1)$ and $z=(0,1,2)$. Fix $z$ vacant. Vary the vacancies at $x,y$. The only gates that can open are $(4,0,0)$ and $(0,2,2)$ respectively. Their outer neighbor sets are disjoint. The second shell stays blocked, so the interior factor is 65 for all four cells.

Let $p_{st}$ be the four joint masses with $s,t$ the vacancy indicators. At the refit
$$
 0.9996387903158113660 < p_{00}p_{11}/(p_{01}p_{10}) < 0.9996387903158113661.
$$
In fact **every mixture with positive total weight on each of the two groups** $\{4,7,37\}$ and $\{0,1,2,3,5,6,8\}$ violates this inequality's required lower bound of one for a deterministic bipartite hard-core domain. Reweight the fields by their positive all-gates-vacant factors. If $C_i,D_i'$ denote the two products of terminal vacancy probabilities, the determinant has the sign of their covariance. In the first group $C_i>1/32$ and $D_i'=1/4$. In the second $C_i=1/32$ and $D_i'>1/4$. Subtract these constants. The pointwise product now vanishes while each mean is strictly positive. The covariance is negative.

In the usual bipartite order, use occupancy on even sites and vacancy on odd sites. Each edge factor enforces a coordinate inequality, and the allowed states are closed under meet and join. Product vertex weights give the lattice condition, preserved by pinning. Positive association by the FKG theorem then gives nonnegative covariance for these two vacancy indicators. This argument applies to a fixed graph and deterministic boundary or limits retaining the inequality. Arbitrary mixtures of such fields need not preserve association. The projection proof in Sections 2–5 makes no FKG assumption.

## 7. Replay and scope

Run from this directory with Python 3.11 or later, with assertions enabled. The fast path has no scientific-package dependency.

~~~sh
bash check.sh
bash check.sh recount
~~~

The first command checks the saved integers, projections, coefficients and inequalities. The second also needs a C++17 compiler and GMP. It regenerates the relevant counts using a vertex-frontier transfer on 231 sites and a separate diagonal two-half transfer. Their 80 essential counts are compared. The four-pin check uses one count with the neighboring gate pinned and the other with the tip pinned. The multi-neighbor check uses occupied-site marginals. No routine in this archive enumerates the full ten-pin profile. The profile and its disjoint coverage require separate sweep evidence.

The restriction to ten fields is substantive. The nine-test identity, the 49-test bound, the four-pin leaf obstruction and the determinant obstruction have different hypotheses. No conclusion about all 51 fields, arbitrary signed marginals, uniqueness, strong spatial mixing or literature priority follows here.
