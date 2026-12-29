# Exactly which gate responses can be read from the inner ball?

Lunars Research · A general criterion and sharp pin counts

The earlier projection argument shows that suitable private contacts recover some fourth-shell events. Here is an if-and-only-if version. It covers partial assignments on the inner ball, vacant and occupied gates, and arbitrary dimension and radius. It uses only the local hard-core flip identities. No field dictionary enters the proof.

## 1. What the observations determine

Let $B=B_r$ be an $\ell^1$ ball in $\mathbb Z^d$, $W=L_r$ its last shell and $G=L_{r+1}$ its next shell. Call the members of $G$ gates. Write $N(g)\subseteq W$ for the inward neighbors of a gate and put
$$
 U(H)=\bigcup_{g\in H}N(g), \qquad F(V)=\{g\in G:N(g)\subseteq V\}.
$$
In fact the first two results only need $G$ independent and all its neighbors in the inner graph to belong to an independent set $W$.

At unit activity, a measure on $B\cup G$ satisfying the local flip identities at each inner site has a mass $m(H)$ for each exact occupied gate set $H$. Every compatible independent configuration in $B$ has this mass, since all its occupations can be flipped off. The function $m$ is nonnegative for a positive measure and may have either sign for a signed measure. This specification allows an arbitrary boundary weight on $G$ and makes no local assumption about sites in $G$. Equivalently one can use known, strictly positive site activities on $B$ and divide out their product on each occupied inner set.

**Proposition 1.** The inner marginal determines exactly the sums
$$
 M(T)=\sum_{H:U(H)=T}m(H).
$$
For each $V\subseteq W$, let $Z(V)$ be the mass of the configuration with $W\setminus V$ occupied, $V$ vacant and the rest of $B$ vacant. All are legal. Then
$$
 Z(V)=\sum_{T\subseteq V} M(T),\qquad
 M(T)=\sum_{V\subseteq T}(-1)^{|T|-|V|} Z(V).
$$
The second formula is subset inclusion-exclusion. Conversely every exact inner configuration receives a sum of the first form depending only on the vacancies of $W$. Thus different allocations inside the same set of gate configurations with a common union $T$ are indistinguishable.

This also characterizes the positive extension problem for the stated local specification. After checking equality across compatible interior configurations with the same shell, the inverted values must be nonnegative and must vanish whenever $U(F(T))\ne T$. These conditions suffice. Place the mass $M(T)$ on any one gate set with union $T$, for instance $F(T)$ when $U(F(T))=T$. The analogous signed condition drops nonnegativity. For signed measures required to vanish on positive null events, also require zero signed sum on each union with zero positive mass, and distribute proportionally within the others. The characterization is for a single added shell with arbitrary gate weights. Extending those weights through yet another unit-activity shell imposes further restrictions.

## 2. The criterion for a gate comparison

Fix any consistent spin assignment $E$ on a subset of $B$. Let $T_0$ be its occupied sites in $W$. On $G$, pin $A$ occupied and $J$ vacant, disjoint sets. Query $q\in G\setminus(A\cup J)$. Define
$$
 L=F(W\setminus T_0)\setminus J,\qquad S=A\cup\{q\}.
$$
Assume both branches are legal, so $S\subseteq L$. A contact of $s$ is **private in $L$** if it lies in $N(s)$ and no other gate of $L$ has it as an inward neighbor.

**Theorem 2.** Both branch masses are determined by the inner marginal for every measure of this form if and only if the following two conditions hold.

1. Each member of $S$ has a private contact in $L$.
2. For every $j\in J$, $N(j)$ contains a point outside $U(L)$.

For a fixed positive and signed pair of inner marginals admitting a positive extension with $m_P(H)>0$ for every $H$, the same conditions are necessary and sufficient for the **response itself** to be identical in all extensions respecting the inner flip identities. In the necessity direction the signed extension is allowed to vary subject to those identities and its prescribed marginal. Additional hypotheses such as all conditional response inequalities are separate constraints.

**Proof.** Let $C_E(T)$ be the number of compatible inner configurations satisfying $E$ when $T$ is blocked. It depends on $T$ alone. It is positive exactly when $T\cap T_0$ is empty, since all unpinned sites can be left vacant. A gate set $H$ contributes $C_E(U(H))m(H)$ to the occupied branch precisely when $H\subseteq L$ and $S\subseteq H$. Otherwise it contributes zero. The vacant branch uses $A\subseteq H$ and $q\notin H$.

Under condition 2, any gate set with the same union as a subset of $L$ avoids $J$. It also avoids gates blocked by $T_0$. Under condition 1 the presence of each $s\in S$ can be read from membership of its private contact in the union. Both branch indicators are therefore constant on each union class. Summing $C_E(T)M(T)$ over the appropriate classes recovers the two masses.

If a switch $s$ has no private contact, $L$ and $L\setminus\{s\}$ have the same union. If a forbidden gate $j$ has no contact outside $U(L)$, the same applies to $L$ and $L\cup\{j\}$. In either case $L$ belongs to the occupied branch while its partner does not. Their common inner factor is positive. Transferring signed weight between these exact gate sets preserves the entire inner marginal. The occupied branch changes, and the vacant branch either stays fixed or changes in the opposite direction. With both positive denominators fixed, the response must change. Strict positivity of an extension ensures that such a transfer can also respect absolute continuity. This proves necessity. ∎

The strict positivity assumption can be weakened to the existence of positive mass on the particular union used in the transfer. The fixed refit has a strictly positive extension on the gates because a vacant terminal shell is always allowed.

## 3. The exact minimum in every dimension

Let $d\ge2$, $r\ge1$ and let $s(x)$ denote the number of nonzero coordinates of $x\in W$. A contact $x\in N(q)$ has $2d-s(x)$ outward neighbors. Call $x$ usable when every outward neighbor $g\ne q$ of $x$ has another inward contact besides $x$.

**Theorem 3.** The minimum total number of other single-site pins in $B\cup G$ needed to identify a gate comparison at $q$ is
$$
 k(q)=\min_{x\in N(q)\ {\rm usable}}\big(2d-s(x)-1\big),
$$
with the empty minimum interpreted as impossibility. A minimum, when finite, is attained using only occupied pins in $W$.

**Proof.** By Theorem 2, $q$ must have some private $x$ in $L$. Each competing outward neighbor $g$ of $x$ must be removed by an occupied pin of $W$ or by a vacancy at $g$. In the latter case condition 2 still requires a contact different from $x$, because $x\in U(L)$. In the former case an occupied pin at $x$ would invalidate the query. Thus $x$ must be usable.

Two distinct outward neighbors of $x$ share no inward contact other than $x$. Indeed, write them $x+u,x+v$ for distinct outward signed coordinate vectors. If $v=-u$ their only common neighbor is $x$. Otherwise the only other common neighbor is $x+u+v$, on shell $r+2$. Thus one occupied pin cannot remove two competitors without blocking $q$. A gate vacancy removes at most one competitor as well. This gives the lower bound.

Conversely, choose one other inward contact of each competitor and occupy it. They are distinct, all in $W$ and none adjacent to $q$. They make $x$ private and no gate vacancy was needed. Apply Theorem 2 with $A=J=\varnothing$. ∎

In particular, for every $r\ge2$,
$$
 k(q)=2d-1-\min\{s(q),r\}.
$$
For an axial query the axial predecessor is usable because each competitor is nonaxial. For a nonaxial query with a coordinate of magnitude at least two, reduce that coordinate by one. This preserves the support size and gives a nonaxial predecessor, which is automatically usable. If all nonzero coordinates have magnitude one, each predecessor has $r\ge2$ nonzero coordinates. These choices maximize $s(x)$. When $r=1$ a nonaxial query has only axial predecessors, each competing with a gate having no other contact, and is unidentifiable under these rules.

This is a minimum for **identification of a single gate response**. Fewer observed pins may still give an inequality involving several sequentially conditioned responses. It is also a different question from the minimum number of pins to detect an actual violation.

## 4. Cubic application and two ways to count

At $d=3,r=3$, [identity.py](src/identity.py) compares the contact construction to enumeration of every occupied shell-three set up to the predicted optimum for each shape. The table counts sets up to all signed coordinate permutations, transforming the query too. Label counts include all orientations. The proof above permits other ways of pinning, while this table enumerates the specified occupied-shell tests.

| Sorted absolute query | Minimum | Classes with occupied pins in shell three | Labelled |
|---|---:|---:|---:|
| (2,1,1) | 2 | 3 | 96 |
| (3,1,0) | 3 | 3 | 96 |
| (2,2,0) | 3 | 3 | 96 |
| (4,0,0) | 4 | 1 | 6 |

For a direct check of recovery, let $E$ be the occupied third-shell pins making $x$ private. In the available graph the only outward neighbor of $x$ is $q$. Let $I$ be its available inward neighbors. In either measure the mass of $E,q=0$ equals
$$
 m(E,x=1)+\sum_{U\subseteq I}m(E,x=1,\ N_{\rm graph}(U)\setminus\{x\}\text{ vacant}).
$$
Here $m(\cdot)$ denotes event mass, and $N_{\rm graph}(U)$ is the union of all lattice neighbors of sites in $U$. For $x=1$ the gate is vacant. When $x=q=0$, partition according to exactly which sites $U$ in $I$ are occupied. Flip these sites off and $x$ on. This bijects that part with the displayed summand at unit activity. For $U=\varnothing$ the first term occurs again. Subtract from $m(E)$ to obtain the occupied gate branch. The right side is observable in the inner ball. This is much shorter than inversion over all $2^{38}$ vacancy sets.

The [direct count](src/count4.cpp) pins the gate in the 231-vertex transfer. The [other count](src/second.cpp) uses just inner events and the preceding formula. Their 200 free-root branch integers must agree. The direct transfer also gives occupied- and vacant-root versions from a root marginal. These last two versions impose one extra pin and are outside the minimum-pin table. See the [geometry log](proof/ident-geometry.log) and [rational response log](proof/ident.log).

## 5. Three pins are sharp for a single forced violation

**Corollary 4.** Keep the two radius-three refit marginals fixed. Under the inner flip identities with arbitrary gate weights, the smallest number of additional single-site pins anywhere in $B_4$ that can force a **specified gate response** to lie outside $[0,1]$ in every extension is three. A single query and its pins are chosen before the extension. Other comparisons are not imposed in this corollary.

**Upper bound.** Pin the three sites $(0,3,0)$ and $(1,1,\pm1)$ occupied. Keep the root free. For $x=(1,2,0)$ only $q=(2,2,0)$ remains as an available neighbor. Indeed the first pin blocks $(0,2,0)$ and $(1,3,0)$, and the other two block $(1,1,0)$ and $(1,2,\pm1)$. Equal-weight flips at $x$ imply the two branch masses at $q$ are $2P_1,P_0-P_1$ in vacant, occupied order, where $P_b=P(E,x=b)$, and likewise for $D$. Thus
$$
 R_q=\frac{P_0}{P_0-P_1}R_x.
$$
The [two integer transfers](proof/ident.log), case 8, give
$$
 1.12345093326117925775904<R_q<1.12345093326117925775905 .
$$
The other two minimum occupied-pin classes for the same query shape give 1.13234608305… and 1.17223183016… . The last comparison uses the more general inward-neighbor sum. All three classes of shape (3,1,0) pass.

**Lower bound.** By Theorem 3 only shape (2,1,1) can be identified with at most two pins. Its private contact must be of shape (1,1,1). Each of the two competing gates needs a pin. A gate vacancy cannot serve as either pin. Each alternative contact of a forbidden competitor has shape (2,1,0) and four outward neighbors. For the contact to lie outside $U(L)$ the other three neighbors would all need removal. The single remaining pin could remove them all only by occupying that contact, since two of those neighbors share no other inward contact. Such an occupation cannot remove the other competitor, whose only shared contact with the first one is the original (1,1,1) site. Thus both pins must occupy third-shell sites. They give the three cases 0–2 of the enumeration, with responses between 0.719 and 0.838.

As a second check, [lowpins.py](src/lowpins.py) takes every query shape and every assignment of zero, one or two other sites among the 128 remaining sites, including both gate polarities and the root. It explicitly searches for two gate configurations with identical contact unions and different membership in the occupied branch. The [census](proof/lowpins.log) gives 2,108,088 legal comparisons after restoring query orientations, 2,107,992 with a collision and 96 identified. In each collision Theorem 2 permits the signed response to be changed by an arbitrary amount while preserving the inner signed marginal and leaving the positive measure unchanged. Hence such a comparison alone cannot force a failure. This establishes the lower bound. ∎

The result concerns the specified radius-three point. It does not claim there is one extension satisfying every two-pin comparison at once. Nor does it count the number of observed spins needed to deduce that *some member of a longer conditional sequence* fails. Those are different quantifiers.
