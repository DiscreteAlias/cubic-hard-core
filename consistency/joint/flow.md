# Recovering the branching law from a joint response

Use unit activity on all finite induced cubic regions, with common pins reduced to deletions. Use the prescribed orders and the [physical state space](../physical/review/README.md#3-closure-stationarity-and-pressure) below the first edge.

**Theorem.** Failure of strong spatial mixing is equivalent to existence of a stationary law of score zero with the extra data and constraints below. At each state one has a joint occupation law $P$ and a consistent family $D$ of signed cylinder masses on the current rooted component. They determine the step probabilities by differences of vacancy scores. Every order at that star uses the same scores. Moving to a child conditions both data sets on the same event, with a centering, sign change and normalization for $D$.

In the forward direction we construct **one** such stationary obstruction. We do not claim every optimizer admits these particular signed marks. Only finite-dimensional signed masses are used, with no hypothesis on the total variation of an infinite signed measure.

Stationarity here means invariance of the **whole augmented state**, including its geometry, joint and signed masses, inherited labels and marked descendant tree, under the prescribed child kernel.

## Extra constraints

Use graph balls in the current component. Include its embedded geometry with root $v$ at the origin, and use the sublattice of $v$ as positive. For any event of positive probability put $S(E)=D(E)/P(E)$. The signed masses are consistent under marginalization and have total mass zero. At the root,

$$
S(v=1)-S(v=0)=1,\qquad S(v=0)=-p,\qquad p=P(v=1).
$$

At any site with neighbors fixed vacant, its vacant and occupied branches have equal masses for each of $P,D$, including after specifying other spins. Forbidden configurations have zero masses. For every local function increasing in the positive occupation bits and the negative vacancy bits, $D(f)\ge0$. The law $P$ and the marked tree are joint limits of actual rooted recursions. Thus any $k$ vacancies have joint probability at least $2^{-k}$.

For a subset $B$ of the present neighbors $N$ of $v$, put

$$
E_B=\{v=0,\ u=0\ (u\in B)\},\qquad
F(B)=S(E_B)-S(E_\varnothing).
$$

Then $F$ is nondecreasing, $F(\varnothing)=0$ and $F(N)=1$. For **any** $i\in N\setminus B$ put $p_{i|B}=P(i=1\mid E_B)$. The following increments are all nonnegative.

$$
a_{i|B}=F(B\cup\{i\})-F(B)
=p_{i|B}\,[S(E_B,i=0)-S(E_B,i=1)].
$$

For the ordered neighbors $u_1,\ldots,u_d$ take $B_i=\{u_1,\ldots,u_{i-1}\}$ and abbreviate the corresponding quantities by $a_i,p_i,E_i$. The $a_i$ sum to one and are the probabilities of taking the successive choices in this list as the next step. For any two remaining neighbors,

$$
a_{i|B}+a_{j|B\cup\{i\}}=a_{j|B}+a_{i|B\cup\{j\}} .
$$

This applies to every adjacent exchange. Stationarity uses the prescribed order. All permutations give simultaneous local constraints without changing the walk labels.

For a child cylinder event $H$, let $\widetilde H_i$ denote the event in parent coordinates after deleting $v$ and the sites of $B_i$. The child is centered at $u_i$. For $a_i>0$,

$$
P_i(H)=P(\widetilde H_i\mid E_i),\qquad
a_iD_i(H)=-p_i\frac{D(E_i\cap\widetilde H_i)-S(E_i)P(E_i\cap\widetilde H_i)}{P(E_i)}. \tag{1}
$$

The right side in the signed equation vanishes if $a_i=0$. Only sites in the child's component enter. Two routes can give different marginals at the same site when they condition on different events.

Here is a finite test that avoids division by a small flow. For any fixed rule on the discrete rooted geometry selecting a local cylinder event $H$ in the rooted component, stationarity requires

$$
\mathbb E D(H)
=-\mathbb E\sum_i p_i\frac{D(E_i\cap\widetilde H_i)-S(E_i)P(E_i\cap\widetilde H_i)}{P(E_i)}. \tag{2}
$$

This is linear in the signed entries for fixed joint probabilities and distribution of states. A radius-$r$ test on the left needs at most radius $r+1$ on the right. Other neighbor prefixes in (1) use only the conditional masses of their own remaining component. They need no inherited walk labels and impose no stationarity for those other orders.

## Proof

In a finite graph let log activities change with speed $+1$ on the root sublattice and $-1$ on the other. Let $C_G(v)$ be the derivative of the log odds at $v$. The [response identity](../physical/response.md#a-derivative-with-no-cancellation) gives

$$
C_G(v)=A_G(v)/p_G(v)=1+\sum_i p_i C_{G_i}(u_i),\qquad G_i=G-(\{v\}\cup B_i).
$$

This works in every order. The sign convention in $C_{G_i}(u_i)$ is centered anew at $u_i$. Thus $C\ge1$. Define $D$ in finite volume as the derivative of cylinder probabilities divided by $C_G(v)$. Include $1/C_G(v)$ as an extra mark.

The root normalization is exact. Conditioning on vacancies is precisely deletion, also when differentiating. The score difference for $i$ vacant versus occupied under $E_B$ is $C_{G-(\{v\}\cup B)}(i)/C_G(v)$. This proves the increment formula with total $1-1/C_G(v)$ in finite volume. The quotient rule gives (1) for these increments. A local flip in an allowed configuration multiplies the probability by the site activity, so its normalized derivative has an extra term of size at most $1/C_G(v)$. This term disappears at critical states, where the reciprocal mark is zero.

### Compactness of local responses

The finite occupation law is positively associated in the staggered order. One proof uses a heat bath chain in the transformed bits. At a positive site the probability of a one is $1/2$ when all adjacent negative vacancy bits are one and zero otherwise. At a negative site the probability of a vacancy is one if a positive neighbor is occupied and $1/2$ otherwise. Both rules are increasing. From a deterministic feasible configuration update every site cyclically with independent uniforms. Each output bit is increasing in the uniforms when the thresholds are taken in the increasing direction. Increasing functions of independent variables have nonnegative covariance by induction, using the one-variable identity with two independent copies and conditioning. A sweep preserves the Gibbs law, and sweeps can reach the empty configuration and then any independent set, with positive holding probability. Taking the finite-chain limit proves association. This applies after deletions too.

The derivative of an expectation is its covariance with the sum of transformed bits. Hence $D(f)\ge0$ for increasing $f$. For an event depending on sites $K$, the sum of their transformed bits plus or minus its indicator is increasing. Thus

$$
|D(H)|\le\sum_{y\in K} p_y(1-p_y)C_G(y)/C_G(v).
$$

These ratios are locally bounded. For adjacent $v,y$ write $q=p_{G-v}(y)$ and differentiate $p_G(y)=(1-p_G(v))q$. In the two local sign conventions this gives

$$
(1-p_G(y))C_G(y)=(1-q)C_{G-v}(y)+p_G(v)C_G(v).
$$

Taking $y$ first in the recursion gives $q C_{G-v}(y)\le C_G(v)$. Since $(1-q)/q+p_G(v)=(1-p_G(y))/q$, the ratio across one edge is at most $1/q\le33$. Indeed $y$ has at most five neighbors after removing $v$. In a graph ball of radius $r$ the bound is $33^r$. Thus signed masses on each fixed ball have a common finite bound. Using intrinsic distance avoids comparing nearby sites disconnected by deletions.

Now take the compact closure of these marked finite states by diagonal extraction over finite balls, cylinder masses and descendant depths. Component geometry after conditioning is local at every fixed intrinsic radius. At reciprocal mark zero the identities give the stated constraints. When $a_i>0$, the finite ratios $C_{G_i}(u_i)/C_G(v)$ tend to $a_i/p_i$. The child is critical too and (1) determines its signed marks continuously. When $a_i=0$ in the limit, the uniform bound on child cylinder masses proves the zero assertion in (1). Thus the transition with probabilities $a_i$ preserves the compact critical set and maps continuous test functions to continuous functions. A vanishing branch has vanishing contribution to every bounded test. Leaves cannot be critical.

### Producing a zero-score stationary law

If SSM fails, the maxima $M_n$ of $C$ over all rooted regions on at most $n$ sites grow without bound by the response criterion. The maxima exist since only the root component matters. A maximizing root has a child with $C_i\ge (M_n-1)/3$ by the six-child bound and $p_i\le1/2$. Start just after that edge with inherited walk marks. For sufficiently large $n$ its response is at least $M_n/4$. Take a subsequential limit of these starts.

For each fixed positive-probability path of $k$ steps from the limiting start, the finite response ratios give

$$
\prod_{j=0}^{k-1}a_{i_j}(x_j)\le 4\prod_{j=1}^{k} p(x_j).
$$

Indeed the responses telescope to the final response divided by the starting response. The final graph has at most $n$ sites. This estimate holds simultaneously at every fixed length in the limit. The finite increments before passing to the limit can sum to less than one, which does not affect the product identity.

Take logs, average over the limiting process, and shift the sum of $\log p$ by one time index. The mean of $H(a)+\log p$ over the first $k$ states is at least $-(\log4+\log 65)/k$. Average the state distributions over those times and pass to a weak limit. Continuity of the transition on test functions and telescoping give stationarity. The score is continuous including zero coordinates, so its integral is nonnegative. Projection to actual marked trees gives the opposite inequality by the [pressure theorem](../physical/stationary.md#exact-growth-rate). This gives equality. Equation (2) follows by applying stationarity to the corresponding signed mass.

Conversely, any such stationary law with score zero projects to an equality law on the physical state space. The pressure theorem then rules out SSM. This direction uses no input about divergent finite responses.

The construction permits testing signed and ordinary occupations together. Normalization is at the **current** site and the factor $a_i/p_i$ may exceed one. Applying a global maximizer's unit cap to every conditional response at every stationary state would need a separate argument.
