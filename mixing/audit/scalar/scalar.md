# From the integer chord test to strong spatial mixing at 0.9784223

The [published scalar extension](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/mixing/extension/README.md) through **0.9784215** holds. A truncated linear correction gives **0.9784223** from the same direct certificate. Both conclusions assume the ordered-walk coverage and successful integer verification for the indicated direct bands. This note audits that implication. The large graph and certificate checks are separate.

The exact check runs with `python3 -B scalar.py`. Its output is in `scalar.log`. Each row below gives a uniform lower bound on the new nonempty-row slack, rounded down in units of $10^{-15}$.

| Direct $L$ | Direct $U$ | Through $V$ | Correction | Cells | Worst left index | Slack in $10^{-15}$ |
|---:|---:|---:|---|---:|---:|---:|
| 0.972 | 0.97770048 | 0.977722 | affine | 653 | 30 | 65,624,019 |
| 0.97770048 | 0.9782 | 0.9782215 | affine | 653 | 30 | 68,444,622 |
| 0.97770048 | 0.9784 | 0.9784215 | affine | 653 | 30 | 68,638,666 |
| 0.97770048 | 0.9784 | **0.9784223** | truncated | 652 | 270 | 9,873,426 |

## What the integer pass guarantees

Use the positive-band branch of [verify.cpp](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/mixing/verify.cpp), with only the permitted upper input increased as in the replay. Write $S=10^8$, $h=10^{-3}$, $\epsilon=10^{-6}$ and $D=3.74$. Each state has degree $d\le5$ with multiplicities. Its weight is the concave function

$$
H_i(t)=\min_k(D_{ik}+b_kt),\qquad |D_{ik}|\le4,\quad b_k=0.17(k-9),\quad 0\le k<32 .
$$

The zero slope gives $H_i\le4$. The leaf floors ensure $H_i(\log(1+\lambda))\ge\epsilon$ throughout $[L,U]$, since the minimizing endpoint for each slope is used.

Take $m\ge1$ children at a row. In the full case $B_k$ sums their intercepts. For a proper subset, summing all positive parts and subtracting their smallest value, including zeros, bounds the sum since at least one occurrence is omitted. Write $A_k=B_k$ for nonnegative slopes. For negative slopes the verifier adds a rounded upper bound on $b_k\log(L/U)$ to $B_k$, checked to lie in $[0,1]$. Thus $|A_k|\le21$ and $A_k\le20$ for $b_k\ge0$. Set

$$
p(t)=1-e^{-t},\qquad s_U(t)=\log\frac{U}{e^t-1},\qquad W_k(t)=p(t)(A_k+b_ks_U(t)).
$$

The full test covers $[\log(1+L/(1+U)^d),\log(1+U)]$ and the proper test substitutes $d-1$ for $d$. The grid rounds outwards. The parent hull computes the exact minimum at each grid point. Its strictly increasing secant slopes make successive minimizers move to lower indices as $t$ increases. On the child side any chosen line suffices.

The grid enclosures in the checker are directed. The degree-19 exponential tail is bounded by twice the next term on $[0,0.683]$. After reduction by powers of two the log series through degree 35 has absolute tail at most $2(1/3)^{37}/(37(1-1/9))$ per term in the reduction, with at most seven such errors summing to less than $10^{-13}$. The four corner tests include both signs of $s_U$. Hence the stored grid products divided by $S^2$ differ from $W_k$ by at most $2(21+D)/S<52/S$.

At every point in a cell at least one of the two selected $W_k$ has a chord below the chord of $H_i$ by at least $188/(8\cdot10^6)$. Indeed the integer padding divided by $S^2$ is $\epsilon+180h^2/8+52/S$. For the two stored chords, the own-endpoint slacks $m_0,m_1$ are nonnegative. If the opposite deficits $d_0,d_1$ are both positive, the covered fractional intervals overlap exactly when $m_0m_1\ge d_0d_1$. Otherwise one chord covers the cell. This is the crossing test, with products promoted to signed 128-bit. All products fit. Since $|P|,|F|<S$ for the two stored grid quantities, $|A_k|\le21$ and $|b_k|\le D$, each padded endpoint difference is below $4\cdot10^{17}$ in magnitude. Its square is below $2^{127}$. The endpoint errors interpolate with the same bound. In particular each selected $k$ has $W_k(z)\le H_i(z)\le4$ at its own endpoint $z$, even if its chord covers only part of the cell.

## Transfer to larger activities

For $\lambda\in[U,V]$, write $t=\log(1+\lambda e^{-s})$ where $s=\sum_j t_j$. Put $w=\log(1+U)$, $s'=\sum_j\min(t_j,w)$ and $\Delta=(V-U)/U$. The rational prechecks give

$$
U\left(\frac{1+U}{1+V}\right)^5>L,\qquad
\frac{V}{1+U/(1+V)^5}<U .
$$

Every nonroot child has odds between $U/(1+V)^5$ and $V$. Therefore a nonempty parent satisfies

$$
\frac{L}{(1+U)^m}\le\frac{U}{(1+V)^m}\le e^t-1\le\frac{V}{1+U/(1+V)^5}<U .
$$

It is uncapped and in the checked range, including for a proper subset where $m\le d-1$. The cap removes at most $5\log((1+V)/(1+U))$ from $s$. The first precheck and $\log(V/U)\le\Delta$ imply

$$
\log\frac{L}{e^t-1}\le s'\le s_U(t)+\Delta .
$$

Using one common slope for all children gives, for every $k$,

$$
p(t)\sum_j H_j(\min(t_j,w))\le p(t)(B_k+b_k s')\le W_k(t)+Dp(t)\Delta .
$$

For a negative slope the lower bound on $s'$ and the offset suffice, even with no $\Delta$ term.

Take a mesh cell $[x,x+h]$ and bounds $0<a\le p(x)\le p(x+h)\le b$, $Q\ge0$ with $(e^x-1)e^Q\ge V$. Then $s\le Q$. Since $s_U'=-1/p$, selection at $z$ gives $A_k+b_ks_U(t)\le(4+Dh)/a$ across the whole cell. Also

$$
W_k''=-(1-p)\big(A_k+b_k(s_U+1/p)\big)\ge-C,\qquad
C=(1-a)\min\left(G,\frac{4+(1+h)D}{a}\right).
$$

For the published check take $G=21+D(4+1/a)$. For the sharper result take $G=\max(21,20+D(Q+1/a))$. Indeed $s_U\le Q$, the negative slopes cost at most 21 since $s_U+1/p>0$ on the checked grid, and nonnegative slopes have no offset. The minimum uses two bounds on the same selected line. Convexity of $W_k(t)+Ct^2/2$ bounds $W_k$ by its chord plus $Ch^2/8$. Concavity puts $H_i$ above its chord.

Now set $J_i(t)=H_i(\min(t,w))+10^{-6}g(t)$. For the published argument take $g(t)=51.1t+3.15$. For the stronger result take $g(t)=46\min(t,0.45)$. With $T=0.45$, the excess of the parent over the weighted children, in units of $10^{-6}$, is bounded below by

$$
\frac{188-C}{8}-10^6Db\Delta+
\begin{cases}
51.1(x-bQ)+3.15(1-5b) & \text{affine},\\
46(\min(x,T)-b\min(Q,5T)) & \text{truncated}.
\end{cases}
$$

The second line uses both $\sum_j\min(t_j,T)\le s$ and $\sum_j\min(t_j,T)\le5T$. Every leaf uses the checked value $H_i(w)$ and a nonnegative correction.

The independent code uses $(1+z/n)^n\le e^z\le(1-z/n)^{-n}$ for $0\le z<n$, with $n=2^{48}$. It rounds each of 48 squarings outwards on a denominator of $10^{32}$. A search in multiples of $10^{-8}$ produces $Q$ and checks its defining inequality by lower bounds alone. The code also checks the lower message limit against $0.030$ for the published tests and $0.031$ for the sharper one, and $w<0.683$. It checks every cell up to left index 682. Only cells used by a direct row need the chord implication.

## Uniform strong spatial mixing

A short argument handles the cap without assuming $J_i$ concave. First $H_i\ge\epsilon$ on the direct interval of state degree $d$. At the upper endpoint this is the leaf check. At the lower endpoint apply the full-row inequality at $\lambda=L$ with all $d$ child messages equal to $w$, where all their weights are positive. This inequality follows from the same chord argument with the coarser bound $C\le180$ using $p\ge0.029$ and $s_U\le4$. For $d=0$ use the two leaf endpoints. Concavity fills the interval.

For the extension a state of degree $d$ has messages in

$$
I_d=[\log(1+U/(1+V)^d),\log(1+V)].
$$

The cap maps $I_d$ into the direct interval by the first precheck. Thus $\epsilon\le J_i<5$ everywhere on $I_d$. These intervals are preserved by linear interpolation at a cut and by upward recursion with any allowed omissions. The scalar row proof applies throughout this interpolation. For the stronger result set $\eta=9\cdot10^{-9}$ and $\rho=1-\eta/5$. Since $|\partial t/\partial t_j|=p(t)$, the slack bound implies

$$
\frac{|\dot t|}{J_i(t)}
\le\frac{p(t)\sum_j J_j(t_j)}{J_i(t)}
\max_j\frac{|\dot t_j|}{J_j(t_j)}
\le\rho\max_j\frac{|\dot t_j|}{J_j(t_j)} .
$$

For two feasible pin assignments $\sigma,\tau$ on the same pin set, let $r$ be the original graph distance to their disagreement set. Delete all pins and the neighbors of occupied pins. Through distance $r-2$ the reduced graphs agree. A common forced query has zero difference. Otherwise for $r\ge3$ use identical orders and interpolate the corresponding depth-$r-2$ messages. Their absolute derivatives are at most one. Earlier leaves are constant. There are $r-3$ nonroot contractions, followed by at most six root inputs, each with root probability derivative at most $p(1-p)\le1/4$. Integration gives

$$
|\Pr_\sigma(X_v=1)-\Pr_\tau(X_v=1)|
\le \min(1,7.5\cdot10^6\,\rho^{r-3}).
$$

Use the trivial bound for nearby disagreements. Disconnected changes have no effect. This argument also applies to the published correction with $\eta=6\cdot10^{-8}$.

The [actual-path alternative](https://github.com/DiscreteAlias/cubic-hard-core/blob/53be0a564c1b22cb5048d29b763f94b934a831ed/consistency/physical/response.md) used in the published proof is valid as well. Iterating the weighted inequality bounds the sum of products of actual parent probabilities at each level by a constant times $\rho^k$. Differentiating in one site's log activity adds an endpoint probability factor at most one and can contribute only at depths at least its distance. The resulting geometric tail bounds the absolute covariance. Switching one pin divides this covariance by $p_w(1-p_w)$, uniformly positive on the extension since $U/((1+V)^6+U)\le p_w\le V/(1+V)$. Other pins are fixed during each switch. Turn occupied disagreements off first, then turn the second assignment's occupied disagreements on. Feasibility is preserved and the polynomial lattice volume absorbs the sum of the exponential tails.

Combining the overlapping bands with the earlier direct checks proves the stated interval from zero, without a monotonicity assumption. The improved endpoint is a sufficient bound. It gives no conclusion at activity one.
