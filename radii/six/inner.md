# Distance six with omissions on the first two shells

This note uses the notation and finite counting methods in [the distance-five proof](../five/README.md). Put $d=365326397/10^9$. At distance six we maximize the difference between the root probabilities with $S_6$ occupied and with $S_6$ vacant. Filling the boundary and $S_5$ can only increase this difference. For fixed inner masks, let $M$ denote the omitted sites of $S_3$, $D$ the omitted sites of $S_4$, and $H=S_4\setminus D$. Write $p_4(M,D)$ and $p_5(M,D)$ for the corresponding endpoint probabilities with $S_5$ absent or present. Use $p_4(M)$ for $p_4(M,\varnothing)$.

**Claim.** If a site of $S_1\cup S_2$ is absent, then $p_4(M,D)-p_5(M,D)\le d$ for every $M,D$.

The proof has two parts. The first reduces the possibilities for the two innermost masks. The second proves the bound for the remaining non-full choices. The only external numerical inequalities are the uniform fourth-shell tilt constants proved in [the fourth-shell loss certificate](README.md). That certificate also checks the full-ball gap exceeds $d$.

## Part I. An inner filter

Since $p_4(M,D)\le p_4(M)$ and $p_5(M,D)\ge p_3(M)$ by bipartite monotonicity, the distance-five objective gives an upper bound. First use $p_2-p_3(\varnothing)$. Exactly 10,668 labeled choices pass the strict test $>d$, forming 348 symmetry orbits.

Apply the polynomial lower bound for $p_3(M)$ from the distance-five certificate. It still works since $p_2-d<1/9$ for every passing case. We use two upper bounds for $p_4(M)$. One is the covariance bound from that certificate. The other is a product of local conditional probabilities, derived next.

Remove the origin and $S_1$ and call the law on the remaining graph $\nu$. For each $A$ contained in the retained first shell let $T_A$ be the retained second-shell neighbors of $A$. By summing over occupied first-shell sets,
$$
1/p_4(M)=1+\sum_A \nu(T_A\text{ vacant}).
$$
Apply the chain rule to each event, listing the second-shell axes first and then the other sites, lexicographically within each group. When processing $v$, let $P$ consist of the absent second-shell sites, the earlier sites of $T_A$, and $v$ itself. For a lower bound on its conditional vacancy, delete all third-shell sites except its retained neighbors $G$. This can only decrease an even-site vacancy probability. In the resulting graph the conditional vacancy probability is $t(G)=z(G)/(1+z(G))$, where
$$
z(G)=\sum_{J\subseteq G}2^{-|N_2(J)\setminus P|-|N_4(J)|}.
$$
Here $N_i$ means the neighbors in $S_i$. This follows by summing over occupied $J$ with $v$ vacant. Occupying $v$ forces $J$ empty.

For $i$ adjacent to $v$ set $d_{v,i}=\max_{G\not\ni i}(1-t(G)/t(G\cup\{i\}))$, taking $G$ among the other third-shell neighbors. The numbers depend on $A$ and the order. Let $W_A$ be the product of the local $t$ values with no third-shell omissions. Successive deletions and the inequality $\prod(1-d_i)\ge1-\sum d_i$ give
$$
1/p_4(M)\ge 1+\sum_A W_A\left(1-\sum_{i\in M}\sum_{v\in T_A}d_{v,i}\right).
$$
The code rounds each product $W_A$ down before subtracting losses rounded up. This remains valid even when the parenthesis is negative, since the underlying product is nonnegative. As with the covariance method, subdivide intervals for the sum of the per-site losses, bounding $p_4$ at the right endpoint and using a nonnegative multiplier on the lower endpoint. Any uncertified interval causes that test to retain the whole cardinality for a later pass.

The local test leaves 13 orbits. The covariance test leaves five. For the single omission $(-1,-1,0)$ on $S_2$, the only additional case, split the unresolved cardinalities 5 through 10 by shape $(300,210,111)$ and, among the latter two shapes, whether the omitted site is adjacent. A shape lists absolute coordinates in decreasing order. Apply the same estimates with fixed cardinalities in each class. In particular each selected marker has established numbers of incident pairs and triples of each class combination, so the cheapest-coefficient estimate applies separately to each combination. This eliminates the additional case.

Each remaining inner mask is specified by $(f,g)$, where $f=1$ deletes $(-1,0,0)$ and $g=1$ deletes $(-2,0,0)$. A third-shell marker is active if it has at least one retained second-shell neighbor. An inactive marker may be counted as deleted in an upper bound for $p_4$ and has no effect on $p_3$. The only possibilities that could still exceed $d$ are as follows.

| $(f,g)$ | Number of missing active markers |
|---|---|
| $(0,0)$ | 0 to 16 |
| $(0,1)$ | 0 to 12 |
| $(1,0)$ | 0 to 9 |
| $(1,1)$ | 0 to 7 |

## Part II. The three non-full cases

We now bound $p_5(M,D)$ from below, using a comparison that also pays for the effect of $D$. The estimates hold for every set in each of the last three rows, including no third-shell deletions.

### The third-shell classes and a fourth-shell loss

Partition the third shell by shape and first coordinate $x$.

| Index | Shape | Condition |
|---|---|---|
| 0 | 300 | $x\ge0$ |
| 1 | 210 | $x\ge0$ |
| 2 | 111 | $x\ge0$ |
| 3 | 300 | $x<0$ |
| 4 | 210 | $x=-1$ |
| 5 | 111 | $x<0$ |
| 6 | 210 | $x=-2$ |

Let $c$ be the class counts of missing active markers and $n$ the class sizes among all active markers. Assign nonnegative slopes $s_i$ to markers, constant on classes. The code chooses the minimum rounded-down single-deletion increase in $p_3$ within a class, sets the class 3 slope to zero and, when $f=1$, sets class 6 to $0.0015$. These are choices for the verification. No assumption about the signs of higher differences is needed.

Suppose $p_4(M,D)>0.38$. Otherwise $p_5(M,D)\ge1/65$ by comparison with the six-neighbor star, giving the claim immediately. We use the universal tilt inequality in [the fourth-shell loss certificate](README.md), restricted to retained inner sites. For a retained $i\in S_3$ let $F_i$ be its retained second-shell neighbors. That inequality gives the following lower bound for the decrease of $p_4$ per deleted incidence $(i,k)$ where $k\in D$ is adjacent to $i$,
$$
(0.38)^2 b_i\sum_{A:T_A\cap F_i\ne\varnothing}
\frac{2^{-|T_A\cup F_i|}}4 .
$$
The minimum incidence multipliers $b_i$ are $270,441,879$ divided by $10^4$ in shape order $300,210,111$. Indeed $\nu(T_A\text{ vacant})\ge2^{-|T_A|}$ since all conditioned vacancies are at least $1/2$. The tilt bound has the further factor $2^{-|F_i\setminus T_A|}$ and an integral. Its conditional upper vacancy constants are at most $5/8$, so for a nonempty intersection the integrand is at least $3/(3+5e^{0.92t})$. This function is convex on $[0,1]$, and its midpoint value exceeds $1/4$ since $e^{0.46}<e^{1/2}<9/5$. Thus the integral is at least $1/4$. The code checks the displayed contribution is at least $s_i/65$ for each marker. Consequently
$$
p_4(M,D)\le p_4(M)-\sum_{i\notin M}s_i |N_4(i)\cap D|/65.
$$

### An independent coverage process

Let $K$ be the occupied sites of $H$ under the fifth-shell law. Conditioning on $K$ leaves the third-shell graph with markers $M\cup N_3(K)$ deleted, since the remaining fifth-shell sites decouple. Hence
$$
p_5(M,D)=\mathbb E[p_3(M\cup N_3(K))].
$$
Under any feasible assignments to earlier fourth-shell sites, each next fourth-shell site has conditional occupation probability at least $1/65$. Indeed map each configuration with that site vacant to one with the site occupied by clearing its at most six neighbors. Each image has at most $2^6$ preimages, and no earlier fourth-shell assignment changes. Sequential common uniforms therefore couple $K$ above a subset of $H$ chosen with independent probability $1/65$ per site. By monotonicity we can use this independent subset instead of $K$ for a lower bound.

For each original count vector $c$ in the range of Part I, choose a target $q(c)\ge p_4(M)-d$. The code uses the minimum of the $p_2$, local and covariance bounds on $p_4$ minus $d$, maximizing losses separately within each class. For $(0,1)$ with at least three class 6 deletions, it also evaluates a covariance bound after deleting the inactive marker and the specified class 6 subset first. The largest bound over placements is valid uniformly.

Let $T=0.078$ when $f=0$ and $T=0.091$ when $f=1$. The verifier checks $q(c)\le T$. For each $c$ it finds $r(c)\le q(c)$ such that, for every additional set of missing active markers $L$,
$$
p_3(M\cup L)\ge \min\left(T,r(c)+\sum_{i\in L\setminus M}s_i\right).
$$
This is proved numerically by the exact polynomial certificate below. First we explain how the targets $r(c)$ are selected.

For the independent subset of $H$, let $Y$ be the sum of slopes of newly covered markers. Define $G(c)=\sum_{i\notin M}s_i(1-(64/65)^{|N_4(i)|})$. Removing any potential covering site reduces its neighbors' coverage probabilities by at most $1/65$. Thus
$$
\mathbb E Y\ge G(c)-\sum_{i\notin M}s_i |N_4(i)\cap D|/65.
$$
To bound the overshoot, let $B_k$ for $k\in S_4$ be independent Bernoulli variables of parameter $1/65$, including at deleted sites, and put
$$
Z=\sum_{k\in S_4}B_k\sum_{i\in N_3(k)}s_i.
$$
Use the same draws on $H$. Then $Z\ge Y$ by counting even repeated incidences. With $E(u)=\mathbb E[(Z-u)_+]$, it suffices to choose either $r(c)=q(c)$ or
$$
r(c)+G(c)-E(T-r(c))\ge q(c).
$$
In the former case monotonicity alone gives $p_5(M,D)\ge q(c)$. In the latter, taking expectations of the clipped bound proves $p_5(M,D)$ is at least $q(c)$ minus the incidence sum. The fourth-shell loss bound cancels precisely this sum, proving the claim. The verifier rounds each increment of $Z$ upward to a multiple of $10^{-4}$, convolves the independent distributions with each probability rounded up at scale $10^{12}$, and rounds the overshoot threshold down. It verifies the final inequality with these outward bounds.

### Certifying the clipped bounds

For each count vector $b\le n$ the program computes a required lower bound $R(b)$ in componentwise increasing order. Start at zero and take the maximum of $r(b)$ when applicable and every available predecessor contribution $\min(T,R(b-e_j)+s_j)$, writing $s_j$ for the common slope of class $j$. Induction gives all the required clipped bounds for any starting vector $c\le b$. If a predecessor bound already suffices, monotonicity proves the new bound by removing a missing marker from the appropriate class of the deletion set. If $p_3(\varnothing)>R(b)$, monotonicity again suffices. In all other cases the verifier applies the polynomial bound for $F_{R(b)}$ with class-specific pair and triple counts exactly as in Part I. Since $R(b)\le0.091<1/9$, every potentially negative coefficient is covered.

| $(f,g)$ | Count vectors | Direct polynomial tests |
|---|---:|---:|
| $(0,1)$ | 63,750 | 35,812 |
| $(1,0)$ | 127,500 | 10,626 |
| $(1,1)$ | 63,750 | 6,544 |

### Reproduction

The two programs require no input. Their outputs are included for comparison. The tilt constants used above are justified separately by [the fourth-shell loss certificate](README.md), which must also be verified to check the entire argument.

```sh
g++ -O3 -std=c++17 -Wall -Wextra -ftrapv verify_r6_inner.cpp -o verify_r6_inner
./verify_r6_inner
g++ -O3 -std=c++17 -Wall -Wextra -ftrapv verify_r6_nonfull.cpp -o verify_r6_nonfull
./verify_r6_nonfull
```
