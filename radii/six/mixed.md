# The 99 nonempty residual profiles

Use the notation of the [profile screen](screen.md). In particular $M$ and $D$ denote omissions in the third and fourth shells, $q$ is the screened upper bound before the fourth-shell losses, and $i(j)$ takes values $0,1,2$ for sites of shapes 300, 210, 111. All probabilities are at activity one. This argument uses the [stronger fourth-shell loss bound](tilt.md) generated with the anchor table.

## Inputs and check

Compile and run in the same directory as the tables, keeping assertions enabled.

~~~sh
g++ -std=c++17 -O3 mixed.cpp -lgmpxx -lgmp -o mixed
./mixed anchor.txt exterior.txt > regenerated.txt
cmp regenerated.txt mixed.out
~~~

The program includes `screen.cpp`, recomputes the screen, checks that the input profiles are exactly its 100 remaining profiles and uses the separate intact-inner-ball proof for the unique empty profile. For every other profile it chooses a family of small subsets of $M$. It verifies a strictly positive integer remainder for each symmetry class within the chosen family. The family can differ between profiles.

Call such a subset $X\subseteq M$ an anchor, and write $R=M\setminus X$. The input gives the anchor mask and lower bound $p_X$ on $p_5(X,\varnothing)$, its full partition count $Z_X$, and 66 upper bounds $c_k$ on deletion costs. They satisfy

$$p_5(X,D)\ge p_X-\sum_{k\in D}c_k.$$

The local cost check proves this inequality by successive deletions in its specified order. Every occurrence of an anchor in what follows uses its own table. The stronger fourth-shell calculation gives nonnegative coefficients $l_{jk}$ such that, for a possible competitor,

$$P=p_5(M,D)\le q-C,\qquad
C=\sum_{j\in S_3\setminus M}\sum_{k\in D\cap N(j)}l_{jk}.$$

Here $l_{jk}$ is the certified entry for the profile and type $i(j)$, multiplied by $b_{jk}$ from the fourth-shell loss proof. In particular the inequality holds if $p_4(M,D)-P\ge0.365326397$. We derive a contradiction.

## An incremental bound at an anchor

Take the exterior graph on $(S_3\setminus X)\cup(S_4\setminus D)\cup S_5$. Write $\mu$ for the distribution of its occupied fourth-shell set $K$, and put $U=N(K)\cap(S_3\setminus X)$. For $T\subseteq S_3\setminus X$ let $A_X(T),B_X(T)$ be occupied-root and total counts on $B_3\setminus(X\cup T)$, multiplied by $2^{|T|}$. Their multilinear coefficients $a_J,b_J$ count configurations with all sites of $J$ touched by occupied second-shell sites, as in the preceding screen but with $X$ already deleted. In this section a single subscript $b_J$ denotes a count. The two-index multiplier $b_{jk}$ is separate.

With $A_0=A_X(U)$, $B_0=B_X(U)$, $A_1=A_X(U\cup R)$ and $B_1=B_X(U\cup R)$, summing over the possible $K$ gives

$$p_5(X,D)=\frac{\mathbb E_\mu A_0}{\mathbb E_\mu B_0},
\qquad P\ge\frac{\mathbb E_\mu A_1}{\mathbb E_\mu B_1}.$$

For the second statement, the actual law of $K$ with omissions $M,D$ is proportional to $\mu(K)B_1(K)2^{|R\cap U|}$. This follows by counting free third- and fifth-shell sites when $K$ is fixed. The actual law is log-supermodular by bipartite FKG and marginalization. Removing the factor $2^{|R\cap U|}$ preserves log-supermodularity since coverage cardinality is submodular. Thus the law proportional to $\mu B_1$ is positively associated. Both the removed factor and the conditional root probability $A_1/B_1$ increase in $K$, proving the inequality.

Consequently

$$P-p_5(X,D)\ge
\frac{\mathbb E_\mu[(A_1-A_0)-P(B_1-B_0)]}{\mathbb E_\mu B_0}.$$

The denominator is bounded above by its value for $D=\varnothing$, by parity monotonicity and the nonnegative coefficients of $B_X$. This upper bound is $Z_X 2^{38-|X|}/E_X$, where $E_X$ counts the independent sets of the exterior graph at $D=\varnothing$. We may use this larger denominator even if a lower bound on the numerator is negative, since $P\ge p_5(X,D)$ by parity monotonicity.

For a nonempty $J\subseteq S_3\setminus X$ the multiplier of $a_J-Pb_J$ in the numerator is

$$d_J=\Pr_\mu[J\setminus R\subseteq U,\ J\cap R\not\subseteq U].$$

The following construction uses all negative contributions at their worst value, and the positive contributions through degree three. Let $\alpha_i$ be a lower bound on the probability that a single site of type $i$ outside $X$ is uncovered. The minimum over $D$ occurs with the fourth shell full. At that point the probability equals twice the exterior occupation probability at that site, computed by deletion counts in `exterior.cpp`. The same program gives $E_X$.

If $J\cap R\ne\varnothing$, pick $j\in J\cap R$ with largest $\alpha_{i(j)}$. Condition on $j$ being uncovered, which deletes all its available neighbors on shell four. For each $v\in J\setminus R$ at most one extra neighbor is thereby lost. Two distinct third-shell sites have at most one common fourth-shell neighbor, as is seen by changing one coordinate by a unit. Any available even site has occupation probability at least $1/65$, also after conditioning other even sites vacant. This follows by summing over the at most six available neighbors, or by comparison with a star. The probability of covering $v$ is therefore at least

$$x_t\max(0,1-h_v/(4-t)),\qquad
x_t=1-(64/65)^{4-t},\quad t=i(v).$$

Indeed there are at least $4-t-h_v$ remaining neighbors and the cover bound as a function of that number is concave. Positive association of these cover events yields

$$d_J\ge y\max\left(0,1-\sum_{v\in J\setminus R}h_v/(4-i(v))\right),\qquad
y=\alpha_{i(j)}\prod_{v\in J\setminus R}x_{i(v)}.$$

## Computing the incremental bound

Use $a_J-Pb_J\ge a_J-qb_J+C b_J$. Negative terms of $a_J-qb_J$ are included with multiplier one, using the same degree-completeness argument as in the profile screen. For the positive part fix a shape composition $k$ of $J$ of degree at most three, and the nonzero composition $u$ of $J\cap R$. The number $n'$ of such terms is given by choosing $u$ from $R$ and $k-u$ from the sites outside $M$. The weight $y$ is common to these terms.

Sort the nonnegative parts of $a_J-qb_J$ over *all* $J$ of composition $k$ outside $X$, including zero entries, to get $v_1\le v_2\le\cdots$. For $n'>0$ the lower bound on the contribution is

$$y\left(\sum_{i=1}^{n'}v_i-
v_{n'}\sum_{t:k_t>u_t}
\frac{n'(k_t-u_t)H_t}{(n_t-m_t)(4-t)}\right).$$

Indeed every retained site of type $t$ occurs the same number of times in this group. The sorted-sum inequality of the profile screen, with its tangent at $n'$, proves the displayed bound. Distinct $u$ groups may use the same list of smallest coefficients for lower bounds. For the nonnegative $C b_J$ part we retain only $u=k$, so no incidence loss occurs. Applying the same sorting to $b_J$ gives an additional nonnegative multiple of $C$.

After division by the denominator upper bound, these calculations prove an inequality of the form

$$P-q\ge p_X-q+g+w C-\sum_{k\in D}c_k-\sum_i e_i H_i.$$

The routine `gains` computes $g,w,e$ with explicit outward rounding. The reciprocal of the denominator upper bound is rounded down at scale $10^{25}$ and rounded up by adding one unit at that scale for negative terms. Normalized coefficients are rounded down at scale $10^{15}$ and the probability multiplier at scale $10^9$. The final lower and upper contributions are expressed in billionths.

## Combining the inequalities

The direct profile calculation also gives several affine lower bounds

$$P-q\ge a-\sum_i f_iH_i.$$

To obtain one, retain the intercept and slopes of a selected sorted-sum tangent before the fourth-shell losses are applied. Under the competitor assumption $P\le q$, truncate the intercept above at zero and divide by the lower bound on the denominator. This direction is valid because the numerator bound being divided is nonpositive. The implementation returns these values through the optional result of `certify`.

Take $h$ copies of the incremental inequality and $20-h$ copies of one direct inequality, for some $1\le h\le20$. Add $20C$ to both sides. By the competitor assumption the left side is nonpositive. The right side has a constant term and, for each omitted fourth-shell site $k$, the contribution

$$-h c_k+\sum_{j\in N(k)\cap(S_3\setminus M)}
\left[(20+h w)l_{jk}-h e_{i(j)}-(20-h)f_{i(j)}\right].$$

For each $k$, charge every negative bracket outside $X$ to the constant term even if it will not occur. Assign up to the value of each nonnegative bracket toward the cost $h c_k$, stopping when it is met. The verifier tries all orders of the three shapes and splits each assignment equally within its shape, rounding down. Subtract any unassigned cost from the constant term. The only further loss is a possible disappearance of an assigned bracket because its third-shell site belongs to $R$. Sum assignments at each third-shell site, and subtract the largest totals in each type according to the prescribed counts of $R$. This bounds the right side below for every possible fourth-shell deletion set.

A strictly positive remainder yields a contradiction for every $M$ of the target profile containing that anchor. The checker collects the distinct signed-permutation images of passing anchors and requires that, for some fixed anchor composition, their number be the full product of the three binomial counts. Every $M$ of the target profile then contains such an anchor. All 99 nonempty profiles pass. The integer remainder is reported in units of one twenty-billionth in the combined inequality. It is a proof margin for that inequality.
