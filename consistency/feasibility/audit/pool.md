# Independent check of the 585-column pool

The [pooled separation](../README.md#a-pooled-test-on-585-columns) survives an independent reconstruction. The minimum of the mean square excess over the 66 equalities and nonnegative weights satisfies

$$
0.000644255819095 < g_* < 0.000644255819096.
$$

The minimizing mixture is **unique**. It uses exactly the 66 indices marked `tight` in [supports.txt](../supports.txt). The five published deletions all restore feasibility. **Deleting just the zero-score equation** also restores feasibility, with all retained tests evaluated as originally written.

Run the following from the repository root with standard Python 3.11 or later, with assertions enabled.

```sh
python3 consistency/feasibility/audit/pool.py
```

The [checker](pool.py) reads the three parameter files, both support files and both price files. It imports no other repository code and needs no optimizer. Column indices start at zero. The scope is this finite pool and the specified one-parameter extension. The calculation does not certify physical realizability or decide mixing.

## Reconstructing the measurements

The checker maps every offset in the child's radius-two ball back into parent coordinates. It tracks inherited extra holes separately from the original predictor. This gives 22, 32 and 32 reachable labels after the seed. For each latent bit, sum over occupied first-shell subsets with the center vacant. Every unblocked outer site contributes 512 to the reference count, replaced by its numerator when forced occupied. A blocked site contributes 512 minus its numerator. The center-occupied term equals the empty first-shell term. This procedure normalizes **after** summing the interior configurations.

Let a dot denote differentiation in the parent's normalized tilt. In the branch conditioned on $E_i$, write $p_i$ for the probability that $i$ is occupied and $u_T$ for the joint occupancy moment of child neighbors in mask $T$. Then

$$
a_i=-\dot p_i/(1-p_i),\qquad
a_iP_i(H_T)=a_i u_T,\qquad a_iD_i(H_T)=-p_i\dot u_T.
$$

The minus sign accounts for the change of sublattice. For the degree-four pair test, the outgoing term uses the **child's** degree. Missing sites contribute zero to joint occupancy.

For an independent way to recover two-step tests, let $B$ be the set of child exits preceding $k$. Inclusion-exclusion gives

$$
h=\sum_{T\subseteq B}(-1)^{|T|}u_T-p_i,\qquad
t=\sum_{T\subseteq B}(-1)^{|T|}u_{T\cup\{k\}}.
$$

Subtracting $p_i$ from the denominator removes exactly the cases with $i$ occupied, which already force all its neighbors vacant. The next occupation probability is $t/h$. The two-step mass is $p_i(\dot t h-t\dot h)/(h(h-t))$. The masses sum exactly to $a_i$ for every exit. This tests the scalar route statistics from star measurements without a new vacancy count for each route.

## Optimality and the simultaneous tests

Write $A_j=(1,u_j)$ for column $j$, including the 65 residuals, and $g_j$ for its square excess. The [published prices](../prices.txt) give a per-column lower bound above $0.000644255694374$ and the claimed max-norm separation. To test whether any alternative support could improve the fit, take $S$ to be the given tight support and solve both systems

$$
A_S x=e_1,\qquad A_S^\top y=g_S.
$$

Every weight is strictly positive. The dual equality on $S$ is exact by construction. All 519 other columns have $g_j-y^\top A_j>0.000007349264939$. Thus any positive mass outside $S$ strictly increases the objective. Invertibility gives uniqueness on $S$. The same mixture meets the other scalar bounds.

For each deletion the checker solves the retained equalities, proves strict positivity and tests every retained scalar bound on that **same** solution. The dropped residual is separated from zero in each equality deletion.

| Single omitted requirement | Support size | Mean square excess, rounded |
|---|---:|---:|
| Square entropy bound | 66 | +0.001632248 |
| Ordinary $-Y$ transport | 65 | −0.000084000 |
| Signed $+X$ transport | 65 | −0.000387174 |
| Signed four-child pair transport | 65 | −0.005883822 |
| Log occupation transport | 65 | −0.003771646 |
| Zero mean score | 65 | −0.008983717 |

The last support is recorded in `NO_SCORE` in the checker. Its mean score lies strictly between $-0.010445945$ and $-0.010445944$. The score deletion retains the walk bounds in terms of $-\mathbb E\log p$ even though that quantity can now differ from the mean entropy. This is a test of the stated algebraic system. These six witnesses do not establish necessity of every row.

## Checking the unbounded parameter range

Only the indicated response coefficient at $(0,1,-1)$ in column 481 changes. At $r=116.106883$ the replacement support gives $-26821 < 10^{15}\mathbb E g_J < -26820$. For the other direction put $r_0=116.106884$, $C_0=C(r_0)$ and $C_1=C(132)$. Direct rational computation gives $0<C_0<C_1$. Both $C$ and the unnormalized tilt are affine in $r$. The normalized response moves on a line with parameter

$$
\alpha=\frac{(r-r_0)C_1}{(132-r_0)C(r)},\qquad
0\le\alpha<\frac{C_1}{C_1-C_0}.
$$

The upper endpoint exceeds one. The checker verifies nonnegative step probabilities at that limiting point and positive probabilities at zero, covering the part beyond $r=132$. The ordinary probabilities stay fixed. All priced terms are affine in $\alpha$ except for the entropy in the score. Its negative multiplier makes the total convex. The [ray prices](../ray-prices.txt) give excess above $6.929\cdot10^{-12}$ on all original columns and at $r_0$. The derivative of the priced excess at $\alpha=0$ exceeds $0.028722064657944$. Its tangent therefore bounds the entire ray from below, even for mixtures over arbitrarily many parameter values.

## Arithmetic

Counts and derivatives use integers and fractions. Logarithms use Python's correctly rounded `Decimal.ln` on integer numerators and denominators at 100 digits. Each result is enclosed by its adjacent representable decimals before subtraction. All interval operations use integer endpoints in units of $10^{-88}$, rounded outward. Gaussian elimination checks that every pivot interval excludes zero. This proves invertibility and encloses the exact weights and dual variables by back substitution. Every weight interval has width below $10^{-20}$.
