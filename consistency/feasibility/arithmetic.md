# Checking real-valued equalities by integer arithmetic

The [feasibility checks](verify.py) do not round a vector of trial mixture weights and compare its residual to a tolerance. The exact weights on a selected square system are defined by $A^{-1}e_1$ with natural logarithms in $A$. The checks prove the inverse exists, bound the weights away from zero and certify all scalar comparisons.

## Joint counts

In [each column](atoms.py) enumerate the independent sets of the first shell with the root vacant, plus the configuration with the root occupied. Sum over both latent values. With $b$ outer bits the common denominator of the reference weights is $256\cdot512^b$. A blocked bit contributes $512-n$, a free bit contributes 512, and a forced occupied bit contributes $n$. The conditional expectation of its contribution to $g$ is respectively zero, $rn$ or $512r$. Summing weighted contributions supplies the conditional means used in all scores. The single rational replacement in the ray check uses the same formulas with a rational $r$.

For a selected set of exits at a label, the two-step masses sum to the incoming step mass. The code checks this and first-step normalization in rational arithmetic, then verifies that the omitted exit and state equations are linear consequences. A consecutive square additionally checks the probability and derivative versions of $P(x=1\mid E)=(1-p_j)P(x=1\mid E,j=0)$ when $x$ is adjacent to $j$.

## Fixed-point error

Use $U=2^{256}$. Write each positive log argument as $2^q y$, $1\le y<2$, checking $|q|\le64$. At $1\le y\le2$ put $v=(y-1)/(y+1)$. Sum $2\sum_{j=1,3,\ldots,159}v^j/j$. The omitted part is at most $2(1/3)^{161}/[161(1-1/9)]$.

Floor $v$ and its squared approximation to units of $1/U$. Their errors are at most $1/U$ and $3/U$. At each multiplication by the stored square, the power error increases by at most $4/U$ since all factors are in $[0,1]$. Dividing and flooring costs at most $1/U$ more. Bounding each summand error by $500/U$ and including the log of two gives total error at most

$$
65\left(160\cdot500/U+2(1/3)^{161}/[161(1-1/9)]\right)<2^{-220}.
$$

The absolute logs are below 46. The entries include squared logs, averages with nonnegative weights summing to one, and sums over at most five neighbors. Their errors are below $2^{-200}$. Direct dual checks include an absolute coefficient sum times this error. The ray derivative allows four times that amount for the difference terms. The scalar $\log 4.35198$ comparison reserves an additional $10^{-20}$ of slack.

## Inverse and residual

Put $S=2^{144}$. Each real matrix entry differs from its stored integer divided by $S$ by at most $2/S$. A floating-point inverse is rounded to an integer matrix $B$ in these units. All subsequent acceptance tests use integers or exact fractions.

With $A_0$ the stored integer matrix of dimension $n$, the induced max norm of $I-(B/S)A$ is at most

$$
\max_i\frac{\sum_j|S^2\mathbf1_{i=j}-(BA_0)_{ij}|+2n\sum_k|B_{ik}|}{S^2}.
$$

The code proves this below one half. The Neumann series therefore gives invertibility and $\|A^{-1}\|_\infty\le2\|B\|_\infty/S$. For a proposed integer solution $x$, obtained by residual refinement, the true residual at $x/S$ is bounded by

$$
 \frac{\|S^2e_1-A_0x\|_\infty+2\|x\|_1}{S^2}.
$$

Multiplying these bounds and rounding up gives an enclosure for each exact weight. Every radius is less than $10^{-20}$ and less than the minimum proposed weight. The checker propagates both weight and entry errors into each final scalar inequality. The real equations hold exactly by construction. See [the recorded bounds](verified.log) for each support.
