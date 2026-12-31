# Using unequal child contributions to pass 16 steps

At unit activity let $R$ count [first completions](README.md) on induced regions. Use the [same rows and stopping choices](degree.md#the-relaxed-map) as the degree calculation. The following improvement comes entirely from the local odds recursion. It charges for the differences between the square roots of the child bounds, even if nothing is known about shared sites.

**Result.** There is a row vector $0.01\le w\le 2$ such that with $h_{16}(s)=\sqrt{p(s)w_{v(s)}}$,
$$
R_{\le16} h_{16}\le 0.9972\,h_{16}.
$$
In the relaxed calculation below the first failing horizon is 17. At that horizon there is a subsolution growing by a factor at least 1.04 in squared units. This does not imply growth of any physical return sum.

## A strengthened one-vertex inequality

For $d=2,3,4,5$ use $c_d=(376,279,229,197)/1000$ respectively. Take $c_1=0$. For nonnegative numbers $b_i$ and actual child occupations $p_i\in[1/33,1/2]$ write $x_i=\sqrt{p_i}$. The parent has occupation $p=1/(1+\prod_i(1-p_i)^{-1})$. With the [same constants](degree.md#one-vertex) $A_d$ we have
$$
p\left(\sum_i x_i\sqrt{b_i}\right)^2\le A_d
\left[(1-c_d)\sum_i b_i+\frac{c_d}{d}\left(\sum_i\sqrt{b_i}\right)^2\right]. \tag{1}
$$
The subtracted amount from the degree estimate is $A_d c_d$ times the sum of squared deviations of $\sqrt{b_i}$ from their mean.

For $d=1$ the degree estimate suffices. For $d\ge2$ let $s$ be the unique root in $(0,1/2)$ of
$$
(d+1)s=1+(1-s)^{d+1}.
$$
The left side increases and the right side decreases. Put $L=(1-s)^{-d}$. Then $A_*=(1-s)^{d+1}=ds/(1+L)\le A_d$ by the scalar degree bound, and $A_*L=1-s$. Set $y_i=(p_i-s)/(1-s)$. The tangent inequality $\exp z\ge1+z$ applied to $z=-\sum_i\log(1-y_i)$ gives
$$
A_d/p-\sum_i p_i\ \ge\
(1-s)\sum_i[-\log(1-y_i)-y_i].
$$
For $y<1$ the expression in brackets is
$$
y^2\int_0^1\frac{t}{1-ty}\,dt\ \ge\ \frac{y^2}{2(1-2y/3)}.
$$
This is Jensen's inequality with density $2t$. After multiplication by $1-s$ the coefficient of $(x_i-\sqrt{s})^2$ is bounded below by
$$
\frac{(\sqrt{p_i}+\sqrt{s})^2}{2(1-s)-4(p_i-s)/3}.
$$
This lower bound increases in $p_i$. Write $\ell=1/33$, and put
$$
\alpha=\frac{(\sqrt{\ell}+\sqrt{s})^2}{2(1-s)+4(s-\ell)/3},
\qquad \beta=\frac{2s}{1-s}.
$$
If $a$ and $b$ are the Euclidean norms of the negative and positive parts of $x-\sqrt{s}\mathbf1$, respectively, we have proved $A_d/p-\sum_i p_i\ge\alpha a^2+\beta b^2$.

Let $V=\sum_i(x_i-\bar x)^2$. We claim
$$
\alpha a^2+\beta b^2\ \ge\ \kappa V,\qquad
\kappa=\frac{d}{(d-1)/\alpha+1/\beta}.
$$
Indeed, if $a\ge\sqrt{d-1}\,b$ and $a>0$, the negative part has sum of magnitudes at least $a$ and at most $d-1$ coordinates are positive. Thus
$$
V\le a^2+b^2-(a-\sqrt{d-1}\,b)^2/d
=(\sqrt{d-1}\,a+b)^2/d.
$$
Weighted Cauchy-Schwarz gives the claim. If $a\le\sqrt{d-1}\,b$, use $V\le a^2+b^2$ and $\alpha\le\beta$. The weighted arithmetic mean $((d-1)\alpha+\beta)/d$ bounds $\kappa$ from above and is at most $(\alpha a^2+\beta b^2)/(a^2+b^2)$ unless both parts vanish, when the claim is immediate.

The [rational check](scalar.py) gives $c_d/(1-c_d)\le\kappa$ by bracketing $s$, rounding square roots down and using that both $\alpha$ and $\beta$ increase in $s$. Let $P$ be orthogonal projection onto constant vectors and $Q=I-P$. We have
$$
\|Px\|^2+\frac{\|Qx\|^2}{1-c_d}
=\sum_i p_i+\frac{c_d}{1-c_d}V\le A_d/p.
$$
Applying Cauchy-Schwarz to the constant and orthogonal components with reciprocal weights for the vector $(\sqrt{b_i})_i$ proves (1).

## Verification and sharp cutoff for this calculation

Replace $A_d\sum b_i$ in the [relaxed map](degree.md#the-relaxed-map) by the right side of (1), with zero for $d=0$. The new map is monotone in the inputs and homogeneous. Induction on the stopping tree proves the same physical upper bound with this map. The verification makes **no** monotonicity assumption as the degree changes.

Use units $10^{-9}$. For integer inputs $u_i$ in those units, round $\sqrt{10^6 u_i}$ up for an upper computation and down for a lower one. Square the sum of these integers, divide by $10^6 d$ with the same rounding and take the minimum with $\sum_i u_i$. This bounds the equal-component term in the chosen direction by Cauchy-Schwarz. Combine with $\sum_i u_i$ using the displayed coefficients, divide by 1000 with directed rounding, multiply by $10^6 A_d$ and divide by $10^6$ with directed rounding. All these operations preserve the comparison.

The [verifier](verify.cpp) checks both adjacent integer inequalities for each proposed square root. The input is at most $100\cdot 10^9$ units. Each rounded root is at most 316,227,767. The square of five times this bound is below $2.51\cdot10^{18}$ and every operation fits in signed 64 bits. An exhaustive subset pass and a calculation sorting child values within each size agree before the final division on every row, flag and step. They share the local arithmetic. The second calculation explicitly considers all flagged four-child sets. The extra unflagged candidate for a four-child set is dominated since flagged successors allow continuation.

* At horizon 16 use three upper passes with floor $0.01$, starting at one. The fourth pass gives a maximum squared ratio at most $994263/10^6<0.9972^2$.
* At horizon 17 use two lower passes starting at one, without a floor. The third gives a minimum squared ratio on positive coordinates at least $1045162/10^6>1.04$.

The same [comparison with a subsolution](degree.md#upper-and-lower-certificates) rules out a strictly contracting positive vector at any horizon at least 17 for this map. The [replay](degree.md#replay) checks both calculations together.
