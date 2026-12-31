# Charging part of step eight in the seven-step height

At unit activity keep exactly the [same height](../adjusted/README.md) $g=g_7$ at both ends. For a physical nonroot start with either inherited flag put
$$
 a=R_{\le7}g/g,\qquad b=R_8g/g,\qquad c=R_{9:500}g/g .
$$
Here $R_{9:500}=\sum_{l=9}^{500}R_l$. The [examples](README.md) show why treating $b+c$ separately can waste the slack in $a$.

**Theorem.** The following are uniform upper bounds. The strongest available height for a different horizon need not be $g$.

| Quantity | Bound | Slopes | Normalization |
|---|---:|---:|---:|
| [$a$](../adjusted/audit/result7.log) | 0.9738 | 16 | 0.9738 |
| [$b$](eight.log) | 0.650862 | 64 | 1 |
| [$a+0.3334b$](third.log) | 0.989927 | 16 | 0.99 |
| [$a+0.5b$](half.log) | 0.997482 | 64 | 1 |
| [$a+b$](full.log) | 1.031466 | 64 | 1 |

Two consequences use convex combinations in the *same* height. With weight 0.074 on the full eight-step sum and 0.926 on the half-weight row,
$$
 a+0.537 b\le0.999996816<1 .
$$
For fresh starts alone the full sum satisfies $a+b\le1.441747/1.978519<0.728701$. A pair completion always sends the after flag, so this fresh estimate does not settle the repeated-return problem.

Interpolating the 0.3334 and half-weight rows gives
$$
 a+0.35875 b < 0.991077 .
$$
Indeed take weight $0.02535/0.1666$ on the half-weight estimate, the rest on the 0.3334 estimate. The resulting factor is less than 0.991076576. This accounts for **part** of the eighth term under the [sufficient threshold](../adjusted/audit/README.md#consequences-for-gaps) through 500. The remaining $0.64125 b+c$ is uncontrolled at that threshold. A sufficient state-by-state inequality for the full test is
$$
 b+c\le 0.017277+(0.9738-a).
$$
The [119-site example](corner.md) has $a=0$, so dropping the last parenthesis loses all of the early slack. The full-weight row above exceeds one. No lower bound above one follows from the verifier. In the separately fitted height $g_8$ the cumulative eight-step bound remains 0.9875.

These bounds and the [physical example](corner.md) enclose the supremum of $b$ between a strict lower bound of 0.032334623761 and an upper bound of 0.650862. The exact supremum is open.

## Proof of the weighted estimates

Use the [direct chord method](../adjusted/audit/README.md#locating-the-maximum), with its cell and shell tests unchanged. Write $B=2^{24}$, $t=-\log(1-p)$, $s=\sum t_i$, $P(s)=1/(1+e^s)$ and $T(s)=\log(1+e^{-s})$. The [sweep](joint.cpp) uses $16d$ lines of slope $j/d$, $d=1$ or $4$. At a terminal height insert intercepts
$$
 \left\lceil ((d-r)w_i+r w_{\min(i+1,15)})/d\right\rceil
 \quad\text{at }j=di+r,\qquad 0\le r<d.
$$
Each inserted line lies above the original lower envelope by convex combination, with the last line extended using nonnegative $t$. The original lines remain, so the height is identical.

For a test $e a+f b$ and normalization $n$, perform eight backward steps for the mass divided by $n$. On the first backward step a mark has coefficient $f$, and on all seven remaining steps it has coefficient $e$. An unmarked vertex continues with the previous pair of envelopes, including the reset to fresh after a nonfull vertex. A mark always stops, even at coefficient zero. In particular the pure length-eight calculation removes every path with an earlier mark. Neither the occupation nor the terminal flag is replaced at a mark.

The marked grid bounds $P(s)H(s)/\eta$ with $\eta=0.9738$ and $H$ the common-slope bound on $B$ times the sum of the five terminal heights. For a positive coefficient $u$ put $z=\eta u/n$ and $\mu=\lfloor10^6/z\rfloor/10^6$. At proposed parent slope $k/d$, [the shared routine](../adjusted/audit/direct.hpp) computes an integer $V$ bounding
$$
 P(s)H(s)/\eta-\mu(k/d)B T(s).
$$
Use intercept $\lceil z V\rceil$. Since $z\mu\le1$ and $T\ge0$, the line of slope $k/d$ bounds the required $(u/n)P(s)H(s)$. The unmarked steps use the ordinary unscaled kernel. The maxima over options are taken at each intercept before passing to the previous level. Normalizing can change the tightness because the allowed slopes are fixed.

For $d=4$ the derivative sign test multiplies the term $(1-P)H$ by four, and the mesh variable for the envelope is $x=Bs/4$, integral at all grid endpoints. Divide both slope terms in the chord corrections by four, rounding upwards for the added cost and downwards for the subtracted term. The uncertain-sign allowance of eight units remains valid since $3.5\cdot0.5\cdot(2/10^9)\cdot125.125B/0.94<8$. The checks bound the input intercepts by $14B$ and $H\le(70+15.75\cdot3.5)B<2^{31}$. Even with $\mu\le11$ the parent subtraction fits signed 64 bits. The original bounds on the rounded chord endpoint values and on their intersection products still apply.

At the initial node compare the output to the after lines of $g$ or the fresh lines of $h$, as appropriate. Test $t=1/33$ and all subsequent knots of the numerator. On each affine numerator piece the denominator is positive and concave, so an upper bound at both endpoints holds throughout. Beyond the last knot the numerator is constant and the denominator is nondecreasing. At each knot pick the smallest minimizing slope and move to its first intersection with a smaller slope. In the variable $Bt/d$ the initial denominator is $33d$ and knot denominators are at most $16d-1$. Thus the numerator times $10^6$ is bounded by $132\cdot14B\cdot10^6$ in signed 64 bits. Divide the fresh ratio by 1.978519 since $g=1.978519h$ there. Take the larger ratio and multiply back by $n$, rounding upwards.

## Replay

Use the [canonical walk, pressure table and exported seven-step proposal](../adjusted/README.md#replay). From this directory run

~~~sh
bash joint.sh walk.txt prices/p1.bin proposals/w7.bin
~~~

Optional trailing names select tests from `third half eight full`. The [arithmetic check](joint.py) reads all four saved logs. The full [adjusted replay](../adjusted/audit/replay.sh) also checks the shared routine on the original five proposals.
