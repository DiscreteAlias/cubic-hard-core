# A product above 14 in a rectangular box

Use the [complete-turn product](../whole/README.md#a-weight-for-overlapping-pairs) at unit activity with the prescribed order and a fresh start. For every integer $n\ge1$ there is a first completion of $E_{9,6}$ in $n+2$ edges on an induced rectangular box, with two more steps available, such that
$$
 G>0.935\cdot0.683\cdot1.1675^n,
 \qquad w<0.243^n/4 .
$$
Thus **22 edges suffice for $G>14.137$**, with path mass $w<1.3\cdot10^{-13}$. This concerns an individual product. Bounding the sum over paths still requires their masses.

## A straight path and three turns

Take the integer box $[-20,n+19]\times[-1,1]^2$. Start the recursion at $(-20,0,0)$ using $+X$ first and the identity frame. Take 20 straight steps and start the fresh product at the origin. Now take $n-1$ straight steps followed by symbols $444$. The strict ancestors of the endpoint are $n$ centers on the axis followed by two off-axis sites.

Each center has five children. The forward direction comes first, so the only previous deletions on reaching each center are the earlier centers. Relative to the last center, the final three steps visit
$$
 t=(0,0,-1),\qquad u=(0,1,-1),\qquad y=(1,1,-1).
$$
The arm $t$ has four children, 12 two-step paths and eight distinct destinations. The marked pairs there are $(2,3),(2,4),(4,3),(4,4)$. In particular the first completion is at $y$, which admits the further steps $00$. At $u$ the pending symbols are 3 and 4. Including both in the denominator below is important.

## Extremal masks for ordered occupations

For a center, retain the 41 layers from $-20$ through 20 relative to it. For the final two factors use the window about the last center. The steps and the occupation queries for these factors stay within four layers of the center. Perform all required ordered deletions in this window, including the earlier centers. For **each** occupation query, condition in its own remaining graph on the exterior of the window. Only the two end layers can acquire blocked sites. A block is equivalent to a vacancy pin.

For a site $v$ let $p_v^-$ be its marginal after pinning every end-layer site of its own parity vacant and leaving the opposite parity free. Let $p_v^+$ use the other mask. By [signed association](../whole/planes/README.md#a-transfer-between-two-arms), a vacancy pin on the same parity weakly decreases its marginal and one on the opposite parity weakly increases it. This holds after any subset of the other pins. Hence $p_v^-\le p_v\le p_v^+$ for every exterior, and after averaging. The distribution of exteriors may change with the ordered prefix.

Compute each extreme as $1-Z(H-v)/Z(H)$ in the indicated pinned graph $H$. There are 63 independent subsets of a $3\times3$ layer. Start with $c_0(B)=1$ on those subsets. If $L_j$ is the set of sites remaining in layer $j$, update
$$
 c_j(B)=\sum_{A\subseteq L_j,\ A\text{ independent},\ A\cap B=\varnothing} c_{j-1}(A).
$$
The intersection uses transverse coordinates. Then $Z(H)=c_{41}(\varnothing)$.

## Products

For a strict ancestor $s$ let $r_i=1.1153$ when the edge to child $i$ completes a pending pair, and 1 otherwise. Put $Z_i=\sum_x 1.1153^{I(s,i,x)}p_{ix}$ with $1/16$ for a leaf, and define $Z_i^\pm$ using the respective endpoint bounds. The complete-turn identity gives
$$
 C_s=\frac{(\sum_i p_i\sqrt{r_i Z_i})^2}{\sum_i r_i p_i}
 \ \ge\ \frac{(\sum_i p_i^-\sqrt{r_i Z_i^-})^2}{\sum_i r_i p_i^+}.
$$
Reversing the endpoint choices gives an upper bound. The [integer calculation](square.py) rounds square roots outward at scale $10^{12}$ and gives the following [bounds](square.log).

| Occurrence | Lower $C_s$ | Upper $C_s$ | Upper $p_s$ |
|---|---:|---:|---:|
| Center | 1.167529860 | 1.167562788 | 0.242583602 |
| $t$ | 0.935896074 | 0.935915298 | 0.218865801 |
| $u$ | 0.683582734 | 0.683597762 | 0.293035694 |

Multiply over strict ancestors, using $p_t,p_u\le1/2$, to get the claim. The same code independently checks the [cross-shaped tube](tube.md) using the two signed masks and the entire 41-layer count there as well. It gives $1.074587371<C_s<1.074588115$ and $p_s<0.188$ for its interior centers and verifies the terminal word.

Run `python3 -IB square.py` with Python 3.11 or later. No walk table or saved weights are used.
