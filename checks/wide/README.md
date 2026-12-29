# A quantitative separation for the 51 fields

> Restore the tables before running the shell commands below. The [replay guide](../../VERIFICATION.md) gives commands that run from a fresh checkout.

Lunars Research · Research note · December 2026

At the original positive law, allowing all 51 signed directions is insufficient. In a second calculation even small changes to the **observed branch probabilities** remain insufficient. The second result states a quantitative condition on any successful replacement, including ones outside the dictionary.

## Statements

Use the cubic hard-core specification, projections and normalization in [the companion note](../separation/README.md), Sections 1–3. In particular, all activities in the interior of the radius-four ball are one. The measures are allowed arbitrary common exterior mechanisms that give the local flip identities for both measures. Both branches of each comparison have positive mass. Write $P_*$ for the positive refit on $B_3$, $P$ for the law being tested, $D$ for its signed measure and $D_c=D-D(\Omega)P$. Centering leaves responses unchanged.

Let $\mathcal V$ be the span on $B_3$ of all 51 normalized field laws in [fields.txt](fields.txt). The five terminal activities, in the order 500, 410, 320, 311, 221 of sorted absolute coordinates, are in columns 1–5. Column 6 gives the weights of $P_*$. The last column plays no role. Each component has unit activity through radius four and those terminal activities at radius five. The field labels start at zero.

**A. Fixed positive law.** Suppose $P=P_*$ on $B_3$, $D_c|_{B_3}\in\mathcal V$, and the 50 responses in [rows.json](rows.json) belong to $[0,1]$. Then
$$
 R_o<0.899029.
$$
The result allows arbitrary signed coefficients, including on the 41 fields of zero weight in the reference probability law. There is one unpinned ordinary comparison at $(0,0,2)$ and there are 49 identified fourth-shell comparisons. At most 51 other pins occur in any row. More generally the proof needs equality of the 102 indicated branch masses, including the root branches.

**B. Perturbed positive law.** Use the different 50 rows in [robust.json](robust.json) and the root. Suppose all **102** branch masses have changed by at most $h=3/1000$ relative to their own positive reference masses, including the two root masses. No assumption that $P$ is a mixture of the fields is needed. Require the 50 responses to belong to $[0,1]$. For each vacant branch in these rows also require the successive pin comparisons described below to belong to $[0,1]$ when both branches are possible. Assume $D$ vanishes on null events of $P$. These hypotheses hold in particular under the corresponding all-conditional test with strictly positive legal masses. The largest number of other pins is 52. Then
$$
 D_c|_{B_3}\in\mathcal V\quad\Longrightarrow\quad R_o<0.994126 .
$$
The tolerance is on the identified probabilities. It is neither a tolerance on mixture coefficients nor a total variation bound.

**C. A lower bound on the error of any representation.** On the second list and root, define the vector $Y(D_c)$ of 51 differences of signed branch masses divided by the corresponding **reference** branch probabilities, occupied branch first. All these queries are even. If $P=P_*$ this vector equals the actual responses. Let $\mathcal Y$ be the image under this linear map of the total-mass-zero part of $\mathcal V$. The map is defined on the radius-three marginals by projection. If $R_o=1$ and the second list of comparisons passes, then
$$
 \operatorname{dist}_\infty(Y(D_c),\mathcal Y)>0.04177
$$
at $P=P_*$, with no successive pin tests needed in this case. Under the perturbed hypotheses of B the distance is **greater than 0.00259**. These are necessary separations for any putative successful signed law, irrespective of its representation. The approximating vectors are even allowed to miss the target root value. These statements do not assert existence of a successful law.

## From radius three to an exact row

For each gate row take the listed set of switches $S$, the background set $K$ and query $q\in S$. Vacate the third-shell contacts of $S\cup K$ and occupy the rest of that shell. Occupy every switch except the query. Leave the interior free. The background gates are summed over. All other gates are blocked. Each switch has a private contact, and the contacts of $S\cup K$ open exactly that set. The checker verifies both properties geometrically.

The two masses, occupied then vacant at $q$, are the projected sums $M(S,K),M(S\setminus\{q\},K)$ times a common interior factor. Two different extensions of the same radius-three data must give the same sums by inclusion-exclusion over the private contacts. This applies to signed data as well. See the companion note for the inversion formula. Omitting the common factor cancels in the signed ratios and in comparisons of the new and reference positive masses. [columns.py](columns.py) explicitly sums over all subsets of $K$, counting a shared terminal only once. The two ordinary sites use exact unconditioned marginals. [counts.txt (compressed)](../../tables/wide/counts.txt.xz) and [diag.txt](diag.txt) agree on 51 partition counts, 51 root masses and 51 second-shell masses.

## Two linear identities

For each event pair let $a,b$ be the two row vectors of component masses divided by the respective reference masses. Put $f=a-b$. A centered signed coefficient vector has sum zero. Use fields 1 through 50 as coordinates and replace each $f_j$ with $f_j-f_0$ on these coordinates. Let $F$ be the resulting 50 by 50 matrix of comparisons and $r$ the root row. For each list separately the verifier proves that $F$ is invertible and constructs the unique coefficient row $c=rF^{-1}$. Thus for every centered signed vector in the span
$$
 Y_o=\sum_t c_t Y_t .
$$
Write $C_+=\sum_t\max(c_t,0)$ and $C_1=\sum_t |c_t|$. The first list gives $C_+<0.899029$. At fixed reference probabilities $Y_t=R_t$ and each tested value belongs to $[0,1]$. This proves A.

The second list sacrifices a little on the first bound to obtain much smaller absolute coefficients. It gives $C_+<0.905849$ and $C_1<1.253621$. The two lists were found by floating-point optimization with and without an absolute coefficient penalty. The verification needs neither optimization nor optimality.

## A score bound for a perturbed law

Write $S(B)=D_c(B)/P(B)$. For the vacant branch of a gate comparison first reveal the third-shell assignments in lexicographic order, then the prescribed occupied switches in lexicographic order, then the vacant query. Every reveal with two legal branches uses the response given the earlier reveals and with the root free. Forced pins leave the score unchanged. The argument uses successive comparisons at most as deeply conditioned as the original comparison.

If a site has conditional occupation probability $p$, an occupied reveal changes the score by $(-1)^{\|v\|_1}(1-p)R_v$ and a vacant reveal changes it by $-(-1)^{\|v\|_1}p R_v$. On shell three $p\le1/2$ by the unit-activity flip from occupied to vacant. Let $n$ count the third-shell vacancies. The 38 third-shell assignments contribute at worst $-(38-n)$ in the negative direction or $n/2$ in the positive direction. The $|S|-1$ occupied gates contribute at most $|S|-1$ positively. A vacant gate contributes at worst $-1$. Centering gives starting score zero. Therefore
$$
 |S(B_t)|\le m_t=\max(39-n,\ n/2+|S|-1).
$$
Use $m_t=1$ for the unpinned ordinary row. The second certificate gives $M=\sum_t|c_t|m_t<13.762757$.

Set $\alpha_t=P(A_t)/P_*(A_t)$ and $\beta_t=P(B_t)/P_*(B_t)$, using the occupied and vacant branches. For any signed measure,
$$
 Y_t=\alpha_t R_t+(\alpha_t-\beta_t)S(B_t).
$$
At the root the two branches partition the space, so $Y_o=\alpha_o\beta_o R_o$ by centering. One of the two root ratios is at least one and the other is at least $1-h$. For $R_o\ge0$ the identity in the span implies
$$
 (1-h)R_o\le(1+h)C_+ +2hM.
$$
Negative root values already satisfy the upper bound. At $h=0.003$ the verified upper bound is $0.994125194577605$. This proves B.

Without the span restriction, if $R_o=1$ the defect of the identity is at least $1-h-(1+h)C_+-2hM$. A change of at most $\varepsilon$ in each coordinate, including the root, can change this defect by at most $(1+C_1)\varepsilon$. Dividing yields C. At zero radius the term requiring the successive score estimates disappears.

## Certified linear algebra and replay

[verify.py](verify.py) uses decimal arithmetic only to propose a rational approximate inverse $G$ with denominator $10^{63}$. It bounds $\|FG-I\|_\infty$ by $e<10^{-45}$ in maximum absolute row sum. Each entry of the exact first factor is rounded down at scale $10^{63}$. In every row the total absolute error in its product is bounded by the sum of absolute integer numerators of $G$ divided by $10^{126}$. This bound also applies to $rG$. All error comparisons use integers and rational arithmetic.

The exact coefficients are $(rG)(FG)^{-1}$. The Neumann series bounds their distance from $rG$ in the vector 1-norm by $\|rG\|_1 e/(1-e)$. Including the rounding error of $rG$ gives total error below $10^{-40}$. The verifier checks all signs, sums and weighted sums. The recorded numbers in [verify.log](verify.log) are outward bounds.

Run from the unpacked directory with Python 3.11 or later, keeping assertions enabled.

~~~sh
bash wide/check.sh
bash wide/check.sh recount
~~~

The second version uses a C++17 compiler and GMP. It rebuilds both sets of integer data from the field weights. The companion directory stays beside this one. Its own checker verifies the earlier, distinct ten-field result allowing all convex reference weights on those ten fields.

These obstructions address extensions subject to the indicated tests. They leave the original ten-pin feasibility question, general positive laws and strong spatial mixing at activity one unresolved.
