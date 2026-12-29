# Independent audit of the six-point obstruction

> This historical note describes an earlier calculation. Only the inputs needed for the current checks are included here. Unlinked paths and historical commands can refer to files outside this repository. See the [replay guide](../../VERIFICATION.md) for current checks.

I found no discrepancy in the joint or independently mixed claims in pkg10. I reconstructed the branch inputs for the selected events from the graph and used a new positivity proof based on directional derivatives on the simplex. The proof also gives a classification for every subset of the twenty component caps, sharp uncapped conditional bounds for all nine tests, and a separate two-test obstruction using U in place of A.

## Scope and results

Take the six old pairs $X_i=(P_i,D_i)$, $4\le i\le9$, in the radius-three test program for the cubic hard-core model at activity one. Write $p_i=P_i(o=1)$. Use the 199 tenth-level classes consisting of the original 195 plus the four additional classes in the numbered list $T_1,\ldots,T_9$ in more.tsv (`../pkg10/ten/proof/more.tsv`). They account for 7,368 labels. The two earlier events, both with root free, are

* A queries $(1,-1,-1)$ with $(-3,0,0)$ occupied and $(-2,-1,0),(-2,1,0),(0,-3,0),(0,0,-3),(3,0,0),(-2,0,1),(-2,0,-1)$ vacant.
* U queries $(2,0,0)$ without pins.

The response is the difference of the two signed-to-probability ratios, vacancy first for odd queries and occupancy first for even queries. Passing means a response in $[0,1]$.

The independent family consists of probability mixtures of the $P_i$ and nonnegative linear combinations of the $D_i$ with matching occupied-root mass $p$. Equivalently,
$$
  p^{-1}=\sum_i x_i/p_i,\qquad P/p=\sum_i x_iP_i/p_i,\qquad D/p=\sum_i y_iD_i/p_i
$$
for simplex vectors $x,y$. Indeed the original probability coefficients are $p x_i/p_i$, and those of the signed arrays are $p y_i/p_i$. Joint convex mixtures have $x=y$. Let $W_{ki}$ and $D_{ki}$ be the probability and signed coefficients of terminal law $k$ at vertex $i$, each divided by $p_i$. A component cap is
$$
 C_{k,s}(x,y)=s\sum_i D_{ki}y_i-67\sum_i W_{ki}x_i\le0
\qquad(s=\pm1).
$$
The only two caps relevant to the following values are $C_5=C_{5,+1}$ and $C_6=C_{6,-1}$ in zero-based field numbering. Each row allows **any** choice of the other 18 caps. The table reports strict lower endpoints with the next unit in the last place a strict upper endpoint.

| Independent family | Minimum maximum on A, U and the 199 | Minimum maximum on the 199 if A and U pass |
|---|---:|---:|
| Neither distinguished cap | 1.000086892201487476 | 1.000463391519682669 |
| Only $C_6$ | 1.000296155462567442 | 1.000997231291862187 |
| Only $C_5$ | 1.000622481943223506 | 1.001315472245326189 |
| Both | 1.000642529933265038 | 1.001328053742579458 |

Each entry has a unique optimizer. In the right column the same optimizer simultaneously minimizes every $T_i$ individually under the indicated constraints. In the three rows with a distinguished cap the lower bound there only uses A together with the indicated caps. The upper bound also checks U. All remaining 18 caps are strictly slack at every optimizer, so the table covers $2^{20}$ choices of component bounds. The verification output (`verified.log`) gives 40 decimal places, every active coordinate, and all 36 individual conditional optima.

For example, without caps and with A and U passing the optimum has
$$
 x_5=0.07816264168798242887\ldots,\qquad
 y_8=0.23140122582321370762\ldots
$$
with the two remaining weights at index 9. Both A and U equal one. The nine conditional minima are

| Event | Neither distinguished cap | Only $C_6$ | Only $C_5$ | Both |
|---|---:|---:|---:|---:|
| T1 | 1.000463391519 | 1.000997231291 | 1.001315472245 | 1.001328053742 |
| T2 | 1.000370203998 | 1.000887320278 | 1.001204298403 | 1.001216576597 |
| T3 | 1.000338005877 | 1.000855128903 | 1.001172153847 | 1.001184431865 |
| T4 | 1.000220210042 | 1.000756871034 | 1.001086536899 | 1.001098982102 |
| T5 | 0.999442049589 | 0.999982550220 | 1.000310529773 | 1.000323125023 |
| T6 | 0.999357313388 | 0.999888825725 | 1.000210101379 | 1.000222542504 |
| T7 | 0.999260857368 | 0.999787084565 | 1.000112877560 | 1.000125262505 |
| T8 | 0.998918168403 | 0.999450390773 | 0.999761021198 | 0.999773798092 |
| T9 | 0.999171045387 | 0.999696961515 | 1.000013877590 | 1.000026544751 |

An additional obstruction holds if A is omitted. For $C_5$ alone, U and T2 have sharp unique minimax $1.000163066820118554\ldots$. With both caps it is $1.000163987870920242\ldots$. The other 198 selected tenth-level classes and all other caps leave the appropriate value unchanged.

### Exactly which earlier tests are needed

For independent mixtures the minimum number of failures among the 199 depends on the tests required to pass. A count of 4 means T1 through T4 are forced, with 96 labels. A count of 8 means every numbered test except T8 is forced, with 288 labels. The displayed count can be achieved with every unforced class passing simultaneously.

| Required earlier tests | Neither distinguished cap | Only $C_6$ | Only $C_5$ | Both |
|---|---:|---:|---:|---:|
| Neither | 0 | 0 | 0 | 0 |
| A | 0 | 4 | 8 | 8 |
| U | 0 | 0 | 4 | 4 |
| A and U | 4 | 4 | 8 | 8 |

Each entry remains sharp with all the other 18 caps imposed. In particular, **the 199 by themselves can all pass with all 20 caps** in the independent family. This explains why one cannot drop the earlier events in the exclusion argument.

All the tables retain their values on including the 125 earlier ninth-level classes and the five parent tests as additional checks, subject to an important convention. One earlier class, B106, has exactly A's branch counts because its added vacancy is forced. When dropping A, drop that exact copy too. For the conditional optima all the added tests pass, including B106 when A is retained. For unconditional minimax, include the added tests in the objective. The unconditional minimax points need not pass A or U.

The count lower bounds with A follow from the individual optima above. With U and $C_5$, write $F_E$ for the cleared test at target one as defined below. For $i=1,2,3,4$ respectively,
$$
 F_{T_i}+w_i F_U+v_i C_5>0,\qquad
 (w_i)=(3.4,3.1,3.1,3.3),\quad
 (v_i)=(0.0005,0.0008,0.0008,0.0006).
$$
All 126 degree-two symmetric entries over $x$ and the six $y$ vertices for each combination exceed 0.0002. This proves four forced failures without using A.

Here are strict rational witnesses for the other direction. All unlisted mixture coordinates vanish except $x_9,y_9$, which complete the sums to one. Any subset of the listed requirements also holds.

| Earlier tests | Distinguished caps | Probability weights | Signed weights | Failures among 199 |
|---|---|---|---|---:|
| None | Both | $x_6=0.17$ | $y_7=0.26$ | 0 |
| A | Neither | $x_5=0.025$ | $y_8=0.275$ | 0 |
| U | $C_6$ | $x_5=0.834$ | $y_8=0.862$ | 0 |
| U | Both | $x_6=0.07$ | $y_7=0.107$ | 4 |
| A and U | $C_6$ | $x_5=0.051$ | $y_7=0.116$ | 4 |
| A and U | Both | $x_6=0.009$ | $y_7=0.0145$ | 8 |

The independent counts give a useful diagnostic. Without either distinguished cap, A, U and T1 form an inclusion-minimal obstruction. With both caps either A and T1 or U and T2 suffice. None of these facts excludes arbitrary shared exteriors.

## Joint mixtures and the refit

At each test write $a,b$ for the probability and signed masses on the first branch, $c,d$ on the second. Take each per unit occupied-root mass. Every probability denominator is positive. The response of a joint mixture is a weighted average of
$$
 R_{ij}=\frac{b_i c_j+b_j c_i-a_i d_j-a_j d_i}{a_i c_j+a_j c_i}.
$$
Indeed one may use weights $x_i x_j(a_i c_j+a_j c_i)$ over all ordered pairs and normalize their sum. In each numbered test the unique smallest unordered ratio is $(9,9)$ and is above one. The gap to every other entry exceeds 0.0017 in all nine cases. Every joint mixture other than $X_9$ gives some other diagonal positive weight. Thus all nine are uniquely minimized at $X_9$, and force at least nine failures and 336 labels. The 199-class sample attains that count at $X_9$. T1 gives the unique minimax value $1.001609852313599193138798062152\ldots$ there, unchanged by adding the earlier sample. Extending the upper bound to the complete shell uses the separate archived sweep. This audit does not rerun that sweep.

There is also a linear independence check. The matrix of the ten terminal laws on 28 selected event branches has rank ten already on the integer columns before dividing by their partition weights. The six old probability coefficient rows and the new refit row have rank seven. The seven signed rows also have rank seven. Full rank in each case is certified by elimination modulo 1000000007 after clearing denominators. Thus each refit array lies outside the corresponding **linear span** of the six earlier arrays. Alternative representations among these same ten laws cannot change which caps hold. This says nothing about representations in a larger set of terminal laws.

The refit passes the indicated events. Its largest response on the 199 is T1, $0.999752245136690423\ldots$. Adding earlier tests changes the maximum of this sample to A, $0.999760158058061028\ldots$. The archived shell maximum must keep its shell qualification.

## Independent proof of the optima

The proof in proof.py uses the active supports suggested by the earlier results. It evaluates normalized branch scores directly, eliminates one or two equalities, and proves strict monotonicity toward the active face followed by strict convexity on a line. This avoids relying on a local optimization or on the archived coefficient-sign outputs.

Divide each pair $a,b$ by $a_9$ and each pair $c,d$ by $c_9$ for that event. For a target $t_E$ define
$$
 F_E(x,y)=(c\cdot x)(b\cdot y)-(a\cdot x)(d\cdot y)
           -t_E(a\cdot x)(c\cdot x).
$$
Its sign is that of the response minus $t_E$. Unless A is omitted, take the anchor $V=A$. For the two additional minimax problems use $V=U$. Let $T$ be the test whose bound is sought. In minimax $T=T_1$ with A or $T=T_2$ without A, and the target for every active test is the crossing value. In the conditional problems the target for A and, when needed, U is one. The target for $T$ is its response at that crossing.

Write $e_i$ for a simplex vertex. Let $z=x_j$ for the index in this table. The crossing has $x$ supported on the indicated indices, and $y$ has at most two coordinates.

| Distinguished caps | $j$ | Active $x$ indices | Active $y$ indices | Mode in the log |
|---|---:|---|---|---:|
| Neither | 5 | 5, 9 | 8, 9 | 0 |
| Only $C_6$ | 5 | 5, 9 | 7, 9 | 3 |
| Only $C_5$ | 6 | 6, 9 | 7, 9 | 1 |
| Both | 6 | 5, 6, 9 | 7, 9 | 2 |

### No distinguished caps

At $x=(1-z)e_9+z e_5$ use the affine dependence on $y_8$ to set U equal to T1 for minimax or one for the conditional problems. Solve A equal to T1 or one respectively. For arbitrary $x$, write $F_{Ei}=F_E(x,e_i)$ and $\Delta_E=F_{E8}-F_{E9}$. Define
$$
 J_E(x)=\Delta_U F_{E9}-\Delta_E F_{U9}.
$$
This polynomial has degree at most three. Let $H=J_T+\kappa J_A$ where $\kappa$ will be an affine function of $z$. Put $Z_i=F_{Ti}+\kappa F_{Ai}$, $m=Z_9-Z_8$. The verified signs on the entire simplex are $\Delta_U,m,\kappa>0$ and
$$
 R_i=\Delta_U(Z_i-Z_9)+m(F_{Ui}-F_{U9})>0\quad(i=4,5,6,7).
$$
The remaining two $R_i$ vanish identically. Hence
$$
 H+\sum_i y_i R_i
 =\Delta_U(F_T+\kappa F_A)+mF_U.
$$
In particular all active tests at or below target imply $H\le0$.

### One or two distinguished caps

Take the first selected cap $h$ to be $C_5$ if available, otherwise $C_6$. Set $Y(x)=e_9+v(x)(e_7-e_9)$ by imposing $h(x,Y(x))=0$. This is affine because $h(x,e_7)-h(x,e_9)>0$ is constant. With two caps let $h_2=C_6$ and
$$
 b(x)=h_2(x,Y(x)),\qquad d=e_5-e_9,\qquad
 \gamma=b(e_5)-b(e_9)<0,\qquad
 \pi(x)=x-b(x)d/\gamma.
$$
With one cap take $\pi(x)=x$. For two caps $\pi$ enforces $b(\pi(x))=0$, leaves $x_6$ fixed and is constant along $d$. The line for the crossing is $x=\pi((1-z)e_9+ze_j)$, $y=Y(x)$. Set $V$ equal to $T$ for minimax or one for the conditional problems.

Define
$$
 J_E(x)=F_E(\pi(x),Y(\pi(x))),\qquad H=J_T+\kappa J_V.
$$
Here $J_E$ has degree at most two. With $Z_i=F_{Ti}+\kappa F_{Vi}$ put $G(x)=Z\cdot Y(x)$. In the two-cap case $G$ is quadratic along $d$ since $\kappa$ is constant in that direction. Thus
$$
 H=G(\pi(x))=G(x)+u(x)b(x),\qquad
 u(x)=-\frac{\partial_d G((x+\pi(x))/2)}{\gamma}.
$$
The midpoint derivative is the exact secant slope, even by continuity at zero displacement. In the one-cap case omit $h_2,b$ and take $u=0$. Choose $v_1$ so that
$$
 R_i=Z_i-Z_9+u(h_2(x,e_i)-h_2(x,e_9))
                   +v_1(h(x,e_i)-h(x,e_9))
$$
has $R_7=0$. Then $R_9=0$ and
$$
 H+\sum_i y_iR_i=F_T+\kappa F_V+u h_2(x,y)+v_1 h(x,y).
$$
The verifier proves $v_1,\kappa>0$, $u>0$ if used, and $R_i>0$ for the other four indices. Again the assumed inequalities give $H\le0$. The affine extensions $\pi,Y$ can leave their simplices during these polynomial identities. The actual crossing coordinates are all checked separately.

### Global signs and equality

In each case take $r$ at a bracketed crossing. The verifier uses exact integer midpoint-radius intervals with units $2^{-332}$, bisects to width at most $2^{-227}$, and checks opposite signs at the endpoints and nonzero denominators throughout that final interval. The intermediate value theorem supplies a root. Restrict $J_T,J_V$ to the line $(1-z)e_9+ze_j$ and call the results $f,g$. The crossing equations imply $f(r)=g(r)=0$ exactly. For the uncapped case this uses elimination of $y_8$ by $\Delta_U$. For both caps it uses $\pi^2=\pi$. Set
$$
 \kappa=-f'(r)/g'(r)+\sigma(z-r)
$$
with $\sigma=1/4$ for $C_6$ alone and $1/8$ otherwise. The derivatives are obtained by the exact four-point central difference for cubics. The derivative of $H$ along the line is zero at $r$ by construction. No equality is inferred from an interval containing zero.

For a degree-at-most-$n$ polynomial $Q$ on the simplex, homogenize it to degree $n$ using $\sum x_i=1$. Its symmetric tensor entries are computed from values at barycenters by finite differences,
$$
 B(i_1,\ldots,i_n)=\frac1{n!}
 \sum_{\varnothing\ne S\subseteq \{1,\ldots,n\}}
 (-1)^{n-|S|}|S|^n
 Q\left(\frac1{|S|}\sum_{a\in S}e_{i_a}\right).
$$
Repeated indices retain multiplicity. This follows by expanding the homogeneous multilinear form, where inclusion-exclusion retains precisely the $n!$ terms using every argument. Positive entries imply a positive polynomial on the simplex.

The degree bound $n$ for the certificate is four without distinguished caps and three otherwise. All multipliers or their positive factors and all four $R_i$ have degree at most $n-1$. The code checks their tensor signs. For the tensor of $H$ it checks two further strict inequalities.

* For each inactive $x_i$, every entry $n[B(i,S)-B(9,S)]$ is positive, where $S$ ranges over multisets of size $n-1$. Thus moving weight from $i$ to 9 strictly decreases $H$.
* Let $B_k$ have $k$ copies of $j$ and $n-k$ copies of 9. Every $n(n-1)(B_{k+2}-2B_{k+1}+B_k)$ is positive. This is the tensor of the second derivative on the active line, so that restriction is strictly convex.

After moving all inactive weights to 9, the two-cap case may also move the weight of 5 to 9 without changing $H$ because $\pi$ is constant along $d$. Strict convexity and stationarity now give $H\ge0$. Equality forces the stated $x$ support and $x_j=r$. The identities above force the stated $y$ support and equality of every active test and cap. In the uncapped case $\Delta_U>0$ fixes $y_8$. With a single cap $h=0$ fixes $y_7$. With two caps $b(x)=0$ first fixes $x_5$ since $\gamma\ne0$, then $h=0$ fixes $y_7$. This proves uniqueness without requiring prior uniqueness of the bracketed polynomial root. Direct evaluation of all remaining events proves the matching upper bounds.

## Lattice recount and replay

[The new counter](layers.cpp) uses $h=x+y+z$ on the radius-five ball, and applies the same transfer to both halves by point reflection. At fixed occupations of the $h=4$ layer it sums $h=5$ independently by multiplying the weights of allowed choices. The remaining graph uses one mask for blocked unprocessed sites in the current layer and blocked sites of the next layer. Each step removes one bit, permits occupation only if unblocked, and inserts the new blocked neighbors. Equal masks are merged. At the 19-site center a subset sum counts each half compatible with each center vacancy set. The dot product gives the partition weight. Transposed transfers recover the single-site occupancies from the contribution of each occupied transition. The normalization of terminal weight $a/b$ uses $b$ for vacancy and $a$ for occupancy. The independent product bound is checked for each profile before using four limbs for a half and eight for the full sum. Arithmetic overflow checks remain enabled.

The request converter (`input.py`) reads the three sets of event specifications. The model checker (`model.py`) derives the query by comparing the two pinned assignments, checks all 48 signed coordinate permutations, enumerates every legal additional pin on the five parent events, and reconstructs the two missing signed coefficients per vertex by exact root normalization. It checks all 504 previous placement intervals and all 189 polarized intervals. The counted data comprise 110 complete rows of one partition and 63 occupancies, plus 180 direct branch partitions for the nine tests. All 7,220 integers agreed. The single-CPU run (`trace.log`) used 451.5 CPU seconds and a peak 336,308 KiB of resident memory for the recount (`recount.txt`).

Run either command with assertions enabled. Saved mode needs Python 3.11 or newer. Full mode additionally requires a C++17 compiler, GMP and GMPXX with 64-bit limbs. The recount is single-threaded.

~~~sh
bash a11hull/run.sh pkg10 saved
bash a11hull/run.sh pkg10 full
~~~

I used the previous archive for problem definitions, proposed active supports, event requests and weights. No earlier verifier is imported. The work addresses the six-point families and selected tests only. I did not independently verify the full lower-layer or shell sweeps, the other shared-exterior budgets, the unrestricted ten-pin feasibility question, or infinite-volume mixing.
