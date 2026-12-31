# A complete turn without a history census

At activity one consider an ordered recursion on a finite induced region of the cubic lattice. At a nonroot source with four children take the incoming direction as $X$. Its possible arms are $X,Y,-Y,Z,-Z$. Call $X$ straight and the others turns. Use the [moving-frame orders](../../../../../../mixing/README.md#which-branches-are-impossible). The only ordering property needed here is that after a turn, the exit along the old $X$ comes last if present. Indeed it has destination symbol 1.

Mark **every** route through a turn with at most three exits to a site also touching a different present arm. Let $J$ be this indicator and $g=1.1153$. Write $p_i$ for an arm occupation and $p_{ix}$ for its exit occupations, all computed with their actual ordered deletions. Then
$$
\sum_i p_i \sum_x g^{J(s,i,x)} p_{ix} \le 0.999982.
$$
A leaf arm may use $1/16$ as its inner sum. The bound holds with no condition on the previous symbol, shell size or past length beyond having an incoming edge. It covers $E_{9,6}$ by decreasing some multipliers to one. It also passes to limits of these physical recursions by continuity.

## The one geometry that needs a comparison

On an arm with $d$ exits put $v_j=1-p_{ij}$, $Q=\prod_j v_j$, and let $c_j$ be $g$ at each of its $r$ marked exits and one elsewhere. Its contribution is $F=Q\sum_j c_j(1-v_j)/(1+Q)$. For $d>0$, a cap $M$ works if
$$
\left(\sum_j c_j-M\right)^{d+1}\le (d+1)^{d+1} M g^r
$$
when $M<\sum_j c_j$. Apply arithmetic–geometric mean to $M/Q$ and the $d$ terms $c_jv_j$. A leaf contributes $1/32$. These checks give the following caps in millionths.

| Exits | 0 marks | 1 mark | 2 marks | 3 marks |
|---|---|---|---|---|
| 0 | 31250 | | | |
| 1 | 171573 | 191356 | | |
| 2 | 211786 | 224487 | 236204 | |
| 3 | 229981 | 239541 | 248389 | 256498 |
| 4 | 240369 | | | |
| 5 | 247088 | | | |

Two distinct arms share an exit only when perpendicular. Then the only possible shared site is their sum, as the source is deleted. Its availability is common to both routes since previous arms are in the first shell. If the straight arm is missing, each arm has at most two shared exits, giving $4(248389)=993556$.

Otherwise there are opposite turns $A,B$ and a third turn $T$ perpendicular to both. The straight arm has cap 247088, $A,B$ each have cap 248389 and $T$ has cap 256498. Their sum is 1000364. Missing any one of these four maximal types costs at least 1301, leaving at most 999063. Thus we need only the case of five straight-arm exits and three exits on each turn, with all five perpendicular pairs sharing a corner. On each turn the corner shared with the straight arm comes last. Each of $A,B$ has one private exit among its first two, while the first two on $T$ both go to shared corners.

## A transfer between two arms

For one corner let $x$ be its occupation on the earlier arm. On the later arm write $y$ for its ordered occupation and $a$ for the occupation of the preceding exit if the corner comes second. If the corner comes first take $a=0$. With $Q'$ the later arm's product of vacancies,
$$
x\le R=\frac{(1-a)y+a/2}{1+Q'}.
$$
To see the signs directly, order occupation variables increasingly on the corner's parity class and decreasingly on the other. The hard-core constraint is then an order inequality across each edge. The uniform law on its solutions is log-supermodular, since these solutions are closed under coordinatewise minimum and maximum. Positive association gives nonnegative occupation covariance within a class and nonpositive covariance across classes. This argument applies again after each deletion, which equals conditioning on vacancy.

Undoing the earlier arm's preceding exit deletions therefore weakly raises the corner occupation. Deleting the intervening arms also weakly raises it. The resulting graph is precisely the one used to compute the later arm's occupation. The corner requires that arm vacant, with probability $1/(1+Q')$. After removing the arm, a preceding exit is vacant with probability $1-a$. If occupied, the conditional corner occupation is at most $1/2$ by the injection removing the corner. This proves the bound. When the corner comes first, we can substitute the ordered occupation of **any** other exit for $a$ in the upper bound, since $y\le1/2$.

Subtract $\mu x$ from the earlier contribution and add $\mu R$ to the later one. The sum can only increase. If $T$ comes before both $A,B$, transfer both corners from $T$, using each later arm's private exit for $a$. Otherwise transfer one corner from an earlier member of $A,B$ to $T$, using the other of its first two exits for $a$. This last choice allows the preceding exit to be marked.

| Earlier arm | Later arms | $\mu$ | Earlier cap | Each later cap | Full total |
|---|---|---|---|---|---|
| $T$ | $A,B$ | 0.0143 | 247960 | 252467 | 999982 |
| One of $A,B$ | $T$ | 0.0200 | 242129 | 262113 | 999719 |

The total includes the straight arm and any untouched turn. The two transfers from $T$ require no independence, since each inequality holds in the same ordered recursion.

## Four supporting planes

For a modified arm contribution $F^*$ certify the nonnegativity of $D=(M-F^*)(1+Q)/Q$ on $[1/2,1]^3$. Write $D_0=M-\sum_j c_j(1-v_j)$. On an early arm with $m$ transfers, index the selected corners first. On a late arm index the corner first and the auxiliary exit used for $a$ third, irrespective of their actual order. Then
$$
\begin{aligned}
D_{\rm early}&=D_0+\mu\sum_{j=1}^m(1-v_j)
   +\frac{M+m\mu}{Q}-\mu\sum_{j=1}^m\frac{v_j}{Q},\\
D_{\rm late}&=D_0+\frac{M-\mu/2}{Q}
   -\frac{\mu v_3}{2Q}+\frac{\mu v_1v_3}{Q}.
\end{aligned}
$$
The first-position formula with $a=0$ is $D_0+(M-\mu)/Q+\mu v_1/Q$.

Each expression is affine plus $b/Q$ and terms $b_J/\prod_{j\in J}v_j$ for proper subsets $J$. Conjugate its Hessian by $\operatorname{diag}(v)$ and multiply by $Q$. The full reciprocal term contributes $b(I+\mathbf 1\mathbf 1^\top)$. A proper term contributes
$$
b_J\prod_{j\notin J}v_j\,
\big(\operatorname{diag}(\mathbf 1_J)+\mathbf 1_J\mathbf 1_J^\top\big).
$$
The matrix in parentheses is positive semidefinite of norm at most three. Hence $b>3\sum_{b_J<0}|b_J|$ implies convexity. It holds in every row. A single tangent at a rational point $u$ then suffices. Minimize
$$
D(u)+\sum_j\partial_j D(u)(v_j-u_j)
$$
by taking $v_j=1/2$ for positive derivatives and one otherwise. In billionths, rounded down, the early and late minima are 2445 and 2153 for the first row, 3924 and 372 for the second. The rational points only propose supporting planes. No accuracy assumption about a minimizer is needed.

## Consequence for first returns

Take the original event or the enlarged one, fixing the same indicator $I$ throughout and setting it to zero unless the source has four children. After an incoming edge $u\to s$ put
$$
Z_s=\sum_i p_i g^{I(u,s,i)},\qquad h_s=p_s\sqrt{Z_s}.
$$
Use $I=0$ at a fresh start and $Z_s=1/16$ at a leaf. At a nonleaf let $\sqrt{C_s}$ be the sum of the numbers
$$
t_i=p_s g^{I(u,s,i)/2} h_i/h_s,\qquad \pi_s(i)=t_i/\sqrt{C_s}.
$$
Cauchy–Schwarz gives $C_s\le\sum_i p_i Z_i$. The four-child bound applies to the right side. At all other degrees the separate unmarked caps give $0.247088\deg(s)$.

Along a first-completion path $\xi$ ending at $y$ the multiplier occurs once. At $y$ the preceding vertex has at most three children and cannot initiate a new pair, so the terminal weight is fresh. Multiplication gives
$$
\left(\prod_{z\prec y}p_z\right)\frac{h_0(y)}{h_0(s)}
=\Pr_s^\pi(\xi)\sqrt{\frac{\prod_{z\prec y}C_z}{g}}.
$$
First completions are prefix-free, including paths ending at a leaf. For $F$ five-child and $L$ at most three-child strict ancestors, $5F\le7L+2$ gives a factor below $0.9878$. Indeed for $a=1.235440$ and $l=0.741264$ we have $a^7l^5<1$ and $a^2<(g\cdot0.9878^2)^5$. This bounds the restricted sum over every length. The unrestricted contribution from the other paths remains open.

Run `python3 -IB tangent.py` in this directory. The [rational check](tangent.py) also verifies the two first-position rows of the [original complete-turn table](../README.md#conditional-inequalities-on-a-shared-corner). See the [recorded output](tangent.log).

## Optional census for the original event

The bound above needs no count. To check the count separately, take at least five preceding edges. Index a source by its last symbol $l\ne0$ and missing arm $h$. Write $e=(X,Y,-Y,Z,-Z)$ and $R_j=-X+e_j$ for $j=1,2,3,4$. Start with the ambient second shell touching the four present arms. Apply the exclusions below to that set. Each row supplies a maximal allowed set and a witness word after an initial root edge with symbol record zero.

| Index | Exclude | Word |
|---|---|---|
| $l=1$ | All $R_j$ | `00001` |
| $l=2$, $h\ne2$ | $R_1,R_2,R_3$ | `00002` |
| $l=h=2$ | $X-Y$ | `00022` |
| $l=h=2$ | $R_1$ | `02212` |
| $l=3$ | $R_1,R_2$ | `00033` |
| $l=4$ | $R_1,R_2$ | `00004` |

For necessity the last two predecessors are $v=-X$ and $w=-X-Y$, so $R_2$ is absent. Symbol 1 at $v$ comes last, deleting every $R_j$. Symbols 3 and 4 come after the straight step, deleting $R_1$.

Suppose $l=2$ and the incoming symbol at $v$ is $i$. The frame at $v$ has first axes $Y,-X$. For $i=0,3,4$ the order at $v$ deletes $R_1,R_3$ before the last step. In detail, the old negative third direction precedes 2 for $i=0$, the positive third direction for $i=3$, and both for $i=4$. The sign bit reverses the third axis for $i=0$ and preserves it for $i=3$.

For $i=1,2$ the first axis at $w$ is $-X$. Hence the predecessor of $w$ is $t=-Y$ and $h=2$. If $i=1$, the straight step at $v$ precedes the last step, deleting $R_1$. If $i=2$, the second axis at $w$ is $-Y$. A turn from $t$ to $w$ would force the first axis at $t$ to be $-Y$, making the predecessor of $t$ the source itself. Thus the step from $t$ to $w$ is straight and the predecessor of $t$ is $X-Y$. This proves the exclusions.

For sufficiency the [census](census.py) follows the six words and checks the deleted sites in the final frame. Keep the prescribed path, available arms and any subset of the surviving visible set as an induced graph. The root takes its specified edge first. No extra deleted sites become visible, and the desired steps survive because the checker even counted absent earlier neighbors as deleted.

Run `python3 -IB census.py` to reproduce the [counts](census.log). The check enumerates all subsets, deduplicating within each $(l,h)$. It counts one extra path for each shared site and applies both degree-three exceptions using the destination symbols. It finds 21 maximal sets, 204800 labeled masks, 114969 marked masks and 547 sorted arm lists. For the 25 exceptional cases the two first-position rows cover 20 and 2 masks respectively, and the two-corner row covers the other 3.
