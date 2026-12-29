# Extremal boundary influence at distance six

Let $S_i$ be the Manhattan sphere of radius $i$ in $\mathbb Z^3$ and $B_i$ its closed ball. Retain any induced interior $0\in H\subseteq B_5$ and any boundary $C\subseteq S_6$. Give all retained vertices activity one. In the [same convention as distance five](../five/README.md), the **largest possible difference** between root occupation probabilities under two assignments on $C$ is

$$
p_4-p_5 =
\frac{38720742310318440470717921}{93680892710744329246381921}
-\frac{25838122265672122154463086309841924194588480}{538299430260151344327134383639215551021991226}
=0.365326397358\ldots ,
$$

where $p_i$ is the root probability in the full $B_i$. Equality holds exactly when $H=B_5$ and every site of $S_5$ has a neighbor in $C$. In particular the full interior is the unique maximizer when the whole ambient sphere is required. Allowing boundary omissions creates ties.

## Proof and verification map

Pinning all of $C$ occupied and all of $C$ vacant gives the two extremes by bipartite monotonicity. In the upper endpoint delete all of $S_5$, and in the lower one fill all of $S_5$. Each change can only enlarge the difference. We now compare the resulting fourth- and fifth-ball probabilities with common omissions inside $B_4$.

1. The [inner-shell proof](inner.md) bounds the difference by $0.365326397$ whenever any site in the first two shells is absent. With the first two shells full, it gives the same bound for more than 16 third-shell omissions.
2. For the remaining cases classify the third-shell omissions by the counts of shapes 300, 210 and 111, where a shape lists the absolute coordinates in decreasing order. The [profile calculation](screen.md) eliminates 530 of 630 profiles with arbitrary fourth-shell omissions.
3. The 100 remaining profiles include the empty one. The argument below proves strict loss for every nonempty set of fourth-shell omissions when the first three shells are full.
4. For the 99 nonempty profiles, the [sharper tilt estimate](tilt.md) and the [comparison using subsets of the omissions](mixed.md) combine two lower bounds on the fifth-ball probability. The [integer check](mixed.out) gives a positive remainder for every profile and covers every placement under signed coordinate permutations.

The threshold in steps 1, 2 and 4 is strictly below $p_4-p_5$. Only the full $B_4$ remains. With $B_4$ full, any missing fifth-shell site strictly raises the low probability and failure to cover a fifth-shell site strictly lowers the high one. Both assertions follow by strict influence along a shortest path. This proves the equality statement.

Run `python3 verify.py radii` from the repository root to recompile all programs and regenerate the integer evidence, including the 30 families of counts in the final comparison. The [verification guide](../../VERIFICATION.md) lists dependencies and resource requirements.

## Every subset of the fourth shell with the inner ball present

Let $S_i$ be the $\ell^1$ sphere in $\mathbb Z^3$, and $B_i$ its closed ball. Write $p_i(D)$ for the unit-activity hard-core occupation probability at the origin in $B_i\setminus D$, where $D\subseteq S_4$, and $p_i=p_i(\varnothing)$. If $D$ is nonempty then

$$p_4(D)-p_5(D)<p_4-p_5.$$

Below is the fourth-shell loss calculation. The fifth-shell calculation in the companion checker supplies the other column. All entries are in millionths. A shape lists the absolute coordinates in nonincreasing order.

| Shape of deleted site | Minimum $p_4$ loss | Maximum $p_5$ loss |
|---|---:|---:|
| 400 | 124 | 74 |
| 310 | 585 | 405 |
| 220 | 895 | 598 |
| 211 | 1693 | 1009 |

These are additive bounds from the full region for the whole deletion set. The lower bounds are needed only if $p_4(D)>0.38$. Indeed $p_5(D)\ge1/65$ by comparison with the star. Thus $p_4(D)\le0.38$ already gives a strict inequality.

## Verification

From this directory, with Python 3, a C++17 compiler and GMP, run

~~~sh
g++ -std=c++17 -O3 data.cpp -lgmpxx -lgmp -o data
./data > regenerated.txt
cmp regenerated.txt counts.txt
python3 verify.py
~~~

The C++ transfer sweeps even vertices in decreasing coordinate sum with a lexicographic tie break. Each state records which odd neighbors have an occupied processed neighbor. An even site can be absent or present. On the last even neighbor of an odd site, multiply by two exactly if that odd site is still unblocked. A separate power of two handles isolated odd sites. The three-word addition checks for carry beyond 192 bits. The program never requires more than 64 live odd positions and checks that condition. The stored data give the partition counts used below. Python uses exact rational arithmetic and explicit one-sided approximations. Keep assertions enabled.

## Reduction to a measure on the second shell

Use the usual bipartite hard-core order, in which increasing the available sites of one parity increases occupancies of that parity and decreases occupancies of the other. This follows by complementing the odd spins and applying the FKG lattice condition. An absent site means a pin to vacancy. The arguments remain valid with any specified vertices deleted.

Remove the origin and first shell. On $S_2$, let $X$ be the set of vacant sites and $\nu_D$ its law in the remaining graph. Write $T_A=N(A)\cap S_2$ for $A\subseteq S_1$. First sum over which sites of $S_1$ are occupied. This gives

$$\frac1{p_4(D)}=1+\sum_{A\subseteq S_1}\nu_D(T_A\subseteq X).$$

For $j\in S_3$ put $F_j=N(j)\cap S_2$, $K_j=N(j)\cap S_4$, $I_j=1_{F_j\subseteq X}$, and $Y=\{j:I_j=1\}$. Summing over the two outer shells gives the weight $Z_D(Y)$, the number of independent sets on $Y\cup(S_4\setminus D)$. In particular $\nu=\nu_\varnothing$ is log-supermodular in $X$. This follows from the FKG lattice condition and its preservation under marginalization. It also follows directly since the ratio $Z_\varnothing(Y\cup\{j\})/Z_\varnothing(Y)$ is at least one and increasing in $Y$, and $Y(X\cap X')=Y(X)\cap Y(X')$ while $Y(X\cup X')\supseteq Y(X)\cup Y(X')$.

## Comparison with an explicit tilt

Let $b_{jk}$ equal the following integers divided by 10,000, indexed by the shapes of $j$ and $k$.

| $j$ | $k$ | Numerator |
|---|---|---:|
|300|400|298|
|300|310|270|
|210|310|548|
|210|220|519|
|210|211|441|
|111|211|879|

Set $b_j=\sum_{k\in K_j\cap D}b_{jk}$ and $B=\sum_j b_j I_j$. The quotient

$$\frac{Z_D(Y)}{Z_\varnothing(Y)}\exp\left(-\sum_{j\in Y} b_j\right)$$

is increasing in $Y$. To check one increment, let $j\notin Y$ and let $R$ and $R'$ be the probabilities that all available neighbors of $j$ in $S_4$ are vacant before and after deleting $D$, using the graph with third shell $Y$. The required inequality is $(1+R')/(1+R)\ge e^{b_j}$. Deleting even sites increases the occupation odds of the odd vertex $j$, so $R'\ge R$. If $r=|K_j\cap D|>0$ then $R'\ge l=2^{r-|K_j|}$ by conditioning on third-shell occupations.

If $r=1$ with deleted neighbor $k$, first delete $k$ alone. Its deletion replaces $R$ by $R/\Pr(k\text{ vacant})$. This probability of vacancy is bounded above by $u_{jk}$, its value with every site of $S_3$ except $j$ present and all of $S_4$ present. Thus $R\le u_{jk}R'$ and $(1+R')/(1+R)\ge(1+l)/(1+u_{jk}l)$. If $r\ge2$, bound $R$ above by its value with all other sites of $S_3$ and all of $S_4$ present. The records marked `k` and `j` give these two upper bounds. The verifier checks the claimed increment against the exponential for every local deletion pattern.

Let $\nu_s$ be $\nu$ tilted by $e^{sB}$ for $0\le s\le1$. Each $I_j$ is supermodular, so $\nu_s$ is log-supermodular. The preceding quotient is the density of $\nu_D$ relative to $\nu_1$ up to normalization. It is increasing in $X$. Positive association therefore gives $\nu_D(T\subseteq X)\ge\nu_1(T\subseteq X)$.

## Uniform lower bound on the gain

Write $u_v$ for the largest conditional vacancy of $v\in S_2$ under $\nu$, attained by setting the other second-shell sites vacant. The records marked `v` give these probabilities. The sum of all possible $b_{jk}$ with $v\in F_j$ is at most $0.92$, checked by enumeration. Hence each conditional vacancy probability under $\nu_s$, also with only partial conditioning, lies in

$$\left[\frac12, U_v(s)\right],\qquad U_v(s)=\frac{u_v e^{0.92s}}{1-u_v+u_ve^{0.92s}}.$$

This follows by comparing conditional odds. Without the tilt, a vacancy is at least as likely as an occupation. The tilt can increase the odds of vacancy by at most $e^{0.92s}$.

For the event $E=\{T\subseteq X\}$, differentiate its log probability under $\nu_s$. Its derivative is $\sum_j b_j[\nu_s(I_j=1\mid E)-\nu_s(I_j=1)]$. By association the conditional term is at least $\nu_s(F_j\setminus T\subseteq X)$. By the conditional upper bound the unconditional term is at most this same quantity times $\prod_{v\in F_j\cap T}U_v(s)$. The difference is consequently bounded below by

$$2^{-|F_j\setminus T|}\left(1-\prod_{v\in F_j\cap T}U_v(s)\right).$$

Integrate from 0 to 1, use $e^x\ge1+x$, and multiply by the unperturbed event probability. This proves

$$\frac1{p_4(D)}-\frac1{p_4}
\ge\sum_{k\in D}\sum_{j:k\in K_j} b_{jk}
\sum_{A\subseteq S_1}\nu(T_A\subseteq X)2^{-|F_j\setminus T_A|}
\int_0^1\left(1-\prod_{v\in F_j\cap T_A}U_v(s)\right)ds.$$

The records marked `W` give counts for $T_A$ in first-shell lexicographic mask order. The integral uses 32 right endpoints of a decreasing integrand rounded down, with the exponential rounded up by its first twelve terms and a geometric bound on the remainder. Multiplication by $p_4 p_4(D)>0.38p_4$ gives the stated lower bounds. The companion fifth-shell bounds then prove the strict inequality.

### Other inner regions

The tilt proof applies verbatim after deleting further sites of $S_1,S_2,S_3$, with the appropriate intersections, baseline counts and sums only over present sites. The tabulated four numerical constants above were checked only for the intact inner ball.

## Upper bound on the fifth-shell loss

Delete the members of $D$ one at a time, starting with all its sites of shape 400. Write $P$ for the current root probability, $R$ for the occupation odds at the site $k$ about to be deleted and $R^o$ for its odds conditional on the root being occupied. Conditioning on vacancy at $k$ gives

$$
P-P_{\rm after}=P\,\frac{R^o-R}{1+R^o}.
$$

Since all deleted sites are even, $P\le p_5<481/10000$ and $R\le R^o$. Both odds increase weakly when other available even sites are added. To bound the fraction from above we need a lower bound $a$ on $R$ and an upper bound $b$ on $R^o$.

- For 400, keep all nontips in the lower comparison, deleting every other 400. In the upper comparison keep the whole sphere. All nontips are still present at this stage.
- For the other three shapes, fix the retained peers, meaning the sites of $S_4$ at distance two from $k$. Delete all remaining sites of $S_4$ outside the test site and its peers for the lower comparison. Include them all for the upper comparison. Check every peer subset. The numbers of peers are 7, 6 and 8 respectively.

The lower comparison always leaves the origin free and the upper one requires it occupied. The integer transfer in [local.cpp](local.cpp) sweeps even sites in increasing coordinate sum, delaying the tested site and its peers. It counts both values of the tested site, using a sum over subsets of each peer mask to convert occupations to availabilities. Isolated odd sites cancel from the ratios. The two 128-bit limbs suffice since each entry counts assignments to a subset of the 231 vertices. Each upper comparison with all peers retained also reproduces the occupied-root count in [counts.txt](counts.txt). For every row the code checks $48100(b-a)/(1+b)$ strictly below the indicated upper bound in millionths. The bounds sum along the deletion sequence.

~~~sh
g++ -std=c++17 -O3 local.cpp -lgmpxx -lgmp -o local
./local > local-output.txt
cmp local-output.txt result.txt
~~~
