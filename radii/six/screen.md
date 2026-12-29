# A finite reduction with the inner two shells present

Let $M\subseteq S_3$ and $D\subseteq S_4$ be the missing sites, and $p_i(M,D)$ the root probability on $B_i\setminus(M\cup D)$. The inner-region check leaves $|M|\le16$ here. Classify $M$ by counts $m=(m_0,m_1,m_2)$ of shapes 300, 210 and 111. The shape totals are $n=(6,24,8)$ and the outward degrees are $d=(5,4,3)$.

Run the following in the directory of the checker.

~~~sh
g++ -std=c++17 -O3 screen.cpp -o screen
./screen > new.txt
cmp remaining.txt new.txt
~~~

The output has 100 lines, one for each profile requiring a further check among 630 tested. Each line records $m$ followed by $10^9 q$. The other 530 profiles satisfy $p_4(M,D)-p_5(M,D)<0.365326397$ for arbitrary $D$.

## The two sides of the comparison

Let $\delta=0.365326397$. The integer $10^9q$ is an upper bound on $10^9(p_4(M,\varnothing)-\delta)$. The checker takes the minimum of the radius-two bound, the covariance bound and the local conditional-vacancy bound used in the inner-region check. The local calculation has form $1/p_4\ge w-\sum_{j\in M}d_j$. Apply that bound to every signed coordinate permutation of $M$ and average it **before** taking reciprocals. Symmetry of the left side permits replacing each $d_j$ by its average over the site shape.

Write $h_j=|N(j)\cap D|$ and $H_i=\sum_{j\in S_3\setminus M,\ \mathrm{type}(j)=i}h_j$. The fourth-shell loss proof applies here with $\nu(T_A\subseteq X)\ge2^{-|T_A|}$, by conditioning on shell three. The starting root probability is at least the full-ball $p_4$. A competitor requires the final root probability to exceed $0.397$ because $p_5(M,D)\ge p_3(\varnothing,\varnothing)>0.03186$. Substituting these lower bounds and the smallest multiplier for each third-shell type in the fourth-shell proof gives

$$p_4(M,D)-\delta \le q-\sum_i \ell_i H_i,
\qquad 10^9\ell=(55\,000,187\,000,445\,000).$$

## The fifth-shell polynomial

For $U\subseteq S_3$ let $A(U)$ and $B(U)$ be the occupied-root count and total count on $B_3\setminus U$, each multiplied by $2^{|U|}$. Expand them as $A(U)=\sum_{J\subseteq U}a_J$ and $B(U)=\sum_{J\subseteq U}b_J$. Equivalently $a_J,b_J$ count the configurations on the full $B_3$ in which each site of $J$ has an occupied second-shell neighbor, with the root occupied or unrestricted respectively. Indeed deleting $U$ after the stated rescaling gives a factor two for each touched site of $U$.

Let $K$ denote the random occupied subset of $S_4\setminus D$ in the hard-core law on $(S_3\setminus M)\cup(S_4\setminus D)\cup S_5$. Write $U=M\cup(N(K)\cap S_3)$. Summing first over $K$ shows that

$$p_5(M,D)=\frac{\mathbb E A(U)}{\mathbb E B(U)}.$$

For example the exterior weight of $K$ is proportional to $2^{-|N(K)\cap S_5|-|U|}$, accounting for the rescaling exactly. Put $V=B(\varnothing)$. It suffices to show

$$\frac{\mathbb E[A(U)-qB(U)]}{V}+\left(\sum_i\ell_i H_i\right)\frac{\mathbb E B(U)}{V}>0.$$

The checker computes all coefficients through degree five by inclusion-exclusion from subset sums. At higher degree it keeps every possible negative coefficient of $A-qB$. To see completeness, $q<0.086$ and second-shell occupations touching at least three first-shell sites give root probability at least $1/9$ after the first shell is summed. For a negative coefficient, a witness must therefore touch at most two first-shell sites. Enumerating the 15 pairs suffices, including every subset of third-shell sites touched by the second-shell sites allowed for each pair. All negative coefficients are included with the worst possible multiplier one. Use the nonnegative part for the rest. A lower bound for $\mathbb E B(U)/V$ follows from $U\supseteq M$, taking the smallest coefficients of each shape composition through degree five.

## Cover probabilities and sorted sums

For $j\notin M$ of type $i$ the probability that $j\in U$ is bounded below by $x_i(1-h_j/r_i)$, where

$$x=(0.08074,0.06389,0.04755),\qquad r=(4.64,3.79,2.91).$$

By parity monotonicity one may delete every fourth-shell site other than the available neighbors of $j$, and restore every third-shell site. The routine `check_cover` enumerates the resulting at most five even sites, summing their weights $2^{-|N(K)|}$, to verify each local bound. Cover events are positively associated by FKG. Thus the probability $J\subseteq U$ is at least

$$y_J\max\left(0,1-\sum_{j\in J\setminus M}h_j/r_{i(j)}\right),
\qquad y_J=\prod_{j\in J\setminus M}x_{i(j)}.$$

For every fixed shape composition $k$ of $J$, the composition $u$ of $J\cap M$ occurs $\prod_i\binom{m_i}{u_i}\binom{n_i-m_i}{k_i-u_i}$ times. Arrange these groups by decreasing $y_J$, rounded down. Decompose these weights into nonnegative differences of successive levels times indicators of prefixes of whole groups. For a prefix of size $c$, let $D_i$ be the sum of $k_i-u_i$ over its terms counting multiplicity. Each of the $n_i-m_i$ retained sites occurs equally often in that prefix. The total remaining weight of this prefix after the factor in parentheses is at least

$$z=c-\sum_{i:n_i>m_i}\frac{D_i H_i}{r_i(n_i-m_i)}.$$

For nonnegative coefficients $v_1\le\cdots\le v_s$ sorted over **all** sitesets of composition $k$, any such allocation of total mass at least $z$ with individual weights in $[0,1]$ has weighted sum at least $\sum_{l=1}^t v_l+(z-t)v_t$ for every $1\le t\le s$. This follows by subtracting $v_t$ from every coefficient and using the unit cap on negative differences. Zero is also valid. The verifier tries several choices of $t$ to find a certificate. Every resulting expression is affine in the three $H_i$. Taking the worst endpoint in $0\le H_i\le(n_i-m_i)d_i$ proves the claim when the result is positive.

The checker uses denominators $10^9$ and $10^{11}$, rounding gains down and charges up. Integer products for the weighted estimates use signed 128-bit arithmetic. The 630 choices are the nonnegative shape counts within their respective capacities and of sum at most 16.
