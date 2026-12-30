# Stationary feasibility at unit activity

**A finite separation, a refit, and a stronger obstruction.** The [signed construction](../joint/flow.md) requires stationarity of a whole law of physical recursions if strong spatial mixing fails. We tested a projection of those requirements. Three facts distinguish the levels of the calculation.

1. On 585 specified pairs of ordinary and signed local laws, **no mixture** passes a joint test. A square-frequency inequality, ordinary and signed moment transport, and the score all enter the [certificate](#a-pooled-test-on-585-columns). Dropping any one of five specified requirements restores feasibility.
2. A new [210-column solution](#geometry-and-additional-equations) passes that test and further balance equations. It shows that these averages alone leave room for a spurious obstruction. Even changing one signed coefficient in one of the first 585 columns already breaks the smaller separation.
3. A [second certificate](ordinary.md) excludes all 795 ordinary laws together, with arbitrary step probabilities, arbitrary changes of signed marks and a neighborhood of perturbations. It uses the incoming symbol and degree when transporting one- and two-site occupations. A physical two-ball violates the proposed drift outside this family.

These results do not decide strong spatial mixing at one. The [six walk inequalities](walks.md) are universal necessary conditions. The two separation certificates have explicit restricted domains.

The [independent pooled audit](audit/pool.md) proves that the minimum is unique and that deleting zero score alone restores feasibility. The [independent ordinary audit](audit/drift.md) classifies all 126 choices of four pairs. Five work, and no triple works when the same constants and singleton measurements are retained.

## Variables and transport

Use [the moving frame](../../mixing/README.md#which-branches-are-impossible) below the first edge. For a nonempty subset $S$ of the five directions let $H_S$ mean that all specified sites are occupied. A missing site makes this event impossible. The bit positions $0,1,2,3,4$ are $+X,+Y,-Y,+Z,-Z$. Write $P,D$ for the ordinary law and its signed response, $p$ for occupation at the current root $v$, and $s(K)=D(K\text{ vacant})/P(K\text{ vacant})$. Let $K_i$ contain $v$ and earlier present neighbors in the prescribed order. Then

$$
p_i=P(i=1\mid K_i\text{ vacant}),\qquad
a_i=s(K_i\cup\{i\})-s(K_i).
$$

Here $a$ is the step distribution. For an event in child coordinates pull it back under the turn and translation, writing $E_i$ for vacancy of $K_i$. The required next measurements are

$$
 P_i(H)=P(H\mid E_i),\qquad
 a_iD_i(H)=-p_i[D(E_i,H)-s(K_i)P(E_i,H)]/P(E_i).
$$

Every test function $f$ of the current data gives a residual $T_f=f-\sum_i a_i f_i$. A stationary law needs $\mathbb E T_f=0$. For the signed tests we evaluate the product in the displayed identity directly. We also require zero mean score $z=\log p+H(a)$ where $H(a)=-\sum_i a_i\log a_i$.

The 31 ordinary and 31 signed residuals use $f=P(H_S)$ and $D(H_S)$. By inclusion-exclusion they test the mean law and mean signed masses of the ordered star. The center is recovered by the flip identity on the all-vacant neighbor event. These are averages over the whole ensemble. In particular transporting $D(H_S)$ need not transport $\mathbf1_{\{d=4\}}D(H_S)$.

The [five-site reduction](../joint/projection.md) applies to all six earlier necessary statistics. Our atoms supply the entire radius-two joint law, so we can also evaluate pullbacks of the full star even when they condition on more sites. We do not assume arbitrary five-site moments are closed under rerooting. The [last certificate](ordinary.md) explicitly stays within the five-site budget on the parent.

## Where the columns come from

Each column is a single positive law and a single signed direction on a common geometry. The connected window contains $v$, its present neighbors and their present neighbors out to distance two. For each outer site $x$, use two numbers $n_{x,0},n_{x,1}$ and one response coefficient $r_x$.

- Choose a latent bit with probability $m/256$ of one. Given the bit $j$, assign independent outer occupations with probabilities $n_{x,j}/512$ as reference weights.
- For each such configuration include every compatible inner independent set with weight one. Normalize the whole sum once. This reweights the latent bit and outer law by the number of compatible interiors.
- Put $g=512\sum_x r_x X_x$ for outer occupation bits $X_x$. Set $C=\mathbb E(g\mid v=1)-\mathbb E(g\mid v=0)$ and $D(H)=\operatorname{Cov}(\mathbf1_H,g)/C$.

The [counter](atoms.py) verifies $C>0$. The root log-odds derivative is one. Since the tilt is supported on the second shell, both masses obey source-free flips at the root and first shell. Each ordinary exterior field is at most one half. The conditional probability of occupation at any free site given all others is at most one half, hence $k$ vacancies have mass at least $2^{-k}$.

The ordinary law is positively associated in staggered coordinates, also after pins. To see this, keep the latent bit and use positive occupations, negative vacancies and the latent bit as increasing coordinates. Each hard-core edge imposes an implication between bits. The latent-to-outer factor is log-supermodular since $n_{x,1}\ge n_{x,0}$. The product satisfies the finite FKG lattice condition. Equivalently, the monotone heat bath proof in [the signed construction](../joint/flow.md#compactness-of-local-responses) applies with one extra bit. The source $g$ is increasing. Vacancy increments for the first shell are nonnegative in every order and telescope to one. At the child the order of the two sublattices reverses and the negative sign in transport restores the orientation. Both paths around a square use the same variables under their respective conditionings. This provides local consistency only. These boundary weights are not certified to arise from an induced cubic exterior.

Each line of the input files gives a geometry index, $m$, then the triples $(n_{x,0},n_{x,1},r_x)$ for outer sites in lexicographic order. The files record the selected parameters, so the column search is unnecessary for verification.

## Geometry and additional equations

Start with incoming symbol zero and the back site absent. Carry missing offsets within distance two. Before a turn, delete the center and the earlier neighbors, translate and rotate into child coordinates, then forget offsets outside distance two. Fill unconstrained positions. Enumerate reachable states in discovery order starting with seed zero. This gives 22 labels after the seed. The rule can be tracked as an upper prediction along physical paths, with further omissions possible. The saturated geometry itself is a choice for constructing a trial ensemble.

Two other trial geometries retain the original predictor in parallel and add a single missing offset $(0,1,1)$ upon entry into predictor label 17 or 9 respectively. Its distance from the parent is three. Carry it along subsequent overlaps like any other hole. Each rule gives 32 labels after the seed. The [generator](atoms.py) verifies that every outgoing star agrees with the corresponding next label. Agreement on a retained overlap leaves open what happens if a forgotten site reappears.

For these trials, balance each geometry label $s$ and each exit $k$ from that label. The two functions are $\mathbf1_{\{\mathrm{label}=s\}}$ and $\mathbf1_{\{\mathrm{label}=s\}}a_k$. For $K_{ik}$ equal to $K_i$ plus $i$ and the earlier neighbors at the child, the incoming two-step mass is

$$
 a_i a_{ik}=p_i\big[s(K_{ik})-s(K_{ik}\cup\{k\})\big].
$$

Summing over $k$ gives $a_i$, so one exit equation per label can be omitted. The check confirms these dependencies on every column. The equations also include normalization, the 62 star residuals, transport of $\log p,H(a),p^3,(\log p)^2,\sum_i a_i^2$, and zero score. One can symmetrize the absolute frame uniformly over all 48 signed frames because each update acts by a fixed signed permutation given the relative state and exit. This gives zero mean displacement.

The fourth ensemble adds one signed test, $T_{\mathbf1_{\{d=4\}}D(H_{17})}$, where mask 17 specifies $+X,-Z$. Define the square excess using [the walk bound](walks.md) by

$$
 g_J=-\log p+J\log(0.90)-\log(4.25964),\qquad
 J=\mathbf1\{\ell<5+3\mathbf1_{\{d=5\}}\}.
$$

A stationary equality law must have $\mathbb E g_J\le0$.

| Input | Columns and equations | Extra hole rule | Mean squares | Early frequency | Mean $g_J$ |
|---|---:|---|---:|---:|---:|
| [First](atoms.txt) | 167 | None | 6.72116 | 0.30352 | +0.021405 |
| [Second](refit.txt) | 209 | 17 | 6.61355 | 0.29670 | +0.009445 |
| [Third](third.txt) | 209 | 9 | 6.42852 | 0.29575 | −0.000717 |
| [Fourth](fourth.txt) | 210 | 9 | 6.43250 | 0.29643 | −0.000623 |

Each has a strictly positive solution of its exact equations and clears the six earlier square and occupation thresholds. The second ensemble meets both new unconditional minimum frequencies but fails both entropy tradeoffs. The third and fourth pass all six walk tests. The fourth still has a residual strictly between $-0.007666314$ and $-0.007666313$ for ordinary occupation at $+Y$ restricted to four-child states. Thus the fourth fitted mixture fails an explicit necessary stationarity equation.

## A pooled test on 585 columns

Pool the first three ensembles and forget all their label equations. Keep normalization, the 62 star equations, mean score zero, transport of $\log p$ and the signed four-child pair equation. There are 66 equalities including normalization. Retain the earlier scalar tests and the new walk bounds.

**Theorem.** Subject to the 66 equalities, the minimum mean square excess obeys

$$
 0.000644255<\min\mathbb E g_J<0.000644256.
$$

The upper witness also meets all the other listed scalar tests. To prove the lower bound, take the [integer multipliers](prices.txt) divided by $10^9$. With $u$ the 65 residuals including the score, the checker verifies $g_J+\beta\cdot u>0.000644255$ separately on every column. Averaging proves the claim. The absolute coefficient sum including the objective is below 4538. In particular a feasible mean vector in these coordinates is at max-norm distance greater than $1.41\cdot10^{-7}$ from this convex hull. The upper bound uses the 66-column support marked `tight`.

The [other supports](supports.txt) verify the role of particular constraints. In each row only the specified condition from this pooled test is removed. All the other requirements of this test hold simultaneously.

| Removed condition | Positive columns | Resulting mean $g_J$, approximately |
|---|---:|---:|
| Square entropy inequality | 66 | +0.0016322 |
| Ordinary transport at $-Y$ | 65 | −0.0000840 |
| Signed transport at $+X$ | 65 | −0.0003872 |
| Signed four-child pair transport | 65 | −0.0058838 |
| Transport of $\log p$ | 65 | −0.0037716 |

These tests isolate individual dependencies in this finite problem. We do not claim an irreducible system of all 66 equalities.

### Changing just one signed coefficient

Number the pooled columns from zero. Keep them all and also allow copies of column 481, line 106 of [the third file](third.txt), with the coefficient at $(0,1,-1)$ changed from 132 to any real $r\ge r_0$. The ordinary law is exactly unchanged. This threshold refers to the stated normalization of the input coefficients.

- At $r_0=116.106883$ the [replacement support](ray-support.txt) meets the pooled test, with $-28\cdot10^{-12}<\mathbb E g_J<-26\cdot10^{-12}$. Index 585 is the changed column. The original column 481 receives zero mass.
- At $r_0=116.106884$ even arbitrary mixtures of these copies cannot pass. The [second multipliers](ray-prices.txt) divided by $10^{14}$ give a strict margin above $5\cdot10^{-12}$ on every original column and at the new endpoint.

For the continuous assertion, let $D_0$ be the normalized response at the higher endpoint, $D_1$ at 132. The unnormalized covariance and normalizing constant are affine in $r$. The latter is positive throughout the ray because its slope is nonnegative by association. Thus $D(r)=D_0+\alpha(D_1-D_0)$ for $\alpha=(r-r_0)C(132)/[(132-r_0)C(r)]\ge0$. All priced measurements except entropy are affine in $\alpha$, including the products $a_iD_i$. The score multiplier is negative, so the priced excess is convex in $\alpha$. At zero its entropy derivative uses $-\sum_i(a_{1,i}-a_{0,i})\log a_{0,i}$ over present exits. The checker proves that the full derivative is positive. The tangent bound proves the separation for the entire ray. This brackets the threshold for the nested family allowing all $r\ge r_0$.

## Reproduce

Run `bash consistency/feasibility/replay.sh` at the repository root. This needs Bash, Python 3.11 or later, GNU core utilities and GNU C++17. No LP solver is required. See the [verification argument](arithmetic.md), [recorded mixture checks](verified.log), [ordinary drift](ordinary.log) and [walk replay](walk.log).
