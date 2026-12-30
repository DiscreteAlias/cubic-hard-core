# A five-site obstruction independent of the signed response

Keep the 795 [ordinary radius-two templates](README.md#geometry-and-additional-equations), with the incoming symbol and order. Allow any step distribution, even one unrelated to a signed response. We now use one-site and two-site occupations grouped by **both** the number of available children and the incoming symbol. These tests rule out every mixture of the templates and an explicit neighborhood of them.

The [independent audit](audit/drift.md) verifies every edge by a second calculation and proves that exactly four pairs suffice in this family of linear tests.

## Edge measurements

At a state $x$ let $l$ be the previous symbol and $d$ the number of children. For a bit mask $S$ put $m_S=P(H_S)$, the probability that all selected neighbors are occupied. Bits 0 through 4 represent $+X,+Y,-Y,+Z,-Z$ in the current frame. The empty mask has value one. A missing neighbor selected in $S$ makes $m_S=0$.

Use all five singletons and nine pairs, omitting only the pair $+X,-Y$ (mask 5). An edge has the two labels $(l,d)$ and the fourteen probabilities at each end. At child $i$ use incoming symbol $i$, its degree after deletions, the rotated frame, and the true law conditional on vacancy of the current root and earlier neighbors. All geometry outside these two labels is ignored once the moments have been evaluated.

**Five-site sufficiency.** For a child event, inclusion-exclusion requires vacancy masses on subsets of $K_i\cup S$ with $K_i$ the root and up to four earlier neighbors. An adjacent pair $u,w$ in any such vacancy set can be removed recursively by

$$
 P(K)=P(K-u)+P(K-w)-P(K-\{u,w\}).
$$

If an independent subset contains the root it cannot contain any earlier neighbor. Otherwise its size is at most five unless there are four earlier neighbors and a pair in $S$. In that case the chosen exit is the last, $+Y$ in the **parent** frame. Among the child's five directions only straight and the negative of its new $Y$ axis can avoid adjacency to all four earlier neighbors. Indeed its new $+Y$ is the old straight direction, and the two remaining transverse directions are the old signed $Z$ directions. These three all lead to sites adjacent to earlier neighbors. The exceptional pair was omitted. This argument applies to arbitrary holes. The [checker](ordinary.py) additionally enumerates all six-subsets for each nonzero term on the supplied instances.

## A strict decrease on every listed edge

Use [the integer coefficients](drift.txt) with the mask order in the first line. In each subsequent line the first two entries are $(l,d)$ and the remaining entries are $c_{l,d,S}$. Unlisted labels have zero coefficients. Set

$$
 V(x)=\sum_S c_{l,d,S}\,m_S(x).
$$

The [replay](ordinary.log) uses exact counts to check the following inequality on 3,596 edges. The minimum exceeds 998.83973.

$$
 V(x)-V(x_i)>998.
$$

There is no multiplication by an estimated transition probability. Thus **no stationary law can be supported on these edge measurements**, with any choice of the signed directions. In particular the entire variable-coefficient example in the [pooled test](README.md#changing-just-one-signed-coefficient) is excluded at this level. The coefficients were found by a linear program requiring positive decrease at every exit and minimizing an upper bound on the sum of absolute nonconstant coefficients per label. Only the integer check is needed.

### A neighborhood and a finite-length bound

For an actual edge let $\delta$ be the minimum, over listed edges with the same endpoint labels, of the maximum absolute change among the 28 probabilities at the two ends. Set $\delta=1$ if no labels match. The constant coefficients have magnitude at most 225992, the sum of the absolute nonconstant coefficients per label is at most 1477428, and nonempty events have probability at most $1/2$. Thus $|V|\le965000$ globally, and

$$
 V(x)-V(x_i)\ \ge\ 998-2954856\,\delta.
$$

This holds also for unmatched labels by the global bound. Taking a stationary expectation gives

$$
 \mathbb E\delta\ge998/2954856>0.0003377 .
$$

The test can be applied to any physical stationary process retaining the ordinary marks, whether or not its score is zero. For the lift from an unmarked process see [carrying the common exterior](../joint/README.md#carrying-the-common-exterior). On any physical segment of $n$ steps the sum of distances is at least $(998n-1930000)/2954856$ by telescoping. In particular every segment of 3,675 steps contains an edge with $\delta>0.00016$.

Using distances at the common star gives a [stronger result in just two edges](../reversals/match.md). It also gives a quantitative estimate away from full two-balls under zero score.

## Why this gives no global contraction

Take the full Manhattan two-ball about zero. Start at $-X$, visit zero first with incoming symbol zero and frame $(X,Y,Z)$. The component at zero has all five forward neighbors and 17 second-shell sites. The isolated site $-2X$ no longer matters. Outer fields all equal to $1/2$ give exactly the uniform independent-set law of this component. Its root probability is $131072/285171$. Now take symbol 2, the $-Y$ exit after deleting zero, $+X$ and $-Z$. The same potential gives

$$
 V(x)-V(x_2)=-228310119837131/855608057.
$$

The physical sign reversal is checked in the same script. Extending the result requires accounting for ordinary occupations outside the listed neighborhoods. The [zero-score test](../reversals/README.md) forces increases even outside the symbol pair of this example. Whether the increases can balance all the decreases in a physical equality law remains open.
