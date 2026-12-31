# A local test covering all return lengths together

The [first-completion criterion](README.md) has a version with one inequality per block. The following is a proof of equivalence. Finding functions that pass the test remains open.

Use exactly the blocks and thinned masses in [the factor 40 argument](README.md#what-the-factor-40-buys). A transient state $z$ at a block boundary includes the actual occurrence, the ordinary flag and a separate record of any pending first step of $E_{9,6}$. Keep the latter even if that step ended a two-edge block. A two-edge block can neither start with a completion nor finish one. Its first vertex has degree four and belongs to the exempt set $S$. Write $\iota s$ for a start with both records clear and $Ju(s)=u(\iota s)$.

Split the masses according to whether the block completes the event, retaining the discount of $1/40$ on **every** completion. Let $P$ sum the noncompleting masses against a function of the next transient state. Let $F$ sum the completing masses against a function of the terminal occurrence $y$. All sums are over the possible paths in the actual ordered recursion. For $q=99929867/10^8$,
$$
P\mathbf1+F\mathbf1\le q\mathbf1,\qquad
K f=J\sum_{n\ge0}P^n F f .
$$
The exponent counts unsuccessful blocks. This identity includes all gap lengths.

## What to fit

Strong spatial mixing at one is equivalent to the existence of bounded $u\ge0$ and bounded $f$ with $\inf f>0$, and a constant $\eta<1$, satisfying
$$
u\ge P u+F f,\qquad 40 Ju\le\eta f. \tag{1}
$$
Iteration proves sufficiency by the first-completion criterion. For necessity take the $f$ from that criterion and $u=\sum_{n\ge0}P^n Ff$. Uniform convergence follows from $\|P\|_\infty\le q$. The functions take values on physical states. No finite choice of coordinates is assumed here.

The test also has a useful tolerance bound. For any bounded proposed $v\ge0$ and $\delta\ge0$ it is enough that
$$
Pv+Ff-v\le\delta(\mathbf1-P\mathbf1),\qquad
40(Jv+\delta)\le\eta f .
$$
Indeed $u=v+\delta$ meets (1). This uses the local missing mass on the right side of the first inequality. Charging the same error at every row could lose a factor $1/(1-q)$.

For computation the old heights can be removed from (1). Write $V(z)=40U_{\rm in}(z)u(z)$ and $h(s)=U(s)f(s)$. Then
$$
V(z)\ \ge\ \sum_{\gamma\ \mathrm{unfinished}}w(\gamma)V(z_\gamma)
    +\sum_{\gamma\ \mathrm{completing}}w(\gamma)h(y_\gamma),
\qquad V(\iota s)\le\eta h(s).
$$
Here $\gamma$ ranges over **one block**. All terms use strict ancestor occupations. The positive upper and lower bounds on the old heights make the change of variables reversible. For fixed $\eta$ and a fixed physical test family these inequalities are linear in the proposed function values.

## How much information could be needed?

If mixing holds, functions in (1) can be chosen to use a **finite depth** of the actual marked tree, including true occupations, the walk row and the two records. This gives no small depth estimate. To see it, take the function $h$ constructed from finitely many powers of $R$ in [the criterion](README.md#why-this-suffices-for-mixing). By (1) of that proof the norm of $R_{>m}$ tends to zero. Truncating each factor of $R$ in the finite sum gives uniform finite-depth approximations to $h$ by telescoping the products. Thus $f=h/U$ can also be approximated uniformly. The test of the exempt set uses only two levels. Truncating the series for $u$ and using these approximations gives uniform finite-depth approximations to $u$ as well.

First increase $\eta$ slightly while keeping it below one. Add a small positive constant to $u$. This leaves strict uniform slack in the second inequality by $\inf f>0$ and gives at least the added constant times $1-q$ of slack in the first. Both inequalities now persist under sufficiently small uniform errors. The approximations still have to be valid on the set of physical trees. Allowing independent probabilities on the cut enlarges that set and could change feasibility.

## The next falsifiable calculation

The [17-step obstruction](curvature.md) combines choices optimized separately at each depth. Test the maximizing rows first by keeping the true occupation of an arm as a common coordinate when it is a child and when it becomes a parent. Enforce the same exterior for the four arms, with their distinct prefix deletions. All directions to shared corners must be obtained from that one region. A useful small test is whether this removes the 17-step obstruction. A positive answer alone would leave all longer returns open.

For the full test, fit $V$ and $h$ together on the rows with the largest residuals, using upper bounds on whole sums of arms subject to the joint restrictions. A proof requires checking all rows and every allowed local geometry. If the relaxation still fails, recover the maximizing transitions and check their joint physical realizability across consecutive blocks before enlarging the walk memory.
