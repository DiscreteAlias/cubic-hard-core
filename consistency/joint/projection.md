# A five-site test for the stationary obstruction

At activity one, suppose strong spatial mixing fails. There must then be a [stationary obstruction with signed marks](flow.md). At each state write $P(K)$ and $D(K)$ for the ordinary and signed masses of the event that **all sites of $K$ are vacant**. Put $s(K)=D(K)/P(K)$. The empty-set values are $P(\varnothing)=1$ and $D(\varnothing)=0$.

**Result.** All six [necessary inequalities](README.md#what-is-forced) can be evaluated from the embedded radius-two geometry with its order marks and the two families of vacancy moments on independent subsets of **at most five sites**. In particular the early-route frequency, which originally referred to **two successive random steps**, is an average of a local linear expression in the signed moments for fixed ordinary moments. This gives simultaneous tests of the ordinary and signed exterior data. Five is a sufficient size. We do not assert minimality, or that the remaining stationarity equations close at this size.

See the [subsequent feasibility tests](../feasibility/README.md) and [five-site ordinary obstruction](../feasibility/ordinary.md) for a finite application.

## Two steps at the current state

Write $v$ for the root and $i$ for the intermediate site of an early route $v,i,x$. Let $K_i$ consist of $v$ and all earlier neighbors in the order at $v$. Write $K_{ix}$ for $K_i$ together with $i$ and all earlier neighbors in the order at $i$ before $x$ in its remaining region. Write $K+y$ for adjoining one site. Define

$$
p_i=1-\frac{P(K_i+i)}{P(K_i)},\qquad
p_{ix}=1-\frac{P(K_{ix}+x)}{P(K_{ix})}.
$$

Then the tests include

$$
\mathbb E\sum_{\rm early}p_i p_{ix}>0.0733,\qquad
\mathbb E\sum_{\rm early}p_i\big[s(K_{ix})-s(K_{ix}+x)\big]>0.2028. \tag{3}
$$

The two expressions are different. The second is the probability of taking an early route under the stationary response process. To see this, for $a_i>0$ divide (1) of the [signed construction](flow.md#extra-constraints) by the conditional probability of a child vacancy event. The child's score on extra vacancies $T$ becomes
$-p_i[s(K_i\cup T)-s(K_i)]/a_i$.
Taking the difference as $x$ is added and multiplying by $a_i$ gives exactly

$$
a_i a_{ix}=p_i\big[s(K_{ix})-s(K_{ix}+x)\big].
$$

If $a_i=0$ both scores equal $s(K_i)$ by the zero-branch identity there. Thus the formula covers every branch. The [marked route argument](README.md#marking-an-early-route) applies directly on this augmented stationary process since its action has zero mean score and follows the prescribed order.

## Reducing the pins

All sites used above are within two steps of $v$. In the current frame allow all five forward neighbors and all their possible children. When the incoming symbol is 1 the predecessor took its last exit, so all its neighbors other than $v$ are already absent. Apply this deletion as well. For a fixed early pair the true vacancy sets are subsets of the ones so obtained. Holes and further history can only remove pins.

[The exact enumeration](projection.py) uses all 48 signed coordinate frames, five incoming symbols and eight transverse pairs. The sizes of $K_{ix}$ in this enlarged geometry are as follows.

| Prior vacancies | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|
| Cases | 192 | 480 | 384 | 720 | 144 |

Thus $K_{ix}+x$ has size at most eight. Seven prior vacancies are attained by a physical example below. Now for either mass $M=P,D$, whenever $u,w$ in $K$ are adjacent,

$$
M(K)=M(K\setminus\{u\})+M(K\setminus\{w\})-M(K\setminus\{u,w\}).
$$

Indeed the two sites cannot both be occupied. Recurse to independent subsets. Among all 11,472 indexed subsets of size at least six of the enlarged $K_{ix}+x$, only 288 are independent. Each consists of precisely the six neighbors of $i$. This exhaustive check includes possible holes since it considers **all subsets**. Whenever all six are present, the flip equation at $i$ gives

$$
M(N(i))=2\big[M(\varnothing)-M(\{i\})\big].
$$

Both branches have equal mass, and occupation of $i$ already forces all these vacancies. The signed equation uses absence of a local activity source at $i$ in the critical limit. This finishes the reduction to independent sets of size at most five.

For the remaining tests, $\ell$ is geometric, $b_j=1-P(\{v,u_j\})/P(\{v\})$ and every first-step $p_j$ uses only $v$ and at most five neighbors. The same adjacent-site elimination suffices on that star. The all-vacant probability given $v$ vacant is $\prod_j(1-p_j)$. This proves the result. No independence of the occupations on an independent **set of vertices** has been assumed.

## A finite control

Use the standard axes $X,Y,Z$ and root $v=0$. Enter $-X$ from $-X-Y$, selecting it first, with incoming frame $(Y,-X,Z)$ and symbol 0 at $-X$. Turn to $v$ by symbol 2. The remaining sites are

$$
0,\ -Y,\ X,\ Y,\ 2X,\ X-Y,\ X+Z,\ X-Z,\ X+Y .
$$

On the early route through $X$ to $X+Y$, there are seven preceding vacancies. For the test perturb log activities on the second shell only and normalize the probability derivative by the root log-odds derivative. Thus $v$ and each first-shell site have zero local source. Direct enumeration and the compressed formulas agree on $A=253/1425$ and early flow $572/1275$. This finite example checks the algebra and geometry. It is not a stationary law.

Run `python3 -B consistency/joint/projection.py` from the repository root. The function `observables` returns the two local sums of (3) and the signed coefficients of the second for the supplied ordinary law. Its geometry input is the present rooted component within graph radius two in relative lattice coordinates. Supply exact rational vacancy and signed masses. The [output](projection.log) includes the subset, orientation and finite checks.
