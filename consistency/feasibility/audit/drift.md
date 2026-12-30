# How many ordinary pairs are needed?

Exactly **four** among the nine [ordinary pair masks](../ordinary.md) suffice to separate the 3,596 edges, with constants and all five singleton moments available at every incoming-symbol and degree label. Of the 126 quartets, precisely these five work.

$$
\{6,10,12,j\},\qquad j\in\{3,9,17,18,24\}.
$$

Every other quartet and every triple admit a probability distribution on the edges balancing their selected moments at every label. This answers the linear balance question with arbitrary branching. A balance witness need not define a stationary process on full states or satisfy any signed or entropy test.

Run `python3 -B consistency/feasibility/audit/check_drift.py` from the repository root. It needs Python 3.11+ and the standard library. It reads the four template tables and the original drift coefficients directly.

## Independent reconstruction

The [checker](check_drift.py) maps each child offset into its parent frame, applies the deletions there and grows the three geometry tables in visit order. They have 22, 32 and 32 nonseed labels. For each latent bit and inner independent set it integrates the outer spins. An outer site forced vacant contributes $512-n$, a free site contributes $512$, and a free site required occupied contributes $n$. The latent weights are $256-m,m$. Each child law retains exactly the terms with the center and earlier neighbors vacant, and normalizes once.

A second calculation of every occupied event uses inclusion-exclusion and eliminates adjacent vacancy pins before evaluating masses on independent subsets of size at most five. In the enlarged star before any additional omissions, the only independent six-sets in a query occur at exit 1 with mask 5, one per incoming symbol. Holes can only remove sites from a query. This proves sufficiency for the included masks without asserting that five sites are necessary.

Across 769, 941, 937 and 949 exits the smallest original drift occurs in [refit.txt](../refit.txt), line 107, exit 1. It exceeds $h=998.83973$. All signed coefficients are absent from the calculation, so the bound holds throughout the signed refit and for any choice of exit probabilities. Separately, deletion and occupation counting on the physical two-ball, retaining even the isolated site, gives $p=131072/285171$ and exit-2 drift $-228310119837131/855608057$. Thus the finite separation does not extend to every physical edge.

## The quartet certificates

Each block of [quartet-prices.txt](quartet-prices.txt) has the format of [drift.txt](../drift.txt), with its own mask header. On every edge each block gives drift greater than 999. A balanced distribution would have mean drift zero.

The 16 lines of [quartet-supports.txt](quartet-supports.txt) give pair masks, a vertical bar and zero-based edge indices. Enumerate files in the order atoms, refit, third, fourth, then lines in file order and available exits in visit order. For each support use columns of source minus target moments grouped by label. Include mask zero, omit identically absent rows and drop one constant row since the constant rows sum to zero. Append a row of ones. The resulting matrix $A$ is square. For $b$ the last coordinate vector, $Aw=b$ enforces balance and normalization.

Fixed-point elimination proposes $R$ and integer arithmetic verifies $\|I-RA\|_\infty<1/t$ for $t=10^{12}$ by bounding each entry by $1/(t\dim A)$. Thus $A$ is invertible and for $y=Rb$ the geometric series gives

$$
\|w-y\|_\infty\le \|y\|_\infty/(t-1).
$$

Every support weight exceeds $0.000003$. Taking subsets of the supported masks covers the other 121 quartets and all 84 triples. This proves minimality within the prescribed nine masks. It leaves out the tenth mask and nonlinear functions of the moments.

## A shorter segment bound for the original potential

Condition on the exterior of the closed star. For $k$ unblocked neighbors with mask $F$ there are $1+2^k$ equally likely choices. A nonempty mask $S\subseteq F$ occurs in $2^{k-|S|}$ of them. Enumerating $|F|\le d$ gives

$$
-5909708/9\le V\le4549074/17.
$$

With $L=1477428$ the largest sum of absolute nonconstant coefficients per label, the drift is at least $h-2L\delta$ for the [original distance](../ordinary.md). The range above also covers unmatched labels with $\delta=1$. Consequently any physical stationary law with these ordinary marks has $\mathbb E\delta\ge h/(2L)>0.0003380333$.

Telescoping with this range gives an edge with $\delta>0.00016$ in every 1,757 steps. One can reduce this to **948 steps**. If every edge has $\delta\le e=0.00016$, the first and last endpoints lie within $Le$ in potential of some listed source and target. For $n$ steps, writing $U$ for the maximum listed source potential and $B$ for the minimum listed target potential, this implies

$$
n(h-2Le)\le U-B+2Le.
$$

The checker obtains $\lfloor(U-B+2Le)/(h-2Le)\rfloor=947$ by exact arithmetic.
