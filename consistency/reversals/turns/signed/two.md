# Sharp local competition with two visible sites

At a four-child source suppose there are exactly two [visible second neighbors](../single.md). Use the signed critical setting and notation of the [block comparison](README.md). Set
$$
s_*=(\sqrt{1025}-31)/16,\qquad
\gamma=\frac{1+s_*}{3+s_*}.
$$
For every arm $i$,
$$
1-a_i\ge\gamma\sum_{x\ \mathrm{shared}} F_{ix},
\qquad
1-\max_i a_i\ge\frac{1+s_*}{4+2s_*}\,z. \tag{1}
$$
The second coefficient exceeds $0.25769$. In particular, if $i$ has the sole exit $x$ and it is shared, the other branches carry at least $\gamma a_i$. Here $F_{ix}=a_i$ because a positive arm continues. Both coefficients are sharp for local limits with arbitrarily long past and continuation and a remote perturbation. The construction does not establish sharpness within stationary equality laws.

For a one-exit arm $i$, the [joint exterior calculation](named.md) also forces the specific other arm $k$ to carry at least $a_i/7$. Its ordered route back to the shared corner can have zero response under a remote perturbation.

## The one-exit arm

Write $k$ for the other sibling touching $x$. Suppose $k$ is earlier than $i$. In the graph $J$ just before deleting $i$ put $r=p_x^J$. The block of all earlier siblings has total action $A$. Since $k$ has at most one other exit, use $c_k=(1-r)/(3-r)$ in the [individual comparison](README.md#reinstating-siblings). The derivative at $x$ in $J$ is at least $(1+r)F_{ix}$ by (3) there. Thus
$$
A\ge\frac{1+r}{3-r}F_{ix}.
$$
Let $R$ be the odds at $x$ in $J-i$. Since $i$ is a leaf in $J$, $r=R/(2+R)$, giving coefficient $(1+R)/(3+R)$. If $F_{ix}>0$ then $x$ has infinite continuation after deleting $i$. Indeed the normalized critical action cannot lead to a finite component. At most four neighbors remain at $x$ since both $i,k$ were removed. Hence $R\ge s_*$ by the [sharp continuation bound](../geometry/README.md#sharp-odds-for-the-remaining-connection).

Suppose instead $k$ is later. Use the block of later siblings and the notation $H,J,q,r$ of [the later comparison](README.md#siblings-later-than-the-chosen-arm). In (5) there replace $16$ by $2$ and $17$ by $3$, since there is at most one extra exit. The same argument gives $q\le2/5$ and $g_x^H\le(2+q)A$. The one-exit prefix bound gives $F_{ix}\le g_x^H/(2-q)$. Thus $A\ge(2/3)F_{ix}$.

## Arms with both exits

If $i$ touches both visible sites, every rival sharing either one has only that exit. Two distinct siblings in the cubic lattice share at most one second neighbor. For the earlier block, choose $c_k=(1-r_k)/(2-r_k)\le1/2$ for each selected rival. There are at most two, so (2) and (3) in the [block proof](README.md) give $A\ge(3/8)\sum_x F_{ix}$ over these corners.

For the later block replace $16$ by $1$ and $17$ by $2$ in the argument for (5). Thus $q\le1/3$ and $g_x^H\le(4/3)A$. For two exits the sum of the prefix coefficients $u_2/[(1+u_2)u_j]$ is
$$
\frac{1+w_2}{1+w_1w_2}\le\frac43,
\qquad w_j=u_j/u_{j-1}\in[1/2,1].
$$
Consequently $A\ge(9/16)\sum_x F_{ix}$ over the later corners. Since $\gamma<3/8$, adding earlier and later contributions gives the first claim for these arms as well. Taking a largest branch and counting all other event mass at cost at most $1-a_i$ proves (1).

## Sharpness under remote perturbations

Use the source frame with $v=0$ and the incoming history of [turn 2](../geometry/README.md#attaining-the-four-limits), namely a straight approach on $-X-Y+nZ$ in decreasing $n$ followed by $+Y,+X$. The last two symbols are $4,3$. Keep the children $X,Z,-Z,Y$ in that order, and exactly two visible sites
$$
x=Z+Y,\qquad y=Z-Y.
$$
The earlier arm $k=Z$ has both exits. The later $i=Y$ has just $x$. Use the spine $x+nY$ for $n\ge0$. At even $n$ add the four perpendicular leaves $\pm X,\pm Z$, omitting the $-Z$ leaf at $n=0$ since it is $i$. The spine leaves have no other neighbors. The incoming deletions miss the whole structure. The two paths to $x$ have symbols $34$ and $13$. In the first, $i$ remains as a leaf at $x$.

Truncate the spine and change only the log activity at its tip with staggered sign. Normalize by the log-odds derivative at $v$. This derivative is positive by the path recursion. The only positive arms are $k,i$, and both continue to $x$ since $y$ is a leaf after $k$ is removed. Thus both paths count for the [square event](../README.md), and $z=1$. In $J$ just before deleting $i$, the site $y$ is isolated. Reinstating $k$ multiplies the partition function by $1+(1-r)/2$, and deleting $i$ has vacancy probability $(1+r)/2$ in $J$. Hence
$$
a_k=\frac{\dot r}{3-r},\qquad a_i=\frac{\dot r}{1+r},\qquad
\frac{a_k}{a_i}=\frac{1+R}{3+R},\qquad
1-\max_j a_j=\frac{1+R}{4+2R}.
$$
In $J-i$ the spine gives $R\to s_*$ by the same alternating odds recursion as in the continuation bound. The [finite check](check.py) verifies the ordered histories, attachment geometry and derivatives. This example uses a single remote field. It makes no claim of divergent all-site response. In a signed stationary equality law, exact attainment with positive $z$ would force the extremal alternating continuation, which is [excluded by stationarity](../geometry/square.md#sharpness-and-exclusion-of-equality-under-stationarity).
