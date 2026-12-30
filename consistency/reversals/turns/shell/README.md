# The 34 cutoff geometries and stationary pressure

The [complete five-site calculation](full.md) now pushes the required event to **at least six distinct visible sites**. A separate [unrestricted refit](exceptions.md) exempts the entire set of 34 geometries for arbitrary actions, with an additional signed cost. The calculation below uses the earlier eight-path table unchanged.

At unit activity take the [stationary signed optimizer constructed under failure of mixing](../../../joint/flow.md). Let $B_*$ denote a visit to any of the [34 exceptional five-site geometries](../signed/five.md) with $a_k\le a_i/100$, where $i$ has one exit and $k$ is the later arm sharing that exit. This includes every case of zero later response. Use the [nine-path notation](../paths/README.md) and set
$$
S=L\cup B_*,\qquad E'=E_9\cap\{v\notin S\},\qquad
G=\{v\in B_*,\ v_{\rm previous}\notin S\}.
$$
The mean score is $\sigma=\mathbb E[\log p+H(a)]$, with natural logarithms. Put $Q'=99929867/10^8$ and $c=1251/1250$.

**Theorem.** The following inequality holds for the signed lift.
$$
\sigma-\Pr(E')\log40+\Pr(S)\log c
+\Pr(G)\log(997/974)+(\log40)\mathbb E[\mathbf1_G a_i]\le\log Q'.
$$
In particular, **at zero score $\Pr(E')>1/5258$**. The required frequency survives after discarding every event from an exceptional geometry with sufficiently small later response, including events through its other arms. Such geometries may still occur. This does not establish strong spatial mixing at one.

## Why a visit helps

The [joint exterior and entropy proof](entropy.md) bounds the local two-step score plus $a_i\log40$ by $\log(9/25)$ on $B_*$. To use the actual terminal potentials, its path weights $w$ give
$$
\sum_{jy}F_{jy}\log w_{jy}\ge a_i\log40 .
$$
The [integer check](proof.md) proves on these sources, for all entering flags,
$$
p_v\sum_{jy}w_{jy}p_j U_{jy,0}\le(974/1000)U_{v,f}.
$$
It uses the actual contacts and the conditional odds of the four arms in a common exterior. It checks 724,758 compatible walk and geometry combinations. Its bound applies before the path is sampled.

## Overlaps and flags

Consider a long path, conditioning on its initial augmented state. The signed kernel gives the action from the state, with child marks determined on each positive branch. A bounded initial segment can be omitted so that the [finite history tests](../geometry/README.md#checking-the-history-and-the-extensions) apply. As in the [walk proof](../paths/README.md#counting-overlapping-visits), for each finite horizon take compatible row labels from a sufficiently long approximant. The bounds are simultaneous on the finite tree. Row choices need not be stationary.

Whenever at least two edges remain, start a two-step block on $S$ and an ordinary marked step elsewhere. After a block reset the flag. On $L$ the unweighted two-edge bound has rate $997/1000$. On $B_*$ use the weighted bound above. Conditional log-sum at each block start bounds the expected sum of the two $\log p$ terms, the two action entropies, and the change in $\log U$ by the log rate, with an additional subtraction of $a_i\log40$ on $B_*$. This uses the chain rule $H(F)=H(a)+\sum_j a_j H(a^{(j)})$ at the start. The decision to use two steps depends only on the present state and earlier choices.

For an ordinary step use the [one-step bound](../paths/review/README.md), whose log rate is $\log Q'$ and whose penalty is $\log40$ on completing the marked square. Only consecutive ordinary steps can pay that penalty. Their first step began outside $S$ and therefore outside $L$, so every charged pair belongs to $E'$. Subtracting the penalty at every $E'$ can only weaken the inequality.

Each block covers at most two visits to $S$, and $(997/1000)c^2<(Q')^2$ covers both rewards. A visit in $G$ must begin a block, except for a bounded end correction. Its predecessor cannot have started a two-step block. Retaining just those additional gains accounts for the last two terms. The log potentials telescope and are uniformly bounded. An unmatched last edge and the initial segment cost a bounded amount. Divide by length and use stationarity. Finally $40(Q')^{5258}<1$ gives the strict frequency.

## Reproduction

From the repository root use Bash, Python 3.11 or later, GNU C++17, OpenMP and GNU core utilities. Allow approximately 3 GiB of memory and 1.5 GiB of temporary disk, including the generated proposal and repaired intercepts.

~~~sh
bash consistency/reversals/turns/shell/replay.sh
~~~

With the walk and the **exported** eight-path table from the [earlier replay](../paths/README.md#replay) the command can skip proposal generation and repair.

~~~sh
bash consistency/reversals/turns/shell/replay.sh walk.txt eight.bin
~~~

The [recorded checks](signed.log) use this second input format. The script checks the walk and mesh, the 21 history masks, the entropy polynomial, the two previous endpoint inequalities on the exported table and the weighted class. Only the read-only tests are needed to verify a proposed table.

## Using the observed two-step probabilities

The pressure proof works with a larger set of visits. In any of the 34 geometries define
$$
\ell(F)=a_i\log(2/7)+(a_m-F_{mu})\log(3/2)-(a_k+F_{mu})\log64,
\qquad b(F)=\ell(F)+\log(997/974).
$$
Let $B_+$ consist of those visits with $b(F)\ge0$. In particular this includes **all** $a_k\le a_i/14$, with [larger thresholds in 28 cases](entropy.md#a-wider-range-of-signed-responses). With $S_+=L\cup B_+$ and $G_+=\{v\in B_+,v_{\rm previous}\notin S_+\}$, we have
$$
\sigma-\Pr(E_9,\ v\notin S_+)\log40+\Pr(S_+)\log c
+\mathbb E[\mathbf1_{G_+} b(F)]\le\log Q'.
$$
Indeed the same block rule uses the weighted check at $B_+$ and retains its **actual** expected log weight. The choice of a block uses the conditional law before sampling either step. Selected starts outside $G_+$ can drop their nonnegative $b(F)$. This gives the same frequency strictly above $1/5258$ outside $S_+$ at zero score, even if the later arm is active.
