# A second implementation of both endpoint tests

The [read-only verifier](sweep.cpp) starts with a walk, a [checked mesh](README.md#independent-checks-of-the-walk-and-mesh) and proposed intercepts. It does not call the repair program or use its support arrays. Its tests imply the endpoints needed for [the interpolation argument](README.md) and the [two-step inequality](../README.md#combining-the-arms).

* For the one-step estimate it enumerates the actual nonempty subsets and builds the six groups of the [marked test](../../audit/README.md#flags-slopes-and-integer-comparisons). In the discounted lines the sign of $r-18-40(k-18)$ is always positive when $k\le17$ and always negative when $k\ge20$. Thus only $k=18,19$ require testing both signs.
* For each arm it enumerates all subsets of each size, retaining the maximum intercept sum at each slope. It then scans **every** allowed node for **every** one of the 19 support slopes. For each four-child subset it splits the arms into two pairs. Each pair tabulates its maximum for each upper bound on the degree sum by enumerating both degrees and taking prefix maxima. Maximizing the two answers over the nine budget splits $(m,8-m)$ covers exactly the allowed choices.
* To verify all parent lines, take $z_k=16BD_k+\min(k-18,0)$ and evaluate the lower envelope of $z_k+kT_j$ at each decreasing integer mesh coordinate $T_j$. For three slopes $u<v<w$, the middle line can be removed when $(z_u-z_v)/(v-u)\le(z_v-z_w)/(w-v)$, since it is then never strictly minimal. After these removals, each switch occurs in decreasing argument order. The same procedure finds upper bounding lines at cell midpoints. In a tie select the smaller original slope index.
* At every node the final test is
  $$
  q\big(\min_k(z_k+kT_j)-18T_j\big)\ \ge\
  160000\big(\lceil P_jW_j/B\rceil+e\big)
  $$
  with $(q,e)=(9993,307)$ or $(9970,400)$ and $W_j$ the upper value in integer units. The second comparison uses the minimum intercept across all incoming flags. It tests the two-step rate directly. No rescaling by the ordinary rate is needed.

All stored intercept sums and arm pair sums fit signed 32-bit integers by the [original range bounds](../README.md#combining-the-arms). Envelope differences times index differences have magnitude below $10^{12}$. The grid product is at most $30B^2$. These and the final comparisons use signed 64-bit integers.

The third input is the *repaired* table for the degree-sum-eight tests. From the repository root set `EXPORT_HEIGHTS` to a new file when running the [two-step verification](../replay.sh). This adds about 487 MiB of temporary storage. With the original walk and proposal available, run

~~~sh
EXPORT_HEIGHTS=heights.bin bash consistency/reversals/turns/paths/replay.sh walk.txt proposal.bin
~~~

From this directory, using that output and the same walk as the original sweeps, run

~~~sh
python3 -IB ../../audit/grid.py > mesh.txt
python3 -IB scalar.py mesh.txt
g++ -O3 -std=c++17 -march=native -fopenmp sweep.cpp -o sweep
OMP_NUM_THREADS=3 ./sweep /path/to/walk.txt mesh.txt /path/to/heights.bin
~~~

The [full run](sweep.log) on the repaired table checked 359,225 ordinary and 166,913 two-step rows. Both minimum margins were zero after including the reserves. The midpoint tie choice matters for reproducing this check. Switching to the larger index on a two-step midpoint tie failed the endpoint test on these same heights. Either line is an upper bound, but they can give different values at the two endpoints.
