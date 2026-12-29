# A six-step inconsistency shared by both policies

After prefix `33`, both policies reach $(0,1,1)$. The same two four-step suffixes expose a conflict for A and B. Both walks reach $(1,1,-1)$, and the last move to $(1,0,-1)$ is legal under every earlier ordered deletion.

| Suffix | First three sites after the split | Final site | Decision |
|---|---|---|---|
| `2043` | $(0,1,0)$, $(0,1,-1)$, $(1,1,-1)$ | $(1,0,-1)$ | Keep |
| `4303` | $(1,1,1)$, $(1,1,0)$, $(1,1,-1)$ | $(1,0,-1)$ | Omit |

The target is already present at the seed. Its successive distances from the centers along either walk are $2,3,4,3,2,1,0$. It leaves the radius-three ball for just one step, at the split. Upon reentry the two branches assign different bits. A radius-four overlap rule forces the same answer on both routes, as does any one induced region. The scan found no mixed answers from the seed or its five children, and three conflicting prefix-target pairs per policy among the 25 two-step prefixes.

At the longer prefix `00000010`, the scan also recovers the two reported conflicts. Each policy has 367 physically legal four-step geodesics with the first three steps retained, reaching 60 distinct targets. A has one mixed target and B has three. All prefixes and suffixes here omit the initial seed symbol.

## How the check works

[physical.cpp](physical.cpp) reads the public child-multiset quotient. It uses no policy logs or labelled constructor. Starting with the five seed labels, it matches symbols to candidate child classes by counting continuations directly from physical deletion histories. It checks the entire multiset and aborts on ambiguity. Counts through depth six suffice for every assignment used here.

For B the shortest history is the longest suffix that is a proper prefix of a forbidden word. The program searches for such completions directly. A trie edge extends the current prefix by one and a fallback cannot increase length, so the unique shortest way to a state spells its trie prefix. At the occurrence reached by steps `04201`, the consumed word is `004201` and the shortest history is `04201`. The entering site $(1,-1,-2)$ has score $\Delta v-b\Delta t$ about $-0.00083108$. Substituting the full consumed word in the price recurrence changes this trial's score to $+0.00096781$ and reverses the decision.

The program repeats the 62 numerical proposal iterations, tests each entering site by direct recursion over all routes to it, and propagates sets of absolute lattice sites. At the final step it also checks the complete deletion history. These are local checks with floating-point site selection. They depend on the published quotient and do not certify its full construction or the all-depth probability inequalities. The geometric conflict concerns the abstract trees only.

## Reproduce

Run from `consistency/three/reviews/geometry/` with GNU C++17. For a fresh graph use the first block. For an existing graph set `GRAPH` to the path of `candidate.txt` and run just the second block.

~~~sh
work=$(mktemp -d)
g++ -std=c++17 -O3 ../../../../mixing/walks.cpp -o "$work/walks"
GRAPH="$work/candidate.txt"
"$work/walks" 12 1 > "$GRAPH"
~~~

~~~sh
set -eu
echo "164e0ee541570362348a4d0f55589dc98280e180b2cc1ceaacca8639c9f32246  $GRAPH" | sha256sum -c
exe=$(mktemp)
g++ -std=c++17 -O3 -ffp-contract=off physical.cpp -o "$exe"
"$exe" "$GRAPH"
rm -f "$exe"
~~~

The [sample output](physical.log) gives the routes, decisions and diagnostic scores. With the graph supplied the local check used about 256 MiB of memory. Building the graph separately requires more memory.
