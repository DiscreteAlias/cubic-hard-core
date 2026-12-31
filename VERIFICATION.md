# Reproducing the checks

[Overview](README.md) · [Coverage and earlier inputs](docs/coverage.md)

The proof combines exact geometry, integer branch counts and interval searches. Choose a command according to the part you want to verify. All paths below start at the root of a fresh checkout. No commands need network access after checkout.

## Shared sites and aggregate contraction

Run `python3 verify.py consistency` for small integer replays, proof controls and recorded summaries. The `all` mode includes these checks. They do not regenerate the large tree graphs or slab certificates. The [research state](consistency/README.md) distinguishes the scope of each result.

### Three-step consistency

The [proof note](consistency/three/README.md#what-is-reproducible) explains the replay modes and resource estimates. The first two commands check saved evidence and small controls. The third regenerates the large graphs and certificates. The [independent geometry check](consistency/three/reviews/geometry/README.md) can use a previously generated walk graph.

~~~sh
MODE=quick bash consistency/three/replay.sh .
OMP_NUM_THREADS=2 python3 -B consistency/three/reviews/finite/check.py
OMP_NUM_THREADS=5 bash consistency/three/replay.sh .
~~~

The [uncompressed check](consistency/three/reviews/gap/README.md) rebuilds all 58,227,567 labelled masks of policy A. The small commands below check the stopped height and summary constants. The shell script does the full independent computation and needs about 5 GB of available memory.

~~~sh
python3 -B consistency/three/reviews/gap/height.py
python3 -B consistency/three/reviews/gap/bounds.py
OMP_NUM_THREADS=5 bash consistency/three/reviews/gap/replay.sh .
~~~

### Four steps and actual regions

The [four-step replay](consistency/four/README.md) computes every overlap and post-split conflict in the finite tests. The [aggregate replay](consistency/aggregate/README.md#reproduce) covers the tube, the physical block calculation and both slab certificates. Run the large replays separately to limit memory use. The mixing mode below supplies the earlier activity intervals.

~~~sh
OMP_NUM_THREADS=5 bash consistency/four/replay.sh full
OMP_NUM_THREADS=5 bash consistency/four/replay.sh project
OMP_NUM_THREADS=4 bash consistency/aggregate/replay.sh all
~~~

The [physical comparison](consistency/physical/README.md) uses two integer counters. The [displacement test](consistency/travel/README.md) uses a signed graph and a separate integer certificate. The consistency mode checks the physical comparison, the signed graph digest and both scalar calculations. The second command checks the [stationary criterion](consistency/physical/stationary.md) constants. Run the last command below for the full displacement calculation.

~~~sh
bash consistency/physical/replay.sh
python3 consistency/physical/stationary.py
OMP_NUM_THREADS=4 bash consistency/travel/replay.sh
~~~

### Shared exteriors at stationarity

Run the [joint occupation checks](consistency/joint/README.md#reproduce) separately. This regenerates the memory-eight graph, tests every count and both marked route inequalities, and checks the rational implications and small finite examples. It also runs the [five-site projection](consistency/joint/projection.md) on all 48 signed frames and verifies the finite example by exact enumeration. The next command runs the [stationary feasibility replay](consistency/feasibility/README.md#reproduce) including all four ensembles, the separation and replacement controls, the ordinary potential and the [six memory-ten checks](consistency/feasibility/walks.md#replay). No LP solver is required.

~~~sh
OMP_NUM_THREADS=3 bash consistency/joint/replay.sh
bash consistency/feasibility/replay.sh
~~~

The [direct jump bound](consistency/reversals/jumps/README.md) uses GNU C++17 with OpenMP, Python 3.11 or later, Bash and GNU core utilities. The first script runs two integer checkers on the regenerated weights, including individual mask checks on a finer grid and the two destination restrictions. The [independent audit](consistency/reversals/jumps/audit/README.md) verifies the walk by deleted-site witnesses and the inequalities in the parent variable.

~~~sh
bash consistency/reversals/jumps/replay.sh
bash consistency/reversals/jumps/audit/replay.sh
~~~

The [continued-square proof](consistency/reversals/turns/README.md) needs the same toolchain, about 3 GiB of free memory and 600 MiB of temporary space. The first command independently checks the walk geometry and quotient, including all 2,060,510 rejected transitions. The second checks the marked walk inequality, the two near-minimum cases, the height bounds for the [single visible corner](consistency/reversals/turns/single.md) and scalar implications. The remaining commands independently test finite response examples, classify the turns and verify the sharp examples. These can be run separately.

~~~sh
bash consistency/reversals/turns/audit_walk.sh
bash consistency/reversals/turns/replay.sh
python3 -IB consistency/reversals/turns/response.py
python3 -IB consistency/reversals/turns/signed/check.py
python3 -B consistency/reversals/turns/signed/joint.py
python3 -B consistency/reversals/turns/signed/threshold.py
python3 -IB consistency/reversals/turns/signed/five.py
python3 -IB consistency/reversals/turns/signed/intervening.py
python3 -IB consistency/reversals/turns/shell/entropy.py
python3 -IB consistency/reversals/turns/signed/review/reconstruct.py
python3 -B consistency/reversals/turns/geometry/verify.py
python3 -B consistency/reversals/turns/geometry/sharp.py
python3 -B consistency/reversals/turns/geometry/square.py
python3 -B consistency/reversals/turns/geometry/single.py
python3 -IB consistency/reversals/turns/cores/check.py
~~~

The [direct pressure audit](consistency/reversals/turns/audit/README.md) checks the walk by propagating missing sites and strengthens the frequency to $1/5268$. Run `bash consistency/reversals/turns/audit/replay.sh` separately, with the same memory allowance. When available, pass the walk table and binary proposal as two positional arguments to skip the floating search.

The [signed pressure check](consistency/reversals/turns/shell/README.md) uses the 34 exceptional geometries and actual prefix odds. Run `bash consistency/reversals/turns/shell/replay.sh` or supply the walk and exported eight-path table as its two arguments.

The [complete five-site refit](consistency/reversals/turns/shell/full.md) uses `MODE=all bash consistency/reversals/turns/shell/replay.sh`. Its separate case counts use `python3 -IB consistency/reversals/turns/shell/frontier.py`.

For the [ten-path frequency bound](consistency/reversals/turns/ten/README.md#replay), export the five-site table by setting `EXPORT_REFIT="$PWD/five.bin"` in the full five-site command above. Use the walk from the first-return calculation and, for the additional read-only comparison, the 32-mesh proposal generated below.

~~~sh
EXPORT_TEN="$PWD/ten.bin" bash consistency/reversals/turns/ten/replay.sh walk.txt five.bin
python3 -IB consistency/reversals/turns/ten/rates.py
bash consistency/reversals/turns/ten/audit/replay.sh walk.txt ten.bin
bash consistency/reversals/turns/ten/repeat.sh walk.txt ten.bin proposal.bin
~~~

Run `bash consistency/reversals/turns/returns/replay.sh` for the [first-return computation](consistency/reversals/turns/returns/degree.md#replay). It generates the walk, verifies the scalar constants and compares two ways of maximizing over subsets at every step. It also accepts a single existing walk table with the pinned digest. The tail and frequency implications use the preceding complete five-site calculation.

The [independent reconstruction](consistency/reversals/turns/returns/audit/README.md#replay) checks the ratios and the [endpoint sets](consistency/reversals/turns/returns/local.md#restricting-the-terminal-support). The [review of the tail](consistency/reversals/turns/returns/continuation/README.md#replay-and-scope) also needs the earlier five-site heights. The [28-step proof](consistency/reversals/turns/returns/coupled/README.md#replay) needs only the pinned walk for the short-return estimates.

~~~sh
bash consistency/reversals/turns/returns/coupled/replay.sh walk.txt
EXPORT_PROPOSAL="$PWD/proposal.bin" bash consistency/reversals/turns/returns/coupled/audit/replay.sh walk.txt
bash consistency/reversals/turns/returns/clip/replay.sh walk.txt five.bin proposal.bin
bash consistency/reversals/turns/transfer/replay.sh walk.txt five.bin proposal.bin
bash consistency/reversals/turns/returns/tangent/replay.sh walk.txt
python3 -IB consistency/reversals/turns/returns/coupled/gaps.py
python3 -IB consistency/reversals/turns/returns/coupled/tangent.py consistency/reversals/turns/returns/coupled
~~~

The [clipped terminal weight](consistency/reversals/turns/returns/clip/README.md) needs the saved mesh-32 proposal and the earlier five-site heights. The [tangent check](consistency/reversals/turns/returns/tangent/README.md) uses only the walk.

For the [complete-turn bound and the excess over a product threshold](consistency/reversals/turns/returns/whole/excess.md), run

~~~sh
whole=consistency/reversals/turns/returns/whole
python3 -IB "$whole/planes/tangent.py"
python3 -IB "$whole/planes/census.py"
python3 -IB "$whole/../five/runs.py"
python3 -IB "$whole/../five/tube.py"
for name in square suffix lengths flags crossings; do python3 -IB "$whole/../five/$name.py"; done
for script in corners example forward box; do python3 -IB "$whole/$script.py"; done
python3 -IB consistency/reversals/turns/audit/grid.py > grid.txt
python3 -IB "$whole/excess.py" walk.txt five.bin grid.txt
~~~

For the [five-child frequencies and run lengths](consistency/reversals/turns/returns/five/pressure.md), run `bash consistency/reversals/turns/returns/five/replay.sh walk.txt`. This uses the canonical walk alone, recomputes five integer fits and checks the scalar implications. The two small Python commands above check the uninterrupted-run estimate and the induced tube independently of the walk table.

Run `python3 -IB consistency/reversals/turns/returns/five/windows.py` for the [bounded-run frequencies and first-return thresholds](consistency/reversals/turns/returns/five/windows.md) derived from these five tests. For [the unrestricted estimate](consistency/reversals/turns/returns/five/budget.md) and [the adjusted returns and joint patterns](consistency/reversals/turns/returns/five/adjusted/README.md#replay) allow several minutes for the extra checks. To check the [counterexamples in the first height](consistency/reversals/turns/returns/five/failure/README.md#replay), use the export option of the same replay.

~~~sh
five=consistency/reversals/turns/returns/five
EXPORT_PRICES="$PWD/prices" bash "$five/replay.sh" walk.txt
bash "$five/audit/replay.sh" walk.txt prices/p{1..5}.bin
bash "$five/switch.sh" walk.txt prices
bash "$five/budget.sh" walk.txt prices/p1.bin
EXPORT_HEIGHTS="$PWD/proposals" bash "$five/adjusted/replay.sh" walk.txt prices
bash "$five/eight/replay.sh" walk.txt prices/p1.bin proposals/w7.bin
python3 -IB "$five/failure/witness.py" walk.txt prices/p1.bin
python3 -IB "$five/failure/continuation.py" walk.txt prices/p1.bin
~~~

Use the same table for the [all-length comparisons](consistency/reversals/turns/returns/reference/README.md#replay). This checks the exact-message walk and the inequality at reference occupations on 16,056,464 reachable states.

~~~sh
bash consistency/reversals/turns/returns/reference/replay.sh walk.txt
~~~

For the [unrestricted 34-case refit](consistency/reversals/turns/shell/exceptions.md), run `MODE=exceptions bash consistency/reversals/turns/shell/replay.sh`. This also accepts the previous two inputs. Use `PREPARED=1` only when supplying an already refitted table in place of the eight-path table.

For the [sharper interpolation proof](consistency/reversals/turns/paths/review/README.md) run `python3 -IB consistency/reversals/turns/paths/review/scalar.py`. The linked note includes an alternative grid calculation and the independent forward check of the walk.

The [two-step estimate](consistency/reversals/turns/paths/README.md) refits the same proposal and tests all 166,913 eligible source rows together with the one-step constraints. It includes the shell proof for the rise of 184,600. Run `bash consistency/reversals/turns/paths/replay.sh` with the same toolchain and memory allowance. This script also accepts the same two optional inputs. Run `python3 -IB consistency/reversals/turns/paths/charge.py` for the shell calculation alone.

To replay the three [zero-score crossing bounds](consistency/reversals/README.md), including the [exclusion of confinement to full two-balls](consistency/reversals/outside.md), use GNU C++17, Bash, GNU core utilities and Python 3.11 or later. The final checks are integer comparisons on both bit values of every nonempty subrow.

~~~sh
bash consistency/reversals/replay.sh
~~~

For the [independent walk audit](consistency/reversals/audit/balls/README.md) and the [three-site inequality](consistency/reversals/audit/four/README.md), use Python 3.10 or later and GNU C++17.

~~~sh
bash consistency/reversals/audit/balls/replay.sh .
python3 -B consistency/reversals/audit/four/verify_turn2.py
~~~

The [two-edge distance and turn counts](consistency/reversals/match.md) use the same tools and Python 3.11 or later. For the star comparisons alone use the second command.

~~~sh
bash consistency/reversals/turns.sh
python3 -B consistency/reversals/match.py
~~~

The [one-gate calculation](consistency/reversals/gates/README.md) uses Bash, GNU C++17 with OpenMP, GNU core utilities and Python 3.11 or later. The first command regenerates the weight table, verifies every cell and checks the core counts. The second checks the additional crossing restriction. For core counts alone use the third command.

~~~sh
bash consistency/reversals/gates/replay.sh
python3 -B consistency/reversals/gates/cross.py
python3 -B consistency/reversals/gates/gates.py
~~~

To check the [one-hole constructions and sharp turn-1 shell lists](consistency/reversals/holes/holes.md), run the following with Python 3.11 or later. Drop the argument to omit the list of witnesses.

~~~sh
python3 -B consistency/reversals/holes/holes.py --witnesses
~~~

For the [sharp conditional maxima](consistency/reversals/holes/peaks.md) use GNU C++17, Bash, Python 3.11 or later and 1 GiB of RAM. The second command checks only the 26 attaining regions.

~~~sh
bash consistency/reversals/holes/peaks.sh
python3 -B consistency/reversals/holes/attain.py consistency/reversals/holes/peaks.log
~~~

Check the [turn-2 tangent inequalities and conditional combinations](consistency/reversals/odds/README.md) with Python 3.11 or later.

~~~sh
python3 -B consistency/reversals/odds/checkcap.py
python3 -B consistency/reversals/odds/lower.py
~~~

Check the [two-region mixture and the next conditional exclusion](consistency/reversals/odds/mixture.md) using only Python 3.11 or later. The second command independently checks the endpoint counts by variable elimination.

~~~sh
python3 -B consistency/reversals/odds/mixture.py
python3 -B consistency/reversals/odds/eliminate.py
~~~

A [separate reconstruction](consistency/reversals/odds/audit/README.md) checks the radius-two pair exclusion and the sharper tangent bounds with Python 3.11 or later.

~~~sh
python3 -B consistency/reversals/odds/audit/verify.py
python3 -B consistency/reversals/odds/audit/tangent.py
~~~

For [physical one-hole examples](consistency/reversals/holes/witness.md), including the extension by a ray and the conditional odds checks, use Python 3.10 or later.

~~~sh
python3 -B consistency/reversals/holes/witness.py
~~~

The [two-field obstruction at turn 2](consistency/reversals/turn2.md) needs only the Python standard library.

~~~sh
python3 -B consistency/reversals/turn2.py
~~~

The independent [joint optimization check](consistency/feasibility/audit/pool.md) and [ordinary pair classification](consistency/feasibility/audit/drift.md) reconstruct the measurements from the original input files. Both need only standard Python 3.11 or later, with assertions enabled.

~~~sh
python3 -B consistency/feasibility/audit/pool.py
python3 -B consistency/feasibility/audit/check_drift.py
~~~

## Independent reviews

Run these commands from the repository root. The first checks the revised [scalar implication through 0.9784223](mixing/audit/scalar/scalar.md). The next checks the [stationary review](consistency/physical/review/README.md) including the optional larger graph. The last two rebuild the [direct band through 0.9784 and the geometric checks](mixing/audit/direct/README.md). The named output directory must be new. The review scripts are separate from the original modes.

~~~sh
python3 mixing/audit/scalar/scalar.py
g++ -std=c++17 -O2 mixing/walks.cpp -o walks
./walks 8 1 > E2.txt
python3 consistency/physical/review/stationary_bounds.py E2.txt
OMP_NUM_THREADS=5 bash mixing/audit/direct/reproduce.sh full . audit-run
bash mixing/audit/direct/geometry.sh .
~~~

## Recorded evidence

Use Python 3.11 or later with the standard library (including `lzma`), Bash and GNU core utilities on Linux. Keep assertions enabled. Allow about 300 MiB of temporary space for a restored copy. The default command is `quick`.

~~~sh
python3 verify.py quick
python3 verify.py all
~~~

| Mode | Work performed |
|---|---|
| `quick` | Restore and hash the evidence, check consecutive coverage totals, enumerate low-pin gate tests, verify the ten-field and 51-field obstructions and run two standalone rational calculations |
| `profiles` | Restore, hash and check coverage, then check the recorded sweeps for the three profiles, including the two standalone calculations |
| `endpoints` | Independently recount the three full balls and compare occupied and total counts with both certificates |
| `radii` | Compile and run the [distance-five](radii/five/README.md) and [distance-six](radii/six/README.md) certificates and compare fresh integer counts to the records |
| `mixing` | Reconstruct and check the first four intervals of the [strong spatial mixing bound](mixing/README.md) |
| `consistency` | Check recorded tree summaries, finite controls, physical routes, weight tables and tube arithmetic |
| `all` | Combine `consistency`, `mixing` and `radii` with the recorded gate, field and profile checks |
| `recount` | Run the gate and field checks with fresh C++ integer counts, plus the standalone calculations |
| `extract PATH` | Create and check a persistent, fully decompressed copy at a new path |

For `endpoints`, `mixing`, `radii`, `all` and `recount`, also install `g++` and `libgmp-dev`. The `radii` command works without expanding the profile archives. It compiles with assertions enabled in a temporary directory.

The recorded checks compare saved counts, geometric totals, screening traces, rational enclosures and threshold decisions. They do not regenerate each support's numerical intervals. The [numerical method](checks/fork/METHOD.md) explains the error controls, two integer transfers, change of pins and separate eleven-pin example.

## Finite extremality certificates

Run `python3 verify.py radii`. This can take several minutes. All counting code compiles in a temporary directory. The workflow regenerates the constants, compares the saved tables byte for byte and checks the inequalities with assertions enabled. By default it uses three simultaneous processes for the most expensive stage. Set `RADIUS_THREADS=1` to limit memory use.

| Step | Evidence checked |
|---|---|
| [Distance five](radii/five/README.md) | Count full balls, screen 87 inner orbits and certify the remaining deletion masks with polynomial inequalities |
| [Distance six](radii/six/README.md) | Rebuild full-ball counts, the fourth-shell tilt bounds and all local odds comparisons |
| [Inner shells](radii/six/inner.md) | Exclude every candidate missing a first- or second-shell site and cap the third-shell omissions at 16 |
| [Third-shell screen](radii/six/screen.md) | Regenerate the 100 unresolved profiles among 630 after this step |
| [Sharper comparison](radii/six/tilt.md) | Regenerate 30 anchor counts, 942 fourth-shell site orbits, the conditional counts and the rounded inequalities |
| [Final comparison](radii/six/mixed.md) | Recompute exterior counts, rederive the pending set and check every nonempty residual profile |

The [recorded remainders](radii/six/mixed.out) belong to the combined inequality, so they are not differences in occupation probability. These checks are independent of the radius-three pin profiles.

### Independent endpoint check

The short command `python3 verify.py endpoints` also runs within `radii`. It checks the three full-ball probabilities used in both theorems. The [second counter](radii/crosscheck.cpp) fixes each root value separately, visits **odd** sites in increasing coordinate sum, and keeps only the even sites whose neighborhoods cross the current cut. Each bit records whether an earlier occupied odd neighbor has forced that even site vacant. On the final encounter, every still-unblocked even site contributes two choices. Sorting and summing equal states uses arbitrary-precision integers. The primary distance-six transfer visits **even** sites and tracks odd sites. The two counts must agree exactly for both root values. This short check covers the claimed values of the maxima. To check extremality, use `radii`.

## Mixing certificate

Allow several minutes, 4 GiB of RAM and 300 MiB of temporary storage on a 64-bit Linux host with OpenMP. The default is four threads. See [the checker guide](mixing/CHECKER.md) to export the integer certificates and verify them separately. The numerical search may vary by processor. Only the final exact check determines acceptance.

~~~sh
python3 verify.py mixing
OMP_NUM_THREADS=6 bash mixing/extension/replay.sh
~~~

The second command is separate from both the mixing and all modes. It checks the [extended bound](mixing/extension/README.md) through 0.9784215, including both 653-cell arithmetic calculations and the additional integer band through 0.9784. To run the redundant band through 0.9782 as well, append the argument **all** to that command.

The [finer mesh](mixing/fine/README.md) extends that direct band from 0.9784 to 0.97855, verifies it with two implementations and proves the scalar extension to **0.9785564**. Run this separate replay after the earlier intervals. Allow 1 GiB of working space. Append **quick** for just the source identities and scalar calculation.

~~~sh
OMP_NUM_THREADS=5 bash mixing/fine/replay.sh
~~~

## Fresh counts for the extension results

Install a C++17 compiler available as `g++` and GMP with its C++ interface, including development headers. On Debian and Ubuntu the relevant packages include `g++` and `libgmp-dev`. This command can take several minutes.

~~~sh
python3 verify.py recount
~~~

The [gate calculation](checks/fork/IDENTIFICATION.md) compares direct counts with a reconstruction using only inner data. The [ten-field check](checks/separation/README.md) includes two counts of the 80 key inputs, the leaf example and the projection certificate. The [51-field check](checks/wide/README.md) reconstructs the branch tables by two different lattice transfers and checks rational identities for both bounds. Some compilers warn about a missing return in a renamed, unused entry point in `layers.cpp`. The counters call their own entry points.

## Working with the expanded tables

`checks/` contains the human-readable notes, code, small tables and reference transcripts. The 83 largest data files are stored individually under `tables/` with an added `.xz` suffix. The original relative paths are restored before any check. [SHA256SUMS](checks/SHA256SUMS) covers every restored file except itself. It includes the manifests for the two projection packages. The verification command also rejects missing, extra and duplicate manifest entries.

To inspect the raw evidence or run individual commands, choose a new directory outside the source tree. For example, run the following from the repository root.

~~~sh
python3 verify.py extract ../cubic-replay
cd ../cubic-replay
bash gates.sh
bash separation/check.sh
bash wide/check.sh
bash even.sh short
bash trident.sh short
bash fork.sh short
~~~

The remaining commands assume the expanded directory as the working directory. Use `bash fork.sh short 22` for the three doubly adjacent geometries. Use `bash fork.sh short 35` for all sixteen with at least one adjacency. The default through geometry 51 also checks the final paths and classification. The three scripts with `short` use the following methods.

| Script | Profile | Method | Main output |
|---|---|---|---|
| `even.sh` | $(0,2,9)$ | [Second-shell pairs](checks/second/METHOD.md) | [Extrema and 128 obstructions to single moves](checks/second/RESULT.md) |
| `trident.sh` | $(2,1,8)$ | [Mixed triples](checks/trident/METHOD.md) | [Extrema and a six-site improvement rule](checks/trident/RESULT.md) |
| `fork.sh` | $(1,2,8)$ | [Outward paths](checks/fork/METHOD.md) | [Extrema and sharp two-step paths](checks/fork/RESULT.md) |

## Rerunning numerical searches

Run these commands separately. The `full` modes can each take hours. Use little-endian Linux x86-64 with AVX2, AVX-512 (F, DQ, BW, VL), BMI2, GCC with C++20, OpenMP, GMP and `zstd`. Some steps use Linux memory-backed files. Allow roughly 12–16 GiB of available RAM and at least 16 GiB of temporary disk for a large run. Native compilation uses the host instruction set. Keep round-to-nearest, gradual underflow, disabled fused contraction and the supplied compiler flags. Do not enable fast math.

~~~sh
OMP_NUM_THREADS=6 bash even.sh full
OMP_NUM_THREADS=6 bash trident.sh full
OMP_NUM_THREADS=6 bash fork.sh full
~~~

Each run uses a temporary directory that is removed at exit. To retain a run, set `WORK` to a new absolute path outside the evidence tree. Do not reuse it between runs. Thread scheduling may change progress messages and the order of retained records. The checks compare deterministic totals, digests and sorted retained rows as appropriate.

For the latest profile, intermediate commands can check a smaller computation.

| Command | Fresh work |
|---|---|
| `bash fork.sh build` | Geometry, earlier coverage exclusions, destination data, indices and error controls |
| `bash fork.sh paths` | Improving single-step paths from one source and its 32,480 terminal assignments |
| `bash fork.sh routes` | Terminal integer counts, route checks and 4,060 vacancy-only assignments using saved starting intervals |
| `bash fork.sh slice` | Eleven-pin example, deletions and two-site extension slice |
| `bash fork.sh recount` | Geometry and selected integer counts from the archived screening results |
| `bash fork.sh full` | All blocks of the interval search, threshold checks, selected recounts, paths and totals |

Fresh gate counts are a separate command, `bash gates.sh recount`. Earlier profile traversals and earlier coverage remain inputs to the last sweep. A complete new sweep of a profile therefore has a narrower scope than reconstruction of the entire research history.

## Provenance

The current material combines the second-shell pair, mixed triple, outward-move, gate identification, ten-field projection and 51-field separation calculations. Overlapping numerical records agree byte for byte. The public notes update cross-references and identify incomplete historical packages. The [fixed weights](checks/fork/candidate/weights.txt) have SHA-256 `ad903329aa2b856363143dd9353a4fa86f7bc8a11b03dc4fac23be6203431562`. Intermediate caches, compiled programs and solver search histories are unnecessary for these checks.
