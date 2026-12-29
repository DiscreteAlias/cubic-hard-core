# What has been counted?

[Project overview](../README.md) · [Verification guide](../VERIFICATION.md)

All figures below refer to the [same rational exterior](../checks/fork/candidate/weights.txt) at unit interior activity. The support consists of eleven distinct nonroot sites in $B_3$. A *support orbit* forgets the query and spins. A *comparison class* includes them and the root status, modulo the full 48 signed coordinate permutations. A *labelled comparison* keeps the lattice coordinates. Orbit sizes vary.

There are **143,903,323,352,205** comparison classes in the tenth layer. The query counts toward the eleven nonroot support sites when it is away from the origin. For a root query, all eleven nonroot sites are pinned. Both branches must have positive mass. See the [counting convention](../checks/fork/METHOD.md) and the [historical geometry review](../checks/a11geo/REVIEW.md).

## The last three profiles

Each gain excludes every case already credited. This matters because a forced vacancy can be deleted without changing either branch mass. Some other cases have an exact zero response or follow from an earlier reduction. The profile totals measure the sizes of the statements, while the gains measure changes to the cumulative count.

| Profile | Legal classes | Already covered or forced | Further zeros | Further isolation | New credit |
|---|---:|---:|---:|---:|---:|
| [(0, 2, 9)](../checks/second/proof/reconcile.log) | 10,579,162,281,030 | 6,674,980,491,181 | 1,914,306,936 | 0 | 3,902,267,482,913 |
| [(2, 1, 8)](../checks/trident/proof/reconcile21.log) | 4,813,955,358,411 | 2,681,367,369,933 | 10,655,701,779 | 0 | 2,121,932,286,699 |
| [(1, 2, 8)](../checks/fork/proof/reconcile51.log) | 14,550,081,196,229 | 10,769,623,348,072 | 5,946,844,249 | 21,273,387,823 | 3,753,237,616,085 |

The 32 geometries of $(1,2,8)$ split by how many second-shell sites touch the first-shell site. The [three doubly adjacent geometries](../checks/fork/proof/reconcile22.log) account for 770,043,064,927 classes. The [sixteen geometries with at least one adjacency](../checks/fork/proof/reconcile35.log) include those three. Neither subtotal should be added to the final count.

## Cumulative record

| Stage | Additional classes | Classes covered | Evidence here |
|---|---:|---:|---|
| Earlier refit, forced cases, shell and previous reductions | — | 107,243,549,986,019 | [Historical summary](../checks/one/RESULT.md) |
| One interior site and extra reductions | 4,209,508,519,670 | 111,453,058,505,689 | [Historical result](../checks/one/RESULT.md) |
| Two first-shell sites | 1,166,261,118,449 | 112,619,319,624,138 | [Recorded count](../checks/two/proof/reconcile.log) |
| Three first-shell sites | 459,449,386,329 | 113,078,769,010,467 | Historical subtotal |
| Four first-shell sites | 88,002,059,233 | 113,166,771,069,700 | Historical subtotal |
| Five first-shell sites | 7,632,098,659 | 113,174,403,168,359 | Historical subtotal |
| One first-shell and one second-shell site | 3,258,906,872,485 | 116,433,310,040,844 | [Recorded count](../checks/pair/proof/reconcile.log) |
| Two second-shell sites | 3,902,267,482,913 | 120,335,577,523,757 | [Replay](../checks/second/RESULT.md) |
| Two first-shell and one second-shell site | 2,121,932,286,699 | 122,457,509,810,456 | [Replay](../checks/trident/RESULT.md) |
| One first-shell and two second-shell sites | 3,753,237,616,085 | 126,210,747,426,541 | [Replay](../checks/fork/RESULT.md) |

The last three rows add **9,777,437,385,697** classes to the inherited baseline. Coverage is **87.70523465…%** with **17,692,575,925,664** classes open. In labelled coordinates the final count is 6,057,388,467,432,166 of 6,906,510,908,600,732. The verification command checks both chains of totals against the reconciliation records from the mixed pair onward.

## Which claims can be replayed?

- The last three profiles include scripts for checking saved results and rerunning their numerical sweeps. The preceding coverage and earlier comparison banks are inputs. The [gate](../checks/fork/IDENTIFICATION.md), [ten-field](../checks/separation/README.md) and [51-field](../checks/wide/README.md) checks have separate fresh integer recounts.
- Earlier stages retain selected tables, code and mathematical notes, including the [ten-pin refit](../checks/pkg10/ten/proof/result.md), [interval analysis](../checks/pkg10/a10intervals/REVIEW.md), [weight and budget review](../checks/a11refit/REVIEW.md) and [convex-hull calculations](../checks/a11hull/REVIEW.md). Their full runs cannot be regenerated from this checkout. The three historical subtotals use the recorded increments. Their combined total connects the two adjacent retained checkpoints.
- A fresh [distance-five proof](../radii/five/README.md) covers every interior mask. The [distance-six proof](../radii/six/README.md) covers an intact radius-three ball and [excludes all first- and second-shell holes](../radii/six/inner.md). The unrestricted distance-six claim still needs a full certificate. The [mixing certificate](../mixing/README.md) establishes the full interval through $0.97770048$. The original certificates were unavailable for comparison. The profile calculations use none of these claims as premises.

A failed test on a fourth-shell site or at eleven additional pins has different hypotheses from membership in the tenth layer. Neither resolves the outstanding tenth-layer comparisons.
