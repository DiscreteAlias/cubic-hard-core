# Two first-shell sites, one second-shell site and eight third-shell sites

Lunars Research · December 2026 · Hard-core model on the cubic lattice · Unit activity

## Finite theorem

Use the unchanged [ten-pin exterior](candidate/weights.txt). In the radius-three window, choose two distinct sites on the first shell, one on the second and eight on the third. For a nonroot query fix the other ten spins and put the root in any of its vacant, occupied or free states. Alternatively query the root with all eleven nonroot spins fixed. Include every signed coordinate permutation and require both query branches to have positive mass.

For every such comparison the signed response $R$ defined in [the method note](METHOD.md) is nonnegative and strictly below one. The two largest values of interest have the following rational enclosures. All decimal endpoints in this table are exact rationals.

| Population | Lower endpoint | Upper endpoint | Classes | Images |
|---|---:|---:|---:|---:|
| All legal comparisons | 0.987992231663321196959299769041189524 | 0.987992231663321196959299769041189525 | 2 | 96 |
| Unforced | 0.982673837864759926445648770474163128 | 0.982673837864759926445648770474163129 | 1 | 48 |
| New credit | 0.982673837864759926445648770474163128 | 0.982673837864759926445648770474163129 | 1 | 48 |

The [joint calculation](proof/joint.log) shows a margin to one exceeding 0.0120077683366. The earlier T1 response of 0.999752245136690423… is strictly larger, as is the earlier two-interior threshold 0.988695979637994911… . The [standalone check](../Lunars-Cubic-Mixed-Triples-Arithmetic.py) recomputes these comparisons from integer vectors. Only the unforced maximum is a new comparison at this height. A fixed nonroot vacancy adjacent to a common fixed occupation can be removed from both branches. Unforced excludes these vacancies. New further excludes earlier list credits and structural zeros.

## The twelve interior configurations

In each row fix the first site at $(-1,0,0)$. The second first-shell site is $d$ and the second-shell site is $b$. The adjacency column counts how many of the two first-shell sites touch $b$. The image count is for the interior triple. The score columns show truncations of exact maxima. Each link gives all winning pins for that geometry. The first computation was row 10, the only shared neighbor.

| ID | $d$ | $b$ | Adjacent | Images | Gross classes | New classes | Full | Unforced | New |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|
| [10](proof/peaks10.log) | (0,-1,0) | (-1,-1,0) | 2 | 12 | 171,244,254,484 | 30,674,897,795 | 0.98628099918256 | 0.98267383786475 | 0.98267383786475 |
| [11](proof/peaks11.log) | (1,0,0) | (-1,-1,0) | 1 | 24 | 388,279,933,816 | 110,800,160,991 | 0.96901985061035 | 0.96901985061035 | 0.96901985061035 |
| [12](proof/peaks12.log) | (0,-1,0) | (-1,1,0) | 1 | 24 | 388,279,933,816 | 110,626,951,433 | 0.97171322186965 | 0.97171322186965 | 0.97171322186965 |
| [13](proof/peaks13.log) | (0,-1,0) | (-1,0,-1) | 1 | 48 | 776,369,856,768 | 220,898,757,676 | 0.97600537302402 | 0.97600537302402 | 0.97600537302402 |
| [14](proof/peaks14.log) | (1,0,0) | (-2,0,0) | 1 | 6 | 93,863,862,769 | 24,891,312,348 | 0.97872402842715 | 0.96752080114407 | 0.96752080114407 |
| [15](proof/peaks15.log) | (0,-1,0) | (-2,0,0) | 1 | 24 | 375,353,841,484 | 99,375,330,520 | 0.98799223166332 | 0.97779290000172 | 0.97779290000172 |
| [16](proof/peaks16.log) | (1,0,0) | (0,-2,0) | 0 | 12 | 231,511,392,460 | 127,145,095,337 | 0.97872402842715 | 0.96648159365557 | 0.96648159365557 |
| [17](proof/peaks17.log) | (0,-1,0) | (0,0,-2) | 0 | 24 | 462,870,175,314 | 253,767,019,697 | 0.98111995004488 | 0.97239754690531 | 0.97239754690531 |
| [18](proof/peaks18.log) | (0,-1,0) | (0,2,0) | 0 | 24 | 462,976,165,044 | 253,705,780,800 | 0.97777916290626 | 0.97340445422650 | 0.97340445422650 |
| [19](proof/peaks19.log) | (1,0,0) | (0,-1,-1) | 0 | 12 | 243,881,995,494 | 148,629,650,549 | 0.96468630465347 | 0.96468630465347 | 0.96468630465347 |
| [20](proof/peaks20.log) | (0,-1,0) | (1,1,0) | 0 | 12 | 243,914,234,322 | 148,197,593,831 | 0.94896857857863 | 0.94896857857863 | 0.94896857857863 |
| [21](proof/peaks21.log) | (0,-1,0) | (0,1,-1) | 0 | 48 | 975,409,712,640 | 593,219,735,722 | 0.96604522207684 | 0.96604522207684 | 0.96604522207684 |

### Full maximum and its exact tie

Use a free root, query $(-1,-1,-1)$, occupy $(0,0,3),(0,3,0)$ and fix seven vacancies
$$
(-3,0,0),\ (0,-3,0),\ (0,0,-3),\ (0,0,1),\ (0,1,0),\ (0,1,2),\ (1,2,0).
$$
Choose the remaining vacancy at $(0,0,2)$ or $(0,2,0)$. Each is forced by one occupied tip. They are two distinct classes of 48 images, reducing to the same ten-site comparison. The integer branch vectors agree for all ten active fields. Both classes are in geometry 15, where $b$ is axial and adjacent to one first site.

### Unforced maximum

Keep the root free, query $(-2,-1,0)$ and occupy $(0,3,0),(3,0,0)$. Use the vacancies
$$
(-3,0,0),\ (-1,-2,0),\ (0,1,0),\ (1,0,0),\ (1,1,0),\ (1,2,0),\ (2,0,-1),\ (2,1,0).
$$
This is a single new class of 48 images. The interior pins are the two first-shell unit vectors and their sum. Geometry 10 itself reaches 0.986280999182561588… only with forced pins.

## Sharp restriction on unforced responses

Define $c$ to be the exact score of the following event. Query $(-1,-1,-1)$ with the root free and only $(0,0,3)$ occupied. Fix the nine vacancies
$$
(-3,0,0),\ (0,-3,0),\ (0,0,-3),\ (0,0,1),\ (0,1,0),\ (0,1,1),\ (0,1,2),\ (0,2,1),\ (1,0,2).
$$
The [two integer counts](proof/sharp.log) give
$$
0.979309080691396780320011700896858053 < c <
0.979309080691396780320011700896858054.
$$

**Every unforced comparison with $R>c$ has the following form.** Its root is free, its query is on the third shell, and its first-shell sites are perpendicular signed coordinate unit vectors $a,d$. Its second-shell site is $a+d$. All three interior sites are vacant. The only occupied pins are $3a,3d$. The condition is necessary. The one-tip exception at $c$ shows the strict cutoff is sharp. The largest unforced response outside geometry 10 is 0.977792900001726242… .

Exactly seven classes with 240 images exceed $c$. Exactly six classes with 216 images exceed 0.98. With forced comparisons included, 231 classes with 10,248 images exceed 0.98. They reduce to 104 classes after deleting forced vacancies. The [threshold ledger](proof/aggregate.log) and [shape table](proof/sharp.log) give the breakdown.

## Moving one pin outwards

Keep the query, root state and the other fixed spins. Release one fixed interior pin and fix a spin at an unused third-shell site. Use each trial separately. Normalize the query by **any** signed permutation making the coordinates nonnegative and nonincreasing. Every rule below works in every such frame. Trial sites are given in these normalized coordinates.

### Exact test at the seven leading unforced classes

Release the second-shell site. Test all 30 possible destinations and both spins per destination. The [integer marginal calculation](proof/elite.log) checks all 420 proposals and finds exactly 65 strict gains, each adding a vacancy. No occupied proposal improves a source. All seven original scores have independent integer checks. These values are truncated.

| ID | Source response | Images | Strict improvements | Best response after release |
|---:|---:|---:|---:|---:|
| 4 | 0.982673837864759926445 | 48 | 8 | 0.988038420471929712633 |
| 0 | 0.981490363960533006323 | 48 | 7 | 0.986681796949717582349 |
| 1 | 0.980953641686560268445 | 48 | 6 | 0.985498142084046465146 |
| 2 | 0.980874634289845414315 | 24 | 9 | 0.985780015943170421634 |
| 6 | 0.980444953814107714641 | 24 | 13 | 0.990317433788589162520 |
| 3 | 0.980437921375113429983 | 24 | 9 | 0.988038420471929712633 |
| 5 | 0.979631329624421497423 | 24 | 13 | 0.988038420471929712633 |

Try vacancies at $(-2,0,-1)$ and $(0,-2,-1)$, skipping any used site. The best available trial always gains more than 0.00338001696400831089633. No one site works in every case. Exactly 24 unordered pairs work, two of which attain the largest minimum gain. The standalone Python program verifies the integer arithmetic and enumerates these pairs directly.

For instance, at the unforced maximum in the coordinates given above, free $(1,1,0)$ and add a vacancy at $(2,0,1)$. This attains the largest score among all 60 proposals for that release. The response rises from 0.982673837864759926… to 0.988038420471929712… . Only the two first-shell sites remain inside the third shell.

### A uniform rule above 0.97

All **548** unforced classes with $R>0.97$ (24,888 labelled images) are newly covered. They have a free root, an outer query, vacant interior sites and either one or two occupied axial tips. A single release of the second-shell site suffices to increase the response strictly. Across 1,764 normalized frames, try either spin at the unused sites in this list.

$$
(-3,0,0),\ (-2,-1,0),\ (-2,0,1),\ (-2,1,0),\ (0,-3,0),\ (0,0,-3).
$$

The [covering check](proof/rule.log) certifies a guaranteed gain of at least 0.000073266726970722. These destinations were selected on the 289 shared-neighbor classes, then tested without changes on the other 259 classes. Six is the minimum number of common destinations. Exactly two six-site sets work with the second-shell release. Even allowing any interior release still requires six, with 11 optimal sets. This counts destinations, with release and spin chosen separately for each trial.

Restricting the second-shell release to a new vacancy fails for 158 classes. If either first-shell site can also be released, a vacancy always suffices. There is one minimum common list of seven destinations in that version. The rules depend on the earlier high lists for pairs of interior sites. The new absolute maximum is independent of this comparison.

### Why seven destinations are necessary for vacancies

Two explicit examples give a short lower bound independent of the earlier pair tables. Both have free root, query $(1,1,1)$ and occupation only at $(-3,0,0)$. Prescribe vacancies at
$$
(-2,-1,0),\ (-2,0,1),\ (-1,0,0),\ (0,0,3),\ (0,3,0),\ (3,0,0).
$$
Add one of the following triples of vacancies.

| Source | Three additional vacancies |
|---|---|
| A | $(-2,0,-1),(-1,0,1),(0,0,1)$ |
| B | $(-2,1,0),(-1,-1,0),(0,-1,0)$ |

The scores are 0.971009745723138802… and 0.973325497654101772… respectively. In A the only improvement by adding a vacancy releases $(-1,0,0)$ and adds $(-2,1,0)$, even if any of the three interior pins may be released. Its coordinate permutations are the six distinct permutations of $(-2,0,1)$. The normalized query admits all six permutations, so any common list must contain all six sites. In B no such site works in any frame. The intersection of B's improving vacancy destinations over its six frames consists of $(-1,-1,-1)$ alone. Thus a seventh destination is necessary, and a list of seven is uniquely specified. The covering calculation above proves sufficiency.

For A, if only the second-shell pin can be released, the unique improving proposal adds an occupation at the negative axial tip $(0,-3,0)$. Hence all three negative tips are mandatory in any common list for that release even if either spin is available. The [two-example test](proof/necessity.log) checks all 360 proposals using exact integers and records the complete lists of improvements.

## Disjoint credit

The [reconciliation](proof/reconcile21.log) checks 275,352,044 support orbits and all four root statuses. The full sweep includes every previous credit in this profile. Subtracting overlaps gives the incremental result.

| Measure | Symmetry classes | Labelled comparisons |
|---|---:|---:|
| Gross comparisons | 4,813,955,358,411 | 231,038,615,094,144 |
| Prior lists or forced vacancies | 2,681,367,369,933 | 128,686,565,248,128 |
| Further structural zeros | 10,655,701,779 | 511,330,755,048 |
| New coverage | 2,121,932,286,699 | 101,840,719,090,968 |
| Cumulative covered | 122,457,509,810,456 | 5,877,248,857,141,672 |
| Still open | 21,445,813,541,749 | 1,029,262,051,459,060 |

Coverage by symmetry class rises from 83.62251456…% to 85.09706861…%. The denominator is 143,903,323,352,205. The ten-pin exterior was unchanged throughout. This certificate concerns this finite profile. It does not resolve the remaining comparisons or strong spatial mixing on the full lattice at unit activity.
