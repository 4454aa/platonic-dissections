# Congruent dissections of solid Platonic polyhedra

[中文](README.md) · [Index of 43 explicit cases](CATALOG.md) · [Prior work](PRIOR-ART.md) · [Reproduction](REPRODUCE.md) · [Look up a solid and a count](https://platonic-dissections.zhangyingqi-150.chatgpt.site/) · [Tetrahedron sections](https://platonic-dissections.zhangyingqi-150.chatgpt.site/t16.html) · [Octahedron viewer](https://platonic-dissections.zhangyingqi-150.chatgpt.site/octahedron.html)

This is a collection of AI-assisted research notes, data and checkers, released for review. The proofs have not been peer reviewed or formalized. No priority claim is made. Most of the technical notes are in Chinese.

## What counts as a dissection?

A solid $P$ is the union of $k$ isometric images of a single set $Q$, with pairwise disjoint interiors. Each copy is a finite union of full-dimensional closed convex polyhedra. A single isometry moves the entire copy. Reflections and disconnected parts are allowed unless a stronger property is specified. The parts need not be similar to $P$. The viewer demonstrates congruence without any guarantee of collision-free disassembly.

## What changed in v0.2.0

* A regular octahedron admits [27 pieces with path-connected interiors](connected/O27.md) using only proper isometries. The [51-piece construction](octa5/正八面体五十一等分.md) uses 24 orientation-reversing placements. Its specific placement list rules out a connected interior. [Inverse verification](audit/oct_inverse.py) checks both tables.
* In the [two-center model](octa5/两组奇数排除.md) the orthogonal parts belong to the octahedron's symmetry group and the center has exactly two preimages. The manuscript gives precisely 5, 7, 9, 11, 15, 21, 27 and 51 for odd counts at least five. Its [13-piece exclusion](octa5/pairs13/README.md) needs both assumptions.
* The [16-piece tetrahedral dissection](connected/T16.md) now has path-connected interiors. Eight placements reverse orientation. An [independent check](audit/coordinates.py) verifies coverage and connectivity from [3D coordinates](connected/examples/T16.json). The [grid argument](connected/grid-family.md) also covers 32, 64 and every multiple of eight from 80 onwards. Among multiples of four, interior connectivity is still open here for 40 and 56.
* The dodecahedral [32](golden/d32.md) and [50](smallgold/D50.md), the icosahedral [14](golden/i14.md) and [all multiples of six](smallgold/I6.md) are proof manuscripts. D50 and I14 use proper motions. The finite checks cover local tables and arithmetic. Global assembly still relies on the written arguments.
* New [necessary conditions for five tetrahedral pieces](orientation.md) constrain vertex preimages and their normal systems. In the proper seven-piece problem with finite orientation group, the [three-plus-one case](tetra7/INDEX.md) remains. See also the [test for an actual symmetry in the generated group](decidability/motion-kernel.md) and the [discrete placement solver](decidability/discrete.md).
* The [600-row table](份数表.csv) counts each solid at each integer from 1 through 120. Including elementary constructions and general proofs, coverage increases from 285 to 296. This is a count of entries in the collection. No external priority is inferred.

## Two compact examples to check first

**A regular tetrahedron in seven parts.** Take the simplex of nonnegative four-vectors with coordinate sum 14. The first three placements are powers of the cycle on coordinates 0, 1, 2. The other four are $x\mapsto e_3+p(x-e_0)$, where $p$ ranges over the powers of the cycle $(0\ 2\ 1\ 3)$. Two reverse orientation. Each of three tables covers all 33,096 chambers once. Mixing the tables in bands gives a path-connected prototype that stays path-connected after removal of any set of one-dimensional Hausdorff measure zero. Interior connectivity is [obstructed for these placements](connected/T7-obstruction.md). See the [construction](tetra7/README.md), [data](tetra7/t7.hex) and [inverse check](tetra7/backward.py).

**A regular octahedron in five parts.** On $|x|+|y|+|z|\le20$ take the identity, the two nontrivial cyclic coordinate shifts, and
$$
(x,y,z)\mapsto(-x-1,1-y,z),\qquad
(x,y,z)\mapsto(x+1,-z,y-1).
$$
All five placements preserve orientation. The [8,981-byte seed](five/seed5.z) covers 95,880 rank regions with multiplicity one. Six compatible relabellings of this seed and a [band construction](connected/lemma.md) yield a prototype with path-connected interior. See the [proof](five/README.md). A [second construction](octa5/正八面体五等分.md) uses 3,196 whole cells per part and permits point contacts.

Run from the repository root with Python 3.10+ and assertions enabled.

```sh
python3 -B five/check.py
python3 -B tetra7/check.py --original
python3 -B tetra7/backward.py
python3 -B recheck.py examples
```

## Scope of the wider claims

The explicit index covers 16 tetrahedron counts and 27 octahedron counts. The 83 construction records are grouped by solid and count. For 21 of these 43 cases a finite construction uses proper motions and has path-connected interiors. Other manuscripts argue for the following families for every integer $n\ge1$.

| Solid | Claims in the manuscripts |
|---|---|
| Tetrahedron | [All $6n$](general/connected-6k.md) with proper motions and path-connected interiors. [All $4n$](unbounded/INDEX.md) allowing reflections, with [path-connected interiors for odd $n$](unbounded/connected_odd.md) |
| Cube | All counts by parallel slabs |
| Octahedron | [All $4n$](general/connected-4k-O.md) and [all $6n$](general/connected-6k.md) with proper motions and path-connected interiors |
| Dodecahedron | [All $6n$](smallgold/D6.md) and [all $15n$ with proper motions](golden/fifteen.md) |
| Icosahedron | [All $6n$](smallgold/I6.md) and [all $15n$ with proper motions](golden/fifteen.md) |

For the last two solids no connectivity is assumed. [Additional cases](golden/README.md) include 16, 32, 80 and 160 for both solids. These arguments use finite checks together with mathematical constructions. Reviewers should check the conversion of signed relations to actual tilings, boundary layers, and finiteness of the final polyhedral partition.

If correct, the $6n$ argument answers the [2021 unboundedness question](https://math.stackexchange.com/questions/4132085) in this model. For the [2024 connected-parts question](https://mathoverflow.net/questions/471611), see the [16- and 20-part certificates and the connectivity step](certificates/README.md).

**Five parts for the regular tetrahedron remain open here.** The [finite-group argument](arcs/README.md) and [density argument](arcs/dense.md) would force the closure of the group generated by the relative placements to contain $\mathrm{SE}(3)$. This is a necessary condition. The [decision problem](decidability/README.md) with only the solid and the count as input is semidecidable. The undecidability arguments use an additional admissible region for one entire part.

## Prior work and attribution

A [Chaoli forum post, reply 6](https://chaoli.club/index.php/12478) reports nontrivial tetrahedral and octahedral dissections without specifying counts. The linked material reviewed here does not resolve possible overlap. Oleksiy Babanskyy's [five-piece obstruction](https://github.com/aconsciousfractal/Congruent-Dissections-of-the-Regular-Tetrahedron/blob/9d29adff0ea51ecf90636515c504f55ef2811d32/PUBLIC_CLAIM_BOUNDARY.md) assumes convexity and boundary-role homogeneity. The lattice work builds on questions about [signed tilings](https://imi.pmf.kg.ac.rs/kjm/pub/kjom493/kjm_49_3-9.pdf). The matching arguments explicitly draw on [Qian Tang](https://github.com/dtq1997/polygon-dissection) and [4454aa](https://github.com/4454aa/even-sided-regular-polygons-in-eight). The [comparison record](PRIOR-ART.md) gives sources, limitations and the scope of the text and code comparison. Reports of earlier work with a date, hypotheses and a checkable construction are welcome.
