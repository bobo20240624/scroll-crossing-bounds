# A sufficient condition for a crossing that survives motion

Let P and Q be the endpoints of one mesh edge. Let A, B, C, D be the cyclic
corners of a nonincident cell. All coordinates are converted from their
stored binary floats to a common integer scale. The spatial search uses
floating point, but a reported positive result requires the following
integer checks.

## 1. Project along the line

Write u = Q − P and vᵢ = cornerᵢ − P. Require all four signed determinants
det(u, vᵢ, vᵢ₊₁) to have the same strict sign, taking indices modulo four.

Project perpendicular to u. The line PQ projects to the origin. Every
projected straight edge advances the polar angle by a strictly positive
amount less than π, or all four advance in the opposite sense. No edge
contains the origin. As the polygon closes, the total angle must be a
multiple of 2π strictly between 0 and 4π in magnitude. Its winding is ±1.
A continuous filling disk avoiding the origin would contract this boundary
in the punctured plane, impossible at nonzero winding. Any such filling
therefore meets the infinite line.

## 2. Keep that meeting inside the segment

At P find a fixed vector n for which every n·(corner − P) and n·(Q − P)
is strictly positive. Any point of the convex hull on the line has a
strictly positive parameter from P toward Q. Repeat from Q toward P with
its own vector. Together these strict half spaces place all line hits in
the open segment. Try the edge direction and normals of all corner triples,
orienting each as needed. Failure to find such a vector is inconclusive.

Bilinear interpolation is a convex combination of the four corners with
straight boundary edges. Both planar triangulations also obey these
conditions. There is no assumption that the four corners are coplanar.

## 3. A bound for all coordinate perturbations

Allow each original coordinate to move independently by at most r. Each
difference vector moves by at most t = 2r in each component. Expansion by
multilinearity bounds the change in a determinant on columns a, b, c by

```text
t ( ||b×c||₁ + ||c×a||₁ + ||a×b||₁ )
+ 2 t² ( ||a||₁ + ||b||₁ + ||c||₁ )
+ 6 t³.
```

The middle bound follows because each component of a cross product of
two perturbations is at most 2t² in magnitude. The cubic term bounds the
six signed products separately. Require the original determinant magnitude
to exceed this entire expression. A fixed supporting vector n still works
if its smallest original projection gap exceeds t ||n||₁. It is enough for
one candidate vector to work at each end. Those vectors are kept fixed as
the corners move.

All comparisons use arbitrary-precision integers. A monotone binary search
returns the largest passing multiple of 1/4096 voxel for this particular
sufficient bound. The physical motion needed to eliminate the intersection
may be larger. The value zero means only the exact stored geometry was
certified at this resolution.

## 4. Rechecking and ranking

The search indexes box centers in the infinity norm. For two overlapping
boxes, the maximum coordinate distance between centers is at most the
larger maximum side length. The larger cell queries its neighborhood, ties
broken by ID. The exact predicate then checks boundary edges in both
directions. The best bound per unordered pair is retained.

A separate Cramer solve checks the certified edge against the two possible
triangle splits of the second cell. It has no access to the winding proof.
A disagreement aborts the audit. Both methods use the same decoded inputs.
Replaying the witness needs only the original mesh and the listed cells.
The hashes include the mask if present. Region grouping is a review heuristic
and never participates in the proof.
