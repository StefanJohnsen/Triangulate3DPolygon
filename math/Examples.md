# Geometry in pictures

See [Robust calculations for 3D polygons](README.md) for the precision problems behind these examples.

Compare each pair. What changed, and what stayed the same? The first ten tests in [MathTests.cpp](MathTests.cpp) check these examples.

**Try it in 3D.** Download [Explore.html](Explore.html) and open it in a browser. Drag either picture to rotate both. Try **Top view** on example 9. The file works offline.

## 1. How long is one step?

![A sloping edge goes three units across and four up. A unit arrow covers one fifth of it.](pictures/length.svg)

A point is a location. A vector is a move. For A = (0, 0, 0) and C = (0, 3, 4), `subtract(C, A)` gives the move from A to C.
`magnitude()` measures its length, √(3² + 4²) = 5. `normalize()` divides by 5 to keep the direction and give one unit step.

## 2. How much of one arrow points along the other?

![The projection of v along u grows from zero to two units.](pictures/dot.svg)

Imagine the shadow of **v** on **u**. The dot product `dot(u, v)` multiplies the length of **u** by the signed length of that shadow.
Perpendicular arrows give zero. A shadow pointing backwards gives a negative result.

## 3. Which way does the triangle face?

![Swapping AB and AC flips the gold arrow. The area stays 10.](pictures/cross.svg)

A **normal** points straight out of a surface. `cross(AB, AC)` gives such a vector. Its length is twice the triangle’s area.
The sides here meet at a right angle, so the area is 4 × 5 ÷ 2 = 10. `triangleAreaVector(A, B, C)` takes extra care when the sides are nearly parallel.

## 4. Is Q on your left?

![Q is left of A to B and right of B to A. R switches sides too.](pictures/turn.svg)

Walk along the white arrow with your head pointing along the normal. Turn around and Q changes sides.
Use `turnOnLine()` with two endpoints or `turn()` with a starting point and a direction.
For points in the plane and a unit normal, `NoTurn` means the distance to the line is at most `epsilon`, regardless of edge length.

## 5. Does the edge reach P?

![P moves from the midpoint of AB to one unit beyond B.](pictures/segment.svg)

Both positions give `NoTurn`. The line goes on forever. `pointOnLine()` checks the **finite segment**, so it also tests the distance to an endpoint when P lies beyond it.

## 6. Which part of the circle counts?

![The short sweep from u to v contains P. The long sweep from v to u excludes P.](pictures/sector.svg)

Follow the gold arc. `pointInSector()` checks both boundary rays. In the 90° corner, P must pass both side tests. In the 270° corner, passing either is enough. The boundary counts as inside.

## 7. What does reversing a polygon change?

![The same seven tiles have an upward normal in clockwise order and a downward normal in reverse.](pictures/winding.svg)

`polygonAreaVector()` combines all edges. Seven unit tiles give a vector of length 14. `normalPolygon()` reduces that length to one.

**Watch the order.** The code treats clockwise vertices as facing you. For the same three vertices in the same order, `polygonAreaVector()` points opposite to `triangleAreaVector()`.

## 8. Where would the plate balance?

![Removing nine tiles moves the balance point from the center of the square into the empty corner of the L.](pictures/centroid.svg)

Imagine a plate of uniform thickness and density. `centroidPolygon()` weights each triangle by its signed area so cutouts subtract weight.
The balance point **G** can even lie outside the remaining material.

## 9. Do the segments meet in space?

![AB and CD cross in a top view. Lowering CD closes a gap of one unit.](pictures/crossing.svg)

`closestPointParameters()` locates the nearest points on two nonparallel lines. Here both parameters are 0.5, meaning halfway along each segment.
Only the second pair meets. `lineIntersectLine()` checks the segment limits and the gap in 3D.

## 10. Which corner can P see?

![A red path crosses an edge. The gold path reaches a visible corner directly.](pictures/visible.svg)

`lineIntersectPolygon()` checks the path against the outline. When the destination is a known vertex, its own edges can be skipped.
`getClosestVertex()` picks the nearest corner reachable without crossing another edge.
