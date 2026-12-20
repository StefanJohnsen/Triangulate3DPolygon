# Robust calculations for 3D polygons

A `double` holds about 16 significant digits. That is usually plenty. But geometry code often subtracts two numbers that are almost equal, and then the digits that decide the answer can be the very ones that were rounded away. A thin triangle ends up with zero area. Two lines that cross look parallel.

Each section below takes one such case and shows what goes wrong and what `TriangulatePolygon.h` does about it. Most sections link to the [C++ test](MathTests.cpp) that checks the case. The drawings exaggerate small gaps and thin shapes so that you can see them.

New to vectors, normals and cross products? Start with the [illustrated geometry examples](Examples.md).

<details>
<summary>Which functions should I call?</summary>

The header puts these names in `triangulate`. This is a guide to their roles. The helpers are also visible to callers.

| What you need | Where to start |
| --- | --- |
| Split a planar polygon into triangles | `triangulate()` is the main entry point. |
| Test a side, a corner or a finite edge | `turn()`, `turnOnLine()`, `pointInSector()`, `pointOnLine()` |
| Measure a face or check its winding | `triangleAreaVector()`, `polygonAreaVector()`, `normalPolygon()`, `centroidPolygon()`, `clockwiseOriented()`, `makeClockwiseOrientation()` |
| Test crossings | `lineIntersectLine()` for two segments, `lineIntersectPolygon()` for a segment and a boundary. |
| Find the closest positions on infinite lines | `closestPointParameters()` takes an offset and two directions. See section 10 for the difference between lines and segments. |
| Find visible vertices | `getClosestVertex()` returns an index or a pair. A missing result uses `invalidIndex` in every position, including for [empty inputs](MathTests.cpp#L585). The pair (0, 0) is valid. |
| Add, subtract or scale points | The operators `+`, `-`, `*` and `/` take `Point` and `Vector`, which are two names for the same type. Convert another point type with `Vector(p)` first. |

The calculation helpers include `Expansion`, `ExactVector`, `turnVectors()`, `exactTurn()`, `preciseTriangleArea()`, `precisePolygonArea()`, `fastApproxNormalPolygon()`, `scaleDirection()`, `crossesLine()`, `crossingWithinTolerance()` and `separated()`.

</details>

## 1. Why is one epsilon enough?

Rounding means that a point almost never lands exactly on a line, so the code needs a rule for “close enough”. It uses **one tolerance** for this, `epsilon` (ε). The default is `1e-6`, in the same units as your coordinates. ε is a distance, and the code needs no separate tolerance for angles.

![Q is one epsilon from the line for both a short edge and a long edge.](pictures/tolerance.svg)

Picture a strip painted along the line, reaching ε to each side. A point inside the strip or exactly on its boundary counts as on the line, and `turn()` answers `NoTurn`. The strip is equally wide everywhere, so it makes no difference whether the edge is 1 unit long or 1,000. An angle tolerance would behave differently. It would form a wedge that keeps getting wider the farther you move along the edge.

This holds when the point lies in the plane of the polygon and the normal you pass to `turn()` has length one.

Three related names appear in the code:

- `epsilon2` is ε × ε. The code compares it with squared distances, which saves a square root.
- `epsilon4` is ε² × ε². The code compares it with squared areas.
- **Machine epsilon** is something else. It is the spacing between neighboring `double` values near one, about 2.2 × 10⁻¹⁶. The code uses it to estimate rounding error and to decide when a calculation must be repeated more carefully.

To change the default, define `TRIANGULATE_EPSILON` **before** including [TriangulatePolygon.h](../TriangulatePolygon.h). Use the same value in every source file that includes the header. A project-wide compiler definition such as `/DTRIANGULATE_EPSILON=1e-5` on MSVC or `-DTRIANGULATE_EPSILON=1e-5` on GCC and Clang keeps the definitions consistent.

**How far from the origin can I use 1e-6?** Look at the spacing between two numbers you can actually store. Around 6.6 × 10⁹, one step in `double` is already about 0.95ε. At 10¹², adding ε leaves the stored coordinate unchanged.

<details>
<summary>See where the spacing becomes larger than ε</summary>

![The gold bar spans one epsilon. Near 6.6 billion it spans about one step. Near a trillion it covers only a small fraction of a step.](pictures/coordinate-spacing.svg)

| Positive coordinate | Distance to the next larger `double` | In units of the default ε |
| --- | ---: | ---: |
| 6,600,000,000 | 9.54 × 10⁻⁷ | 0.95ε |
| 8,589,934,592 (2³³) | 1.91 × 10⁻⁶ | 1.91ε |
| 1,000,000,000,000 | 1.22 × 10⁻⁴ | 122ε |

At 2³³ the spacing first exceeds the default ε. The limit applies to the spacing of stored coordinates. Larger coordinates can still work for larger features. If you need details this small, store offsets from a nearby origin **before** converting to `double`. Subtracting the origin later cannot recover a lost digit.

</details>

<details>
<summary>Why can equal() and pointOnLine() disagree?</summary>

Both use ε, but they measure different things. `equal()` compares one coordinate at a time. `pointOnLine()` measures the straight-line distance to the segment.

![Q fits inside the coordinate tolerance square but lies outside the circle of radius epsilon.](pictures/distance-box.svg)

In the picture you look straight down a segment that starts at A and runs up the Z axis. Q is 0.9ε from A in X and 0.9ε in Y.

- Each coordinate is within ε, so `equal()` says `true`. It accepts every point inside the square around A.
- The straight-line distance from A is about 1.27ε, so `pointOnLine()` says `false`. It accepts only points inside the circle of radius ε.

Q sits in a corner of the square, outside the circle.

</details>

<details>
<summary>Can I use my own point type?</summary>

Use one type for all the vertices of a polygon. Give it public numeric members `x`, `y` and `z`, with `P{}` for the origin and `P{x, y, z}` for a point. A simple C++17 aggregate works.

```cpp
struct Vertex
{
    double x, y, z;
};
```

With `float` members, calculations such as `cross()` and `normalize()` use `double` internally, then round each result back to `float` when returning a point. That rounding can happen between steps. A sum or a difference stays in `double` when you convert with `Vector(p)` and use the operators. Scalar results such as `dot()` and `distance2()` stay in `double`.

The [nearest-vertex test](MathTests.cpp#L566) shows why that matters. Two squared distances are 16,777,219.0625 and 16,777,219.515625. Rounding the smaller one to `float` gives 16,777,220. The next vertex would appear closer. Both `getClosestVertex()` overloads keep the best distance in `double`.

</details>

## 2. Why use Shewchuk’s technique?

Because rounding can flip an answer, and his technique catches those cases without slowing down all the others.

To find which side of a line a point is on, the code subtracts one product from another. A positive result means one side, a negative result means the other, and zero means the point is on the line. Only the sign matters.

In the [tilted-plane test](MathTests.cpp#L623) the two products are 10,000,000,200,000,001 and 10,000,000,200,000,000. They differ by one, but a `double` has no room for the last digit and stores both as the same number. Subtract them and the result is zero. The point appears to be on the line, although it is really to one side.

![Keeping the missing one alongside the rounded product preserves the difference.](pictures/remainder.svg)

Jonathan Richard Shewchuk’s [adaptive precision technique](https://www.cs.cmu.edu/~quake/robust.html) works in two stages:

1. Calculate in ordinary `double` and estimate how large the rounding error could be. If the result is clearly larger than that, trust it. Ordinary cases end here, so they stay fast.
2. If rounding could change the answer, calculate again with an `Expansion`. An expansion stores a number as a rounded value plus the small remainders that rounding normally throws away. In the picture the remainder is the `+ 1`.

The `Expansion` class is a C++17 adaptation of the expansion arithmetic in his public-domain [predicates.c](https://www.cs.cmu.edu/afs/cs/project/quake/public/code/predicates.c). It uses `std::fma` to recover the part that is lost when a product is rounded.

## 3. Why have both turn() and exactTurn()?

`turn()` is the fast route and `exactTurn()` is the careful one. Most calls never reach `exactTurn()`.

`turn()` tells you whether a point Q is to the `Left` or `Right` of a line, or within ε of it (`NoTurn`). There are two ways to call it:

- `turn()` takes a starting point and a direction.
- `turnOnLine()` takes the two endpoints A and B. Prefer it when you have them. If B − A gets rounded, the code can go back to the original coordinates.

Both pass the work to `turnVectors()`, which calculates in `double` and estimates the possible rounding error. If Q is clearly outside the ε strip, or clearly inside it, the answer is returned at once. If Q is so close to the edge of the strip that rounding could tip the answer either way, `exactTurn()` repeats the calculation with expansions. It compares squared distances, because taking a square root would add new rounding.

![Three adjacent distances just below, at and just above the left boundary give NoTurn, NoTurn and Left.](pictures/turn-boundary.svg)

The picture shows how sharp the result is. A point at exactly ε still gives `NoTurn`. Move it to the [very next `double` above ε](MathTests.cpp#L601), the smallest step the number format allows, and the answer becomes `Left`.

Pass a tolerance of `0.0` to remove the strip. This tests just the sign for the coordinates you supplied.

## 4. Can a narrow corner disappear?

It could, if the tolerance were applied without care.

A **sector** is the wedge between two rays that start at the same point, like the corner of a polygon. In the picture the two rays are only ε/4 apart at x = 1, so within the tolerance they look like one direction. But they keep spreading. At x = 16 they are 4ε apart, and there is real room between them. Treating the rays as one would erase that opening.

![The white point is clear of both edges. The gold point lies in the upper tolerance strip.](pictures/narrow-sector.svg)

[`pointInSector()`](MathTests.cpp#L765) keeps two questions apart:

- **Is this the narrow wedge or the wide region around it?** The code decides this from the exact side, with zero tolerance, so even a very narrow wedge is recognized.
- **Is the point close to one of the rays?** Here the code uses the ε distance, as everywhere else.

The white point is between the rays and more than ε from both, so it belongs to the narrow wedge only. The gold point is within ε of the upper ray. It is on the shared boundary, so it counts as inside both the wedge and the region around it.

## 5. Why does triangleAreaVector() need preciseTriangleArea()?

Because the usual formula can return zero for a triangle that really has an area.

`triangleAreaVector()` normally subtracts A from B and from C to get two edges, and takes their cross product. The length of that vector is twice the area of the triangle.

Now take [three points in the XY plane](MathTests.cpp#L464): A = (1, 0), B = (10¹⁶, 10¹⁶) and C = (2, 1). The first coordinate of B − A should be 10¹⁶ − 1, but a `double` has no room for the last digit and stores 10¹⁶. The edge becomes (10¹⁶, 10¹⁶). That points in exactly the same direction as the other edge, C − A = (1, 1). Two parallel edges enclose nothing, so the cross product is zero.

![Rounding the first edge collapses the triangle. Keeping the original coordinates gives an area of one half.](pictures/thin-triangle.svg)

The code watches for this. When the cross product is suspiciously small compared with the edges, or a number goes out of range, `preciseTriangleArea()` starts again from the original points **A, B and C**. It keeps the −1 that the subtraction dropped. The result is the vector (0, 0, −1). Its length is one, so the area is 0.5.

## 6. Can the starting vertex change the area?

It must not, but with plain `double` arithmetic it can.

The code finds the area of a polygon with Newell’s method, which adds one term for each edge. For a long, thin polygon these terms are huge, some positive and some negative, and they almost cancel. The area is the small amount left over, so the rounding errors in the large terms can be as big as the answer itself.

The [test](MathTests.cpp#L384) uses a thin triangle ABC with an extra point M in the middle of the long edge AB. M does not change the outline, so the area must be the same whichever vertex comes first in the list.

![Starting at A doubles the plain result and starting at B gives zero. The adaptive result stays at 1,048,576.](pictures/start-vertex.svg)

The table shows the Z component of the area vector for each starting vertex. The plain sum is correct from M and C, twice too large from A, and zero from B. The adaptive result is 1,048,576 every time.

`polygonAreaVector()` gets there in two steps:

1. It measures every vertex from the first vertex. A small polygon far from the origin then gives small numbers to work with.
2. It estimates the rounding error in each component of the result. If a component is no larger than its possible error, `precisePolygonArea()` calculates that component again from the original coordinates, using expansions.

The length of the area vector is twice the area, so the area here is 524,288.

**Why did section 5 give a negative Z component?** The two examples use different scales, but the sign comes from vertex order. For the *same* three points A, B and C, `triangleAreaVector(A, B, C)` uses AB × AC. The polygon code follows the clockwise convention, so `polygonAreaVector()` gives the opposite vector. In section 5 that would be (0, 0, 1). The area is unchanged.

<details>
<summary>How can I check or change the order?</summary>

![Reversing the seven tiles changes the normal from positive Z to negative Z without changing their area.](pictures/winding.svg)

Look at the face from the tip of the supplied normal. `clockwiseOriented()` returns `true` if the vertices run clockwise from there. `makeClockwiseOrientation()` reverses the list in place if it runs the other way. If the dot product of the area vector and the supplied normal is zero, the check returns `false` and the list is left unchanged.

</details>

## 7. Can a vector be too long to normalize?

The vector itself can be fine and the usual calculation still fails.

To normalize a vector you divide it by its length. The result has length one and the same direction. The usual way to find the length is to square each component, add the squares and take the square root. The squaring is the weak spot.

A [square with sides of 10¹⁰⁰](MathTests.cpp#L340) has an area vector of length 2 × 10²⁰⁰. That fits in a `double`, which reaches about 10³⁰⁸. Its square, 4 × 10⁴⁰⁰, does not fit and becomes infinity. Very small vectors have the opposite problem. Their squares round to zero.

![Rescaling a huge area vector before squaring preserves the upward direction.](pictures/rescale.svg)

When the squared length is out of range, `normalize()` first divides all three components by the largest one, ignoring its sign. The largest component is then 1 or −1 and the direction is unchanged, so squaring is safe. A zero vector has no direction and stays zero.

## 8. Does a returned normal prove the face is valid?

No. `normalPolygon()` always returns a vector, even when the polygon has no area and therefore no real normal.

![Three noncollinear points define a plane. Many planes can pass through a single line.](pictures/fallback-normal.svg)

Normally the function uses the whole face. It calculates the area vector and scales it to length one.

When the area vector has length **at most ε²**, the code looks for another way to find the direction. The vector length is twice the area, so this corresponds to an area of at most ε²/2. `fastApproxNormalPolygon()` looks for three vertices that form a proper triangle and uses the normal of that triangle. At an inward corner such a triangle can face the opposite way from the polygon. The code therefore compares its direction with the small area vector and flips it if the two disagree.

If [all the points lie on one line](MathTests.cpp#L470), there is no such triangle. Many planes pass through a single line, so there is no one normal to choose. The function returns (0, 0, 1) as a placeholder that says nothing about the face. For a triangle with a zero area vector the code returns that placeholder directly. Check the area separately when you need a valid face.

## 9. Why move the origin before finding the centroid?

To keep the numbers small.

The centroid is the balance point of the face. Where it lies within the shape should not depend on where the shape lies in the model.

![Translating an L-shaped plate by one million units leaves the balance point 19 units from both local axes.](pictures/local-centroid.svg)

The [L-shaped plate](MathTests.cpp#L527) balances at (19, 19) in its own coordinates. Move the whole plate one million units along X and Y, and the centroid must be (1,000,019, 1,000,019). A calculation that worked directly with coordinates near one million would spend its digits on the million. The small differences inside the plate would be the first to get rounded away.

`centroidPolygon()` therefore measures every vertex from the first vertex, does all its sums with these small offsets, and adds the first vertex back once at the end. This reduces rounding in the sums. The stored vertices and the final result still have the coordinate spacing described in section 1.

The L shape shows one more thing. The function splits the face into triangles that fan out from the first vertex, and some of them reach into the empty cutout. Each triangle gets a signed area, positive or negative depending on which way it turns, so the part over the cutout is subtracted again. Counting every triangle as positive would put weight where there is no material.

**Can the origin be a placeholder too?** Yes. With three or more vertices, if the magnitude of the signed area sum (twice the projected area) is at most ε², `centroidPolygon()` returns (0, 0, 0). Even a [very thin face at z = 1](MathTests.cpp#L508) can give this answer. A valid face can also balance at the origin, so check the area before using the result.

## 10. What does closestPointParameters() find?

It finds where two lines come closest to each other, with one point on each line.

Take two segments, AB and CD, and extend each of them into an endless line. Call the closest point on the first line **P** and the closest point on the second line **Q**. If the lines cross, P and Q are the same point. If the lines pass each other at a distance, P and Q are the two ends of the shortest connection between them. [Here they are one unit apart.](MathTests.cpp#L244)

![The shortest connector is perpendicular to both lines. Each closest point is halfway along its segment.](pictures/closest-pair.svg)

The function does not return P and Q themselves. It returns two numbers that say where they are:

- `t1` is how far P lies from A toward B, as a fraction of AB.
- `t2` is how far Q lies from C toward D, as a fraction of CD.

Zero means the start of the segment, one means the end, and 0.5 means halfway. In the picture above both values are 0.5.

![In a second example the closest points project to one spot, one quarter along AB and three quarters along CD.](pictures/fraction-view.svg)

The second picture shows another pair of lines. The view from above looks straight down the connection between P and Q, so the two points land on the same spot. Now count squares. P is 2 of 8 units along AB, so `t1 = 0.25`. Q is 3 of 4 units along CD, so `t2 = 0.75`.

![The first pair meets at the midpoints. The second pair meets far beyond the ends of the solid segments.](pictures/line-parameters.svg)

The lines are endless, so the values can be below zero or above one. In [this test](MathTests.cpp#L909) `t1 = t2 = 4`. The lines meet four segment lengths from A and C, which is three lengths past B and D. The lines meet, but the **segments** never do. Even when both values lie between zero and one, P and Q can still be a unit apart, as in the first picture.

The return value is `true` when both positions were found. It does not tell you how far apart P and Q are. Parallel lines are equally far apart everywhere and have no single closest pair, so the function returns `false`.

<details>
<summary>How does the code find the two positions?</summary>

The function takes three vectors. One is the offset between the two starting points, `C − A`. The other two are the directions `u = B − A` and `v = D − C`.

The cross product `u × v` is perpendicular to both lines, so it points along the shortest connection between them. Looking along it gives the view where P and Q land on the same spot, as in the second picture. In that view each fraction is a ratio of two signed areas, and that is how the code calculates `t1` and `t2`.

One step needs care. The calculation needs the length of `u × v`, and the usual way to find a length squares the vector first. For an [extremely shallow crossing](MathTests.cpp#L985) the length can be 2 × 10⁻²⁰⁰. A `double` can hold that number, but its square rounds to zero. The code instead scales `u × v` to length one and takes the dot product of the two vectors. This gives the length without squaring it.

The function also returns `false` if `t1` or `t2` would be too large for a `double`.

</details>

<details>
<summary>Should I use intersect() or lineIntersectLine()?</summary>

`intersect()` takes two starting points and two directions. It rejects a direction of length at most ε, then asks `closestPointParameters()` for the two positions on the infinite lines. A return value of `true` still allows the gap in the first picture.

Use `lineIntersectLine()` for two **finite segments**. Pass their four endpoints and the plane normal. Sections 11 and 12 show how the code checks the crossing and its distance in 3D.

</details>

## 11. What if the segments look parallel?

They can still cross, and the code checks for that.

![Only the first purple segment changes sides, crossing at x equal to 50.](pictures/shallow.svg)

Each of the [segments spans 100 units](MathTests.cpp#L830). In the first pair, the purple segment starts a small height h below the other segment and ends h above it. It has to pass through the other segment on the way, at x = 50. This is true even for h = ε/4, where the two segments are closer than the tolerance along their whole length. In the second pair the purple segment goes from h above to 2h above. It stays on one side and never crosses.

A common shortcut is to call two segments parallel when the angle between them is below some limit. That would discard the first pair.

This code has no angle limit. When it needs a second way to find a crossing, `lineIntersectLine()` checks whether the two ends of one segment lie on opposite sides of the other segment. It uses zero tolerance for this, so a real change of side counts however shallow the crossing is. The check still works when the segments are so close to parallel that `t1` and `t2` from section 10 can no longer be trusted.

**Rounding can also invent a crossing.** In the [rounded-directions test](MathTests.cpp#L950), the directions B − A and D − C lose small differences. The calculated parameters are both 0.5, suggesting a crossing halfway along each segment.

![The rounded directions suggest a crossing. The original endpoints C and D stay on one side of AB.](pictures/rounded-directions.svg)

Before accepting that answer, `crossesLine()` checks the original endpoints, once for each segment against the other line. C and D are on the same side of AB here. Reaching AB would require extending CD by more than ε, so the apparent crossing is rejected.

## 12. Is a crossing in the drawing enough?

No. Two segments can cross when seen from above and still pass each other without touching.

![Two apparent crossings have gaps of half an epsilon and one and a half epsilon. Only the first qualifies.](pictures/projected-gap.svg)

From above, the [two pairs](MathTests.cpp#L893) look identical. In space, the first pair is 0.5ε apart at the crossing and the second pair is 1.5ε apart. Only the first pair is within the tolerance, so only the first pair intersects.

Besides the crossing in the flat view, `lineIntersectLine()` therefore checks two more things:

- The crossing lies on both segments, give or take ε, and not farther out on their extensions.
- The gap between the segments in space is at most ε.

When the crossing was found with the side check from section 11, `crossingWithinTolerance()` measures the gap along the normal. The formula for the gap is a fraction, and at a shallow angle its denominator becomes tiny. Dividing by a tiny number magnifies rounding errors. The function avoids the division. It multiplies ε by the denominator and compares the product with the numerator.

Two cases are easy to miss. In `lineIntersectLine()`, a segment of length **at most ε** is too short to count, even if it runs straight across the other one. And [collinear overlap](MathTests.cpp#L869) gives `false`. The routine tests for a crossing, so a shared interval does not count.

![A nonparallel segment ending on the other segment counts. Two segments sharing a stretch of the same line do not.](pictures/collinear.svg)

## 13. Why does separated() allow 2ε?

Because each of the two segments brings its own ε.

`separated()` is a quick test that runs before the full intersection test. It looks at one coordinate axis at a time. Think of the shadow that each segment casts on a ruler along that axis. Each shadow is an interval. If the two intervals are far apart, the segments cannot touch.

How far is far enough? Each interval may stretch by ε toward the other. Together they can close a gap of 2ε.

![With a gap of three epsilon a space remains after padding. At two epsilon the padded intervals just touch.](pictures/axis-gap.svg)

- A gap **greater than 2ε on any one axis** rules out a crossing. `separated()` returns `true` and the work stops there.
- A gap of 2ε or less returns `false`. This does not mean the segments touch. It only means the quick test cannot rule it out, so the full test continues.

---

<a name="run-the-math-tests"></a>
<details>
<summary>Run the math tests</summary>

The expansion calculations rely on standard floating-point behavior.

- Use finite coordinates, with no infinity or NaN.
- Keep the default rounding mode, round-to-nearest.
- Do not compile with fast-math options such as `/fp:fast` or `-ffast-math`. They let the compiler rearrange the arithmetic, which breaks the recovery of rounding errors.

Two limits remain. Extreme differences in scale can still cause underflow. And the calculations cannot recover detail that was already lost when the input coordinates were stored.

From the repository root with a C++17 compiler, run one of the following.

**Visual Studio Developer PowerShell**

```powershell
cl /std:c++17 /EHsc /O2 /fp:precise math/MathTests.cpp
.\MathTests.exe
```

**Linux or macOS**

```sh
c++ -std=c++17 -O2 math/MathTests.cpp -o MathTests
./MathTests
```

</details>
