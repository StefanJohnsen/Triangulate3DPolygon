![A tilted concave polygon before and after triangulation. Red arrows show the normal to the plane.](pictures/banner.jpg)

# Triangulate 3D polygon

[TriangulatePolygon.h](TriangulatePolygon.h) is a single C++ header for splitting a planar 3D polygon into triangles. Each triangle uses three of the original vertices and follows the winding of the polygon.

### Compatibility and Dependencies
- C++17 or later
- Standard Template Library (STL)

### Supported polygons
- The polygon can be convex or concave. Its edges must not cross.
- The vertices must lie in one plane. The plane can have any orientation in 3D.
- List the vertices clockwise or counterclockwise. Repeating the first vertex at the end is optional.
- For a [polygon with holes](#a-falcon-with-three-holes), connect the holes to the outline with [Unify3DPolygon](https://github.com/StefanJohnsen/Unify3DPolygon) first.

### OS Support
- Windows
- Linux
- macOS

### Usage

Copy `TriangulatePolygon.h` to your project and include it. The eight vertices below form a U-shaped polygon in the plane `z = y`.

```cpp
#include <iostream>
#include <vector>

#include "TriangulatePolygon.h"

using triangulate::Point;

int main()
{
    const std::vector<Point> polygon{
        {0, 0, 0}, {8, 0, 0}, {8, 6, 6}, {6, 6, 6},
        {6, 2, 2}, {2, 2, 2}, {2, 6, 6}, {0, 6, 6}
    };

    const auto triangles = triangulate::triangulate(polygon);

    std::cout << triangles.size() << " triangles\n";
    return 0;
}
```

```text
6 triangles
```

`triangulate::triangulate` leaves the input unchanged. In this example it returns a `std::vector<triangulate::Triangle<Point>>`. Each triangle stores its three points in `p0`, `p1` and `p2`.

To use your own point type, replace `using triangulate::Point;` in the example with the definition below. The type needs public `x`, `y` and `z` members of type `float` or `double` and must support initialization from three coordinates.

```cpp
struct Point
{
    double x, y, z;
};
```

### How it works

The routine removes consecutive duplicates and a repeated closing point. It compares each coordinate with a tolerance of `1e-6` by default. To change the tolerance, define `TRIANGULATE_EPSILON` before including the header.

A simple polygon with `n` remaining vertices gives `n - 2` triangles. If fewer than three vertices remain or the routine cannot complete the triangulation, it returns an empty vector.

- **Convex polygons** use a triangle fan starting at the first vertex. If a fan triangle has zero area, the routine switches to ear clipping.
- **Concave polygons** use ear clipping. An ear is a triangle formed by a convex corner and its two neighbours. No other vertex may lie inside the triangle or on its edges. At each step the routine cuts off the valid ear with the largest area.

## Practical example (triangulate a falcon)

The face in [falcon.obj](test/falcon.obj) lists 88 points. The last point repeats the first, leaving **87 vertices** and **85 triangles**.

![The falcon outline and its 85 triangles, followed by three successive ear cuts along the top of the head.](pictures/falcon.png)
*The three close-ups show triangles 7, 8 and 9 in the order the routine returns them. Each orange triangle shares one edge with the remaining polygon.*

Both falcon examples use [WavefrontOBJ](https://github.com/StefanJohnsen/WavefrontOBJ) to read the OBJ files. Add `WavefrontOBJ.h` to your include path and run the examples from the repository root.

```cpp
#include <iostream>
#include <vector>

#include "WavefrontOBJ.h"
#include "TriangulatePolygon.h"

using Polygon = std::vector<triangulate::Point>;

int main()
{
    std::vector<Polygon> polygons;
    if (obj::loadPolygons("test/falcon.obj", polygons) != 1)
        return 1;

    const auto& falcon = polygons.front();
    const auto triangles = triangulate::triangulate(falcon);

    std::cout << falcon.size() << " points in the OBJ face\n";
    std::cout << triangles.size() << " triangles\n";
    return 0;
}
```

```text
88 points in the OBJ face
85 triangles
```

## A falcon with three holes

[hole.obj](test/hole.obj) adds three circular holes to the same outline. Each hole has 24 vertices. Use `UnifyPolygon.h` from [Unify3DPolygon](https://github.com/StefanJohnsen/Unify3DPolygon) to join the four contours into one polygon, then pass it directly to `triangulate::triangulate`.

```cpp
#include <iostream>
#include <vector>

#include "WavefrontOBJ.h"
#include "UnifyPolygon.h"
#include "TriangulatePolygon.h"

using Polygon = std::vector<triangulate::Point>;

int main()
{
    std::vector<Polygon> exterior;
    std::vector<Polygon> holes;

    if (obj::loadPolygons("test/falcon.obj", exterior) != 1)
        return 1;

    if (obj::loadPolygons("test/hole.obj", holes) != 3)
        return 1;

    const auto polygon = unify::unify(exterior.front(), holes);
    const auto triangles = triangulate::triangulate(polygon);

    std::cout << polygon.size() << " points in the unified polygon\n";
    std::cout << triangles.size() << " triangles\n";
    return 0;
}
```

```text
165 points in the unified polygon
163 triangles
```

The outline and the holes have `87 + 3 × 24 = 159` distinct vertices. The path crosses each bridge twice, adding six entries to the polygon. That gives `165 - 2 = 163` triangles.

![The falcon with three orange bridges, the resulting 163 triangles and an enlarged view of the three open holes.](pictures/falcon-holes.png)
*Each orange bridge becomes a shared edge between two triangles. The colours distinguish neighbouring triangles.*

## Tests

The largest contour below has **3,072 vertices**. Select an image to see the full triangulation and the details checked by [TriangulatePolygonTests.cpp](test/TriangulatePolygonTests.cpp).

<p align="center">
  <a href="test/README.md#koch-snowflake"><img src="pictures/test-snowflake.png" width="31%" alt="Triangles at a tip of the Koch snowflake" title="Koch snowflake · 3,070 triangles"></a>
  <a href="test/README.md#hilbert-strip"><img src="pictures/test-hilbert.png" width="31%" alt="Right-angle turns in the Hilbert strip" title="Hilbert strip · 1,638 triangles"></a>
  <a href="test/README.md#twelve-turn-spiral"><img src="pictures/test-spiral.png" width="31%" alt="Triangles along successive turns of the spiral" title="Spiral · 2,304 triangles"></a>
  <br>
  <a href="test/README.md#gear-with-128-teeth"><img src="pictures/test-gear.png" width="31%" alt="Triangles at the rim of a 128-tooth gear" title="Gear · 254 triangles"></a>
  <a href="test/README.md#maze-with-32-walls"><img src="pictures/test-maze.png" width="31%" alt="Triangles at the turns of the inclined maze" title="Maze · 130 triangles"></a>
  <a href="test/README.md#radial-polygons"><img src="pictures/test-radial.png" width="31%" alt="A 49-vertex radial polygon split into 47 triangles" title="Radial polygons · 10,000 cases"></a>
</p>

The [default tests](test/README.md#run-the-tests) need only a C++17 compiler and the standard library. Add `--stress` to run the snowflake, Hilbert strip and spiral tests along with 10,000 radial polygons at five scales. [View results](test/README.md#results).

## Geometry and precision

[Robust calculations for 3D polygons](math/README.md) explains how the code handles rounding, thin faces and nearly parallel lines. Explore the [illustrated examples](math/Examples.md), rotate them in the [offline viewer](math/Explore.html) or [run the 58 math tests](math/README.md#run-the-math-tests).

## Orientation in 3D

Use `turn(p, u, normal, q)` for a line through `p` with direction `u`. When you have both endpoints, use `turnOnLine(a, b, normal, q)` to keep the original coordinates available if rounding affects `b - a`.

Both functions return `Left`, `Right` or `NoTurn`. With a unit normal and points in the same plane, the default tolerance is a perpendicular distance of `1e-6` in model units. Pass `0.0` as the last argument to test the sign alone.

The fast calculation uses `double` and estimates roundoff in both the determinant and the distance limit. When roundoff could change the answer, the test recomputes the 3D determinant and, if needed, the distance comparison using floating-point expansions. This C++17 adaptation uses `std::fma` to recover product errors. Use finite coordinates, round-to-nearest arithmetic and no fast-math optimizations. Extreme differences in scale can still cause underflow.

The expansion arithmetic is adapted from Jonathan Richard Shewchuk's public-domain [predicates.c](https://www.cs.cmu.edu/afs/cs/project/quake/public/code/predicates.c). See his [original implementation notes](https://www.cs.cmu.edu/~quake/robust.html) and [Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates](https://people.eecs.berkeley.edu/~jrs/papers/robustr.pdf) (1997).

## References

- [The shortest line between two lines in 3D](https://paulbourke.net/geometry/pointlineplane/) by Paul Bourke
- [Calculating a surface normal with Newell's method](https://www.khronos.org/opengl/wiki/Calculating_a_Surface_Normal) on the OpenGL Wiki
- [Fan triangulation](https://en.wikipedia.org/wiki/Fan_triangulation) on Wikipedia
- [Two ears theorem](https://en.wikipedia.org/wiki/Two_ears_theorem) on Wikipedia

## License

This software is released under the [MIT License](LICENSE).
