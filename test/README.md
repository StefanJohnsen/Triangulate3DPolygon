# Triangulate 3D polygon tests

**53 triangulation tests and 59 [math tests](../math/README.md) passed** on Windows with MSVC in C++17 mode, including the stress and integration tests. The six figures below show the triangles that [TriangulatePolygon.h](../TriangulatePolygon.h) returned for single contours without holes.

[Run the tests](#run-the-tests) · [Results](#results) · [What the tests check](#what-the-tests-check)

## Koch snowflake

Five rounds of subdivision turn an equilateral triangle into a polygon with **3,072 vertices**. All the vertices lie in the inclined plane `x + y + z = 243`. The test triangulates every stage and then reverses the final contour to check the opposite winding.

![A Koch snowflake split into 3,070 triangles, with close-ups of one tip and a notch between branches.](pictures/snowflake.svg)
*The view looks straight at the plane of the snowflake. The colours distinguish neighbouring triangles. The blue dots in the close-ups mark original vertices.*

The starting triangle has a projected area of 29,524.5 in the XY plane. Each new tip adds one ninth of the area of a tip from the previous round. The 3,070 triangles sum to **46,932** in the same projection. Reversing the contour changes the sign of that sum.

## Results

| Polygon | Vertices | Triangles | Run |
| --- | ---: | ---: | --- |
| [Koch snowflake](#koch-snowflake) | 3,072 | 3,070 | `--stress` |
| [Twelve-turn spiral](#twelve-turn-spiral) | 2,306 | 2,304 | `--stress` |
| [Hilbert strip](#hilbert-strip) | 1,640 | 1,638 | `--stress` |
| [Gear with 128 teeth](#gear-with-128-teeth) | 256 | 254 | Default |
| [Maze with 32 walls](#maze-with-32-walls) | 132 | 130 | Default |
| [Falcon](../README.md#practical-example-triangulate-a-falcon) | 87 | 85 | Default |
| [10,000 radial polygons](#radial-polygons) | 5–49 each | 3–47 each | `--stress` |

### What the tests check

[TriangulatePolygonTests.cpp](TriangulatePolygonTests.cpp) passes each contour to `triangulate::triangulate`. For a simple polygon with `n` vertices, `checkMesh` verifies that

- the result has `n - 2` triangles and every vertex comes from the input
- each triangle has nonzero area and follows the winding of the polygon
- the sum of the signed triangle areas matches the expected area in the chosen projection
- every boundary edge occurs once, and each internal edge occurs twice in opposite directions

The suite also covers repeated points, collinear vertices, long thin triangles, coordinates far from the origin and a concave vertex lying exactly on a candidate diagonal.

The [math tests](../math/MathTests.cpp) start each thin polygon at every vertex and check both windings. A concave quadrilateral must yield two triangles with the correct winding even when rounding in Newell's sum would erase the area or reverse its sign.

## Run the tests

The [math suite](../math/README.md#run-the-math-tests) is a separate executable. Run it from the repository root. The commands and counts below apply to `TriangulatePolygonTests.cpp` only.

Start in the [repository root](../README.md) with a C++17 compiler. The default run and all four stress tests need only the standard library.

**Windows · Visual Studio Developer PowerShell**

```powershell
Set-Location test
cl /std:c++17 /EHsc /O2 TriangulatePolygonTests.cpp
.\TriangulatePolygonTests.exe
.\TriangulatePolygonTests.exe --stress
```

**Linux or macOS**

```sh
cd test
c++ -std=c++17 -O2 TriangulatePolygonTests.cpp -o TriangulatePolygonTests
./TriangulatePolygonTests
./TriangulatePolygonTests --stress
```

The second run includes the default tests, the three large contours and the 10,000 radial polygons. The radial polygons count as one test.

| MSVC build | Default run | With `--stress` |
| --- | ---: | ---: |
| Standard library only | 45 passed | 49 passed |
| With Unify3DPolygon | 49 passed | 53 passed |

To include the four optional integration tests, place [Unify3DPolygon](https://github.com/StefanJohnsen/Unify3DPolygon) beside this repository. From `test/`, add `/I../..` to the MSVC command or `-I../..` to the Linux or macOS command.

## Hilbert strip

Follow the strip from the lower left corner to the lower right. It visits all 1,024 points of a 32 × 32 grid. The strip is 3/4 of a unit wide, leaving a gap of just 1/4 between adjacent runs. A diagonal across that gap would leave the polygon.

![A Hilbert strip split into 1,638 triangles, with enlarged views of parallel runs and the connection at the centre.](pictures/hilbert.svg)
*The strip turns at right angles. Its 1,023 unit steps give an area of 1,023 × 3/4 = 767.25 square units.*

## Twelve-turn spiral

Each side of the spiral has 96 straight segments per turn. The contour follows one side outwards and the other back inwards. The two ends join the sides into a single polygon with **2,306 vertices**.

![A twelve-turn spiral split into 2,304 triangles with the outer and inner ends shown in detail.](pictures/spiral.svg)
*Each turn increases the radius by one unit. The strip occupies 7/8 of that distance, leaving a radial gap of 1/8.*

## Gear with 128 teeth

The gear lies in the ZX plane. The radius alternates between 120 at a tooth tip and 90 at the next valley. The test checks the signed area in ZX, where the profile is visible. An XY projection would collapse the whole gear onto a line.

![A gear split into 254 triangles with close-ups of the tips and the long diagonals inside the rim.](pictures/gear.svg)
*The close-ups show two different parts of the same mesh. Short edges follow the teeth and long diagonals cross the interior.*

## Maze with 32 walls

The first maze is inclined and starts at (1,000,000, −1,000,000, 500,000). Its 3D clearance at each turn is 12 units. A second maze in the XY plane reduces the clearance to **1/1024** of a unit. Both have 132 vertices.

![A 32-wall maze and two views of the first turn, including the 1/1024-unit gap in the flat maze.](pictures/maze.svg)
*The right close-up magnifies the upper right corner of the first wall in the flat maze. Two blue triangles fill the narrow passage above it.*

## Radial polygons

The stress test generates 2,000 polygons at each of five scales. A fixed seed makes the sequence repeatable. The vertices have evenly spaced angles and varying radii. Every other contour runs clockwise.

![Ten radial polygons from the stress test, one in each winding direction at each of five scales.](pictures/radial.svg)
*Each column shows two different contours at the same scale. The test computes the expected area from the radii and the angle between neighbours before triangulation.*

## Test files

- [falcon.obj](falcon.obj) lists 88 points in one face. The last repeats the first, leaving 87 distinct vertices.
- [hole.obj](hole.obj) supplies the three contours for the optional [falcon integration example](../README.md#a-falcon-with-three-holes).

The tests generate the other shapes in memory or load `plate.obj` from the optional Unify3DPolygon repository. The [historical code comparison](TriangulatePolygon-diff.html) opens locally in a browser.
