# Triangulate 3D polygon tests

[TriangulatePolygonTests.cpp](TriangulatePolygonTests.cpp) checks [TriangulatePolygon.h](../TriangulatePolygon.h)
for triangle count, winding, signed area and preservation of the original vertices and edges.

## Test files

| File | Contents |
| --- | --- |
| [falcon.obj](falcon.obj) | The outline has 87 distinct vertices. The final vertex repeats the first, giving 85 triangles. |
| [hole.obj](hole.obj) | Three circular holes with 24 vertices each. The falcon with these holes produces 163 triangles. |

The tests build the other contours in memory or load the plate from the optional Unify3DPolygon repository.
The [historical code comparison](TriangulatePolygon-diff.html) opens locally in a browser.

## Run the tests

Start in the [repository root](../README.md) with a C++20 compiler.

**Windows · Visual Studio Developer PowerShell**

```powershell
Set-Location test
cl /std:c++20 /EHsc /O2 TriangulatePolygonTests.cpp
.\TriangulatePolygonTests.exe
```

**Linux or macOS**

```sh
cd test
c++ -std=c++20 -O2 TriangulatePolygonTests.cpp -o TriangulatePolygonTests
./TriangulatePolygonTests
```

Add `--stress` when running the executable to check 10,000 additional polygons at five scales.

To run the integration tests, place [Unify3DPolygon](https://github.com/StefanJohnsen/Unify3DPolygon) beside
this repository. From `test/`, add `/I../..` to the MSVC command or `-I../..` to the Linux or macOS command.
