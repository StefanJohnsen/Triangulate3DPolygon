// Build from math with cl /std:c++17 /EHsc /O2 /fp:precise MathTests.cpp

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../TriangulatePolygon.h"

namespace math = triangulate;

using math::Point;
using math::TurnDirection;
using math::Vector;
using std::runtime_error;
using std::size_t;
using std::string;
using std::to_string;
using std::vector;
using Polygon = vector<Point>;

static void checkTriangleArea(Polygon triangle, Point expected)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        const auto area = expected * -1.0;
        const auto normal = math::zero(area, 0.0) ? Point{0, 0, 1} : math::normalize(area);

        for (size_t i = 0; i < triangle.size(); ++i)
        {
            const auto cross = math::triangleAreaVector(triangle[0], triangle[1], triangle[2]);

            if (!math::equal(cross, expected, 0.0))
                throw runtime_error("Incorrect cross product at start vertex " + to_string(i));

            if (!math::equal(math::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Incorrect triangle winding at start vertex " + to_string(i));

            triangle.push_back(triangle.front());

            if (!math::equal(math::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Closing the triangle changed its area vector");

            if (!math::equal(math::normalPolygon(triangle), normal, 1e-12))
                throw runtime_error("Incorrect triangle normal at start vertex " + to_string(i));

            triangle.pop_back();
            std::rotate(triangle.begin(), triangle.begin() + 1, triangle.end());
        }

        std::reverse(triangle.begin(), triangle.end());
        expected = area;
    }
}

static void checkPolygonArea(Polygon polygon, Point expected)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        const auto normal = math::normalize(expected);

        for (size_t i = 0; i < polygon.size(); ++i)
        {
            if (!math::equal(math::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Incorrect polygon area vector at start vertex " + to_string(i));

            if (!math::clockwiseOriented(polygon, normal))
                throw runtime_error("Incorrect polygon winding at start vertex " + to_string(i));

            polygon.push_back(polygon.front());

            if (!math::equal(math::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Closing the polygon changed its area vector");

            if (!math::equal(math::normalPolygon(polygon), normal, 1e-12))
                throw runtime_error("Incorrect polygon normal at start vertex " + to_string(i));

            polygon.pop_back();
            std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
        }

        std::reverse(polygon.begin(), polygon.end());
        expected = expected * -1.0;
    }
}

static void checkIntersection(Point a, Point b, Point c, Point d, const Point& normal, bool expected)
{
    for (int order = 0; order < 2; ++order)
    {
        for (const auto& n : {normal, normal * -1.0})
        {
            if (math::lineIntersectLine(a, b, c, d, n) != expected ||
                math::lineIntersectLine(b, a, c, d, n) != expected ||
                math::lineIntersectLine(a, b, d, c, n) != expected ||
                math::lineIntersectLine(b, a, d, c, n) != expected)
            {
                throw runtime_error(expected ? "Missed a segment intersection" : "Unexpected segment intersection");
            }
        }

        std::swap(a, c);
        std::swap(b, d);
    }
}

int main()
{
    size_t passed = 0;
    size_t failed = 0;

    const auto test = [&](const string& name, auto run)
    {
        try
        {
            run();
            ++passed;
            std::cout << "PASS  " << name << '\n';
        }
        catch (const std::exception& error)
        {
            ++failed;
            std::cerr << "FAIL  " << name << "  " << error.what() << '\n';
        }
    };

    // Examples in the illustrated guide.
    test("A unit step along a sloping edge", []
    {
        const Point a{}, c{0, 3, 4};
        const auto v = c - a;
        const auto step = math::normalize(v);

        if (math::distance(a, c) != 5.0 || math::distance2(a, c) != 25.0 || !math::unit(math::magnitude(step)))
            throw runtime_error("Incorrect length along the edge");

        if (!math::equal(step, Point{0, 0.6, 0.8}) || !math::equal(a + step * 5.0, c))
            throw runtime_error("Five unit steps should reach C");
    });

    test("Tilting one side toward the other changes the dot product", []
    {
        const Point u{4, 0, 0}, v{0, 3, 4}, w{2, 3, 4};

        if (math::dot(u, v) != 0.0 || math::dot(u, w) != 8.0)
            throw runtime_error("Expected projections of zero and two along the first side");
    });

    test("A tilted right triangle has area 10", []
    {
        const Point a{}, b{4, 0, 0}, c{0, 3, 4};
        const auto u = b - a;
        const auto v = c - a;

        if (math::magnitude(u) != 4 || math::magnitude(v) != 5 || math::dot(u, v) != 0)
            throw runtime_error("Expected perpendicular sides of length 4 and 5");

        const auto area = math::cross(u, v);

        if (math::magnitude(area) / 2 != 10 || !math::equal(math::normalize(area), Point{0, -0.8, 0.6}))
            throw runtime_error("Incorrect area or unit normal");

        checkTriangleArea({a, b, c}, {0, -16, 12});
    });

    test("Reversing an edge swaps left and right", []
    {
        const Point a{}, b{4, 0, 0}, normal{0, -0.8, 0.6};
        const Point q{1, 1.2, 1.6}, r{3, -1.2, -1.6}, s{5, 0, 0};

        if (math::turnOnLine(a, b, normal, q) != TurnDirection::Left ||
            math::turnOnLine(a, b, normal, r) != TurnDirection::Right ||
            math::turnOnLine(b, a, normal, q) != TurnDirection::Right ||
            math::turnOnLine(b, a, normal, r) != TurnDirection::Left)
        {
            throw runtime_error("Incorrect side of the directed edge");
        }

        if (math::turnOnLine(a, b, normal, s) != TurnDirection::NoTurn || math::pointOnLine(s, a, b))
            throw runtime_error("The line extends beyond the segment");
    });

    test("Collinearity alone does not put a point on the segment", []
    {
        const Point a{}, b{4, 0, 0}, normal{0, -0.8, 0.6};

        for (const Point& p : {Point{2, 0, 0}, Point{5, 0, 0}})
        {
            if (math::turnOnLine(a, b, normal, p) != TurnDirection::NoTurn ||
                math::pointOnLine(p, a, b) != (p.x == 2))
            {
                throw runtime_error("Incorrect classification along the line");
            }
        }
    });

    test("Swapping the sector boundaries selects the other sweep", []
    {
        const Point a{}, u{3, 0, 0}, v{0, 3, 0}, normal{0, 0, 1};
        const Point p{1, 1, 0};

        if (!math::pointInSector(a, u, v, p, normal) || math::pointInSector(a, v, u, p, normal))
            throw runtime_error("Expected P in the quarter turn only");
    });

    test("A square balances at its center", []
    {
        const Polygon square{{0, 0, 0}, {0, 4, 0}, {4, 4, 0}, {4, 0, 0}};
        const Point normal{0, 0, 1};

        if (!math::equal(math::centroidPolygon(square, normal), Point{2, 2, 0}))
            throw runtime_error("Incorrect center of the full plate");
    });

    test("The centroid of an L lies in the cutout", []
    {
        Polygon plate{{0, 0, 0}, {0, 4, 0}, {1, 4, 0}, {1, 1, 0}, {4, 1, 0}, {4, 0, 0}};
        const Point center{19.0 / 14, 19.0 / 14, 0};

        for (int winding = 0; winding < 2; ++winding)
        {
            const Point normal{0, 0, winding == 0 ? 1.0 : -1.0};

            if (!math::equal(math::normalPolygon(plate), normal) ||
                !math::equal(math::polygonAreaVector(plate), normal * 14.0))
            {
                throw runtime_error("Reversing the plate must reverse its area vector");
            }

            if (!math::equal(math::centroidPolygon(plate, normal), center))
                throw runtime_error("Reversing the plate moved its centroid");

            std::reverse(plate.begin(), plate.end());
        }
    });

    test("A crossing seen from above can hide a gap", []
    {
        const Point a{}, b{4, 0, 0}, normal{0, 0, 1};
        const Vector u{4, 0, 0}, v{0, 4, 0};

        for (const double gap : {0.0, 1.0})
        {
            const Point c{2, -2, gap}, d{2, 2, gap};
            const auto offset = Vector(c) - Vector(a);
            double t1 = 0.0, t2 = 0.0;

            if (!math::closestPointParameters(offset, u, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
                throw runtime_error("Expected both closest points at the midpoints");

            checkIntersection(a, b, c, d, normal, gap == 0.0);
        }
    });

    test("A segment to a hidden corner crosses the plate", []
    {
        const Polygon plate{{0, 0, 0}, {0, 4, 0}, {1, 4, 0}, {1, 1, 0}, {4, 1, 0}, {4, 0, 0}};
        const Point p{3, 2, 0}, normal{0, 0, 1};

        if (!math::lineIntersectPolygon(plate, plate[0], p, normal, true) ||
            math::lineIntersectPolygon(plate, plate[4], p, normal, true))
        {
            throw runtime_error("Incorrect visibility across the cutout");
        }

        if (math::getClosestVertex(plate, p, normal) != 4)
            throw runtime_error("Expected the visible corner at (4, 1, 0)");
    });

    // Lengths and directions
    test("Length and distance when the squared length is out of range", []
    {
        for (const double scale : {1e-200, 1e-160, 1e200})
        {
            const Point p{3 * scale, 0, -4 * scale};
            const Point q{0, 0, -4 * scale};

            if (!math::equal(math::magnitude(p) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the length of a scaled 3-4-5 triangle");

            if (!math::equal(math::distance(Point{p.x, 0, 0}, q) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the distance between scaled points");

            if (!math::equal(math::normalize(p), Point{0.6, 0, -0.8}, 1e-15))
                throw runtime_error("Scaling a vector changed its direction");
        }
    });

    test("Distance beyond the range of the input coordinates", []
    {
        struct Position32
        {
            float x, y, z;
        };

        constexpr float largest = (std::numeric_limits<float>::max)();
        const Position32 a{-largest, 0, 0}, b{largest, 0, 0};

        if (math::distance(a, b) != 2.0 * largest)
            throw runtime_error("The coordinate difference must be computed in double");
    });

    test("Normalize a vector whose length exceeds double range", []
    {
        constexpr double largest = (std::numeric_limits<double>::max)();
        const Vector v{largest, -largest, 0};
        const double component = std::sqrt(0.5);

        if (math::magnitude(largest, 0, 0) != largest || !std::isinf(math::magnitude(v)))
            throw runtime_error("Incorrect length near the largest double");

        if (!math::equal(math::normalize(v), Vector{component, -component, 0}, 1e-15))
            throw runtime_error("Expected a unit vector even when the length overflows");
    });

    test("Normalize the smallest nonzero components", []
    {
        constexpr double smallest = std::numeric_limits<double>::denorm_min();
        const Point v{0, smallest, -smallest};
        const double component = std::sqrt(0.5);

        if (math::magnitude(v) != smallest || math::distance(v, Point{}) != smallest)
            throw runtime_error("Expected the length to round to the smallest positive double");

        if (!math::equal(math::normalize(v), Point{0, component, -component}, 1e-15))
            throw runtime_error("Lost the direction of a subnormal vector");

        if (!math::zero(math::normalize(Point{}), 0.0))
            throw runtime_error("The zero vector must remain zero");
    });

    // Area, winding and normals
    test("Polygon normal with a finite area but an overflowing squared area", []
    {
        constexpr double side = 1e100;
        const Polygon square{{0, 0, 0}, {side, 0, 0}, {side, side, 0}, {0, side, 0}};

        if (!math::equal(math::normalPolygon(square), Point{0, 0, -1}, 1e-15))
            throw runtime_error("Lost the normal of a large square");
    });

    test("Small inclined face far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        constexpr double step = 0.0001;
        constexpr double b = a + step;
        constexpr double c = a + 2 * step;
        constexpr double d = a + 0.5 * step;

        Polygon face{{a, a, a}, {b, b, a}, {c, c, b}, {d, d, b}};

        // The YZ projection is a trapezoid. Use the actual widths after rounding at this offset.
        const double width = b - a;
        const double twiceArea = (width + (c - d)) * width;

        for (int winding = 0; winding < 2; ++winding)
        {
            const double sign = winding == 0 ? 1.0 : -1.0;
            const double area = sign * twiceArea;
            const double component = sign * std::sqrt(0.5);

            for (size_t i = 0; i < face.size(); ++i)
            {
                if (!math::equal(math::polygonAreaVector(face), Point{-area, area, 0}, twiceArea * 1e-12))
                    throw runtime_error("Incorrect area vector at start vertex " + to_string(i));

                if (!math::equal(math::normalPolygon(face), Point{-component, component, 0}, 1e-12))
                    throw runtime_error("Incorrect normal at start vertex " + to_string(i));

                std::rotate(face.begin(), face.begin() + 1, face.end());
            }

            std::reverse(face.begin(), face.end());
        }
    });

    test("A midpoint on a long edge preserves the area of a thin triangle", []
    {
        // At the larger scale even individual Newell products exceed the range of double.
        for (const double step : {1024.0, std::ldexp(1.0, 490)})
        {
            const double x = 100'000'000.0 * step;
            const Point b{x, x + step, 0}, c{x + step, x + 2 * step, 0};
            const Point midpoint{b.x / 2, b.y / 2, 0};

            checkPolygonArea({Point{}, midpoint, b, c}, {0, 0, step * step});
        }
    });

    test("Subdividing a thin polygon far from the origin preserves its area", []
    {
        constexpr double origin = 0x1p58;
        constexpr double x = 100'000'000.0 * 1024.0;
        const Point a{origin, -origin, 0}, b{origin + x, -origin + x + 1024, 0};
        const Point c{b.x + 1024, b.y + 1024, 0};
        const Point p{(a.x + b.x) / 2, (a.y + b.y) / 2, 0};
        const Point q{(a.x + c.x) / 2, (a.y + c.y) / 2, 0};

        checkPolygonArea({a, p, b, c, q}, {0, 0, 1024.0 * 1024.0});
    });

    test("A small projected area survives beside two large components", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Point b{x, x + step, 0}, c{x + step, x + 2 * step, x};
        const Point midpoint{b.x / 2, b.y / 2, 0};

        checkPolygonArea({Point{}, midpoint, b, c}, {-x * (x + step), x * x, step * step});
    });

    test("A thin parallelogram keeps its winding in a tilted plane", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 268'435'456.0 * step;
        constexpr double area = 2 * step * step;

        // In z = x + y the XY determinant is -step squared, independent of x.
        const Point u{x, x + step, 2 * x + step}, v{step, step, 2 * step};
        const Point corner{x + step, x + 2 * step, 2 * x + 3 * step};

        checkPolygonArea({Point{}, u, corner, v}, {-area, -area, area});
    });

    test("A concave polygon keeps its normal at every start vertex", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Point b{4 * x, 4 * (x + step), 0}, c{x + step, x + 2 * step, 0}, d{4 * step, 4 * step, 0};

        checkPolygonArea({Point{}, b, c, d}, {0, 0, 8 * step * step});
    });

    test("A finite polygon area survives an overflowing coordinate difference", []
    {
        const double x = std::ldexp(1.0, 1023);
        const double y = std::ldexp(1.0, -1023);

        checkPolygonArea({{x, 0, 0}, {0, y, 0}, {-x, 0, 0}, {0, -y, 0}}, {0, 0, -4});
    });

    test("Thin triangle with nearly equal products", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Polygon triangle{{0, 0, 0}, {x, x + step, 0}, {x + step, x + 2 * step, 0}};

        checkTriangleArea(triangle, {0, 0, -step * step});
    });

    test("Cancellation in all three components of the triangle area", []
    {
        constexpr double n = 134'217'728.0;
        checkTriangleArea({{0, 0, 0}, {n, n + 1, n + 2}, {n + 1, n + 2, n + 3}}, {-1, 2, -1});
    });

    test("Triangle area lost when subtracting the first vertex", []
    {
        constexpr double x = 1e16;
        checkTriangleArea({{1, 0, 0}, {x, x, 0}, {2, 1, 0}}, {0, 0, -1});
    });

    test("Collinear triangles keep the default normal in both windings", []
    {
        checkTriangleArea({{0, 0, 0}, {1'000'000, 3'000'000, 0}, {0.03, 0.09, 0}}, {});

        constexpr double t = 128.00000000000045;
        checkTriangleArea({{0, 0, 0}, {t, t, 3 * t}, {2048, 2048, 6144}}, {});
    });

    test("Triangle area when its squared magnitude is out of range", []
    {
        for (const int exponent : {-400, 400})
        {
            const double side = std::ldexp(1.0, exponent);
            const auto area = math::triangleAreaVector(Point{}, Point{side, 0, 0}, Point{0, side, 0});

            if (!math::equal(area, Point{0, 0, side * side}, 0.0))
                throw runtime_error("Incorrect scaled cross product");
        }
    });

    test("Thin triangle with very different coordinate scales", []
    {
        const double x = std::ldexp(1.0, 700);
        const double y = std::ldexp(1.0, -700);
        checkTriangleArea({{0, 0, 0}, {x, 0, 0}, {x / 2, y, 0}}, {0, 0, 1});
    });

    test("Collinear points far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        const Polygon line{{a, a, 0}, {a + 1, a + 1, 0}, {a + 0.125, a + 0.125, 0},
                           {a + 0.00001, a + 0.00001, 0}};

        if (!math::equal(math::normalPolygon(line), Point{0, 0, 1}))
            throw runtime_error("Expected the default normal for collinear points");
    });

    // Centroids and visible vertices
    test("Centroid tolerance is independent of normal length", []
    {
        constexpr double e = math::epsilon;
        const Polygon face{{0, 0, 1}, {4 * e, 0, 1}, {0, 2 * e, 1}};
        const Polygon thin{{0, 0, 1}, {4 * e, 0, 1}, {0, e / 8, 1}};
        const Point expected{4 * e / 3, 2 * e / 3, 1};

        for (const double z : {1.0, -1e-200, 1e200})
        {
            const Point normal{0, 0, z};

            if (!math::equal(math::centroidPolygon(face, normal), expected, e * 0.01))
                throw runtime_error("Scaling the normal erased a valid centroid");

            if (!math::zero(math::centroidPolygon(thin, normal), 0.0))
                throw runtime_error("Scaling the normal changed the area threshold");
        }
    });

    test("Concave centroid at large coordinates", []
    {
        // Scaling the L by 14 puts its centroid exactly at (19, 19, 0) before translation.
        Polygon shape = {{0, 56, 0}, {14, 56, 0}, {14, 14, 0}, {56, 14, 0}, {56, 0, 0}, {0, 0, 0}};

        const Point offset{1000000, 1000000, 0};

        for (auto& p : shape)
            p += offset;

        const Point expected{1000019, 1000019, 0};

        const auto normal = math::normalPolygon(shape);

        for (size_t i = 0; i < shape.size(); ++i)
        {
            if (!math::equal(math::centroidPolygon(shape, normal), expected))
                throw runtime_error("Incorrect centroid at start vertex " + to_string(i));

            std::rotate(shape.begin(), shape.begin() + 1, shape.end());
        }
    });

    test("Closest vertex with nearly equal squared distances", []
    {
        const Vector normal{0, 0, 1};

        const vector<Vector> left{{0, 0, 0}, {-1, 0, 0}, {-1, -1, 0}, {0, -1, 0}};
        const vector<Vector> right{{4096, 1, 0}, {4096, 0, 0}, {4097, 0, 0}, {4097, 1, 0}};

        if (math::getClosestVertex(right, left.front(), normal) != 1)
            throw runtime_error("Expected the vertex at distance 4096");

        const auto [i, j] = math::getClosestVertex(right, left, normal);

        if (i != 1 || j != 0)
            throw runtime_error("Expected the shortest connection between the rectangles");
    });

    test("Closest vertex with float coordinates", []
    {
        struct Position32
        {
            float x, y, z;
        };

        const Position32 normal{0, 0, 1};
        const vector<Position32> left{{0, 0, 0}, {-1, 0, 0}, {-1, -1, 0}, {0, -1, 0}};
        const vector<Position32> right{{4096, 1.75f, 0}, {4096, 1.875f, 0}, {4097, 1.875f, 0}, {4097, 1.75f, 0}};

        // In float, the first squared distance rounds up past the second one.
        const auto nearest = math::getClosestVertex(right, left.front(), normal);
        const auto [i, j] = math::getClosestVertex(right, left, normal);

        if (nearest != 0 || i != 0 || j != 0)
            throw runtime_error("Rounding the best distance changed the closest vertex");
    });

    test("Empty polygons have no closest vertex pair", []
    {
        const Point normal{0, 0, 1};
        const Polygon empty;
        const Polygon triangle{{0, 0, 0}, {0, 1, 0}, {1, 0, 0}};
        const auto missing = std::pair(math::invalidIndex, math::invalidIndex);

        if (math::getClosestVertex(empty, triangle, normal) != missing ||
            math::getClosestVertex(triangle, empty, normal) != missing ||
            math::getClosestVertex(empty, empty, normal) != missing)
        {
            throw runtime_error("Expected two invalid indices for empty input");
        }
    });

    // Sides and sectors
    test("Turn at the distance limit", []
    {
        const Point normal{0, 0, 1};
        constexpr double limit = 1e-6;

        const Point inside{0.5, std::nextafter(limit, 0.0), 0};
        const Point boundary{0.5, limit, 0};
        const Point outside{0.5, std::nextafter(limit, 1.0), 0};

        for (const double length : {1.0, 3.0, 1000.0})
        {
            const Point u{length, 0, 0};

            if (math::turn(Point{}, u, normal, inside, limit) != TurnDirection::NoTurn ||
                math::turn(Point{}, u, normal, boundary, limit) != TurnDirection::NoTurn ||
                math::turn(Point{}, u, normal, outside, limit) != TurnDirection::Left)
            {
                throw runtime_error("The distance limit must include its boundary");
            }
        }
    });

    test("Unit determinant in a tilted plane", []
    {
        // The two products in each nonzero cross component differ by one at a scale of 1e16.
        const Point a{};
        const Point b{100000000, 100000001, 100000000};
        const Point q{100000001, 100000002, 100000001};

        const auto normal = math::normalize(Point{-1, 0, 1});

        if (math::turn(a, b, normal, q, 0.0) != TurnDirection::Right ||
            math::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            math::turnOnLine(a, b, normal, b, 0.0) != TurnDirection::NoTurn)
        {
            throw runtime_error("Lost the orientation of a nearly collinear triple");
        }
    });

    test("Turn recovers coordinate differences", []
    {
        // Subtracting one from 1e16 rounds back to 1e16 in double.
        const Point a{1, 0, 0}, b{1e16, 1e16, 0}, q{2, 1, 0};
        const Point normal{0, 0, 1};

        if (math::turnOnLine(a, b, normal, q, 0.0) != TurnDirection::Right ||
            math::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            math::turn(a, Point{1, 1, 0}, normal, b, 0.0) != TurnDirection::Left)
        {
            throw runtime_error("Rounding a coordinate difference erased a turn");
        }
    });

    test("Four turns at a shallow crossing", []
    {
        // The closest endpoint is about 1.399e-6 from the opposite line.
        const Point a{-11855784175.669178, -27424430214.402565, 0};
        const Point b{4921431824.330823, -2995266779.870114, 0};
        const Point c{14922487105.96276, 11567185893.611725, 0};
        const Point d{-1854728894.0372372, -12861977540.920889, 0};

        checkIntersection(a, b, c, d, {0, 0, 1}, true);

        for (const double z : {-1.0, 1.0})
        {
            const Point normal{0, 0, z};

            const auto left = z > 0.0 ? TurnDirection::Left : TurnDirection::Right;
            const auto right = z > 0.0 ? TurnDirection::Right : TurnDirection::Left;

            for (const double tolerance : {0.0, 1e-6})
            {
                if (math::turnOnLine(a, b, normal, c, tolerance) != left ||
                    math::turnOnLine(a, b, normal, d, tolerance) != right ||
                    math::turnOnLine(c, d, normal, a, tolerance) != right ||
                    math::turnOnLine(c, d, normal, b, tolerance) != left ||
                    math::turnOnLine(d, c, normal, b, tolerance) != right)
                {
                    throw runtime_error("Reversing a segment or normal changed the crossing");
                }
            }
        }
    });

    test("Turn across extreme scales", []
    {
        const Point normal{0, 0, 1};

        for (const double scale : {1e-200, 1e200})
        {
            const Point u{scale, 0, 0};
            const Point q{0, scale, 0};

            if (math::turn(Point{}, u, normal, q, 0.0) != TurnDirection::Left ||
                math::turn(Point{}, u, normal, q, scale) != TurnDirection::NoTurn ||
                math::turn(Point{}, u, normal, q, 0.5 * scale) != TurnDirection::Left)
            {
                throw runtime_error("Scaling the geometry changed the turn");
            }
        }
    });

    test("Perpendicular distance at a diagonal sector boundary", []
    {
        const Point p{}, u{1, 1, 0}, v{-1, 1, 0}, normal{0, 0, 1};
        constexpr double e = math::epsilon;

        // These points are both inside the coordinate box. Only the first is within epsilon of the ray.
        if (!math::pointInSector(p, u, v, {0.5 * e, -0.5 * e, 0}, normal) ||
            math::pointInSector(p, u, v, {0.9 * e, -0.9 * e, 0}, normal))
        {
            throw runtime_error("The vertex shortcut changed the perpendicular distance limit");
        }
    });

    test("Convex and reflex sectors with short and long edges", []
    {
        const Point p{0, 0, 0};
        const Point normal{0, 0, 1};

        constexpr double within = 0.5 * math::epsilon;
        constexpr double beyond = 2.0 * math::epsilon;

        for (const double length : {0.001, 1000.0})
        {
            const Point u{length, 0, 0};
            const Point v{0, length, 0};

            if (!math::pointInSector(p, u, v, p, normal) || !math::pointInSector(p, u, v, u, normal) ||
                !math::pointInSector(p, u, v, v, normal))
            {
                throw runtime_error("Sector excluded its vertex or boundary");
            }

            if (!math::pointInSector(p, u, v, {1, -within, 0}, normal) ||
                math::pointInSector(p, u, v, {-beyond, 1, 0}, normal))
            {
                throw runtime_error("Incorrect 90 degree sector for edge length " + to_string(length));
            }

            if (!math::pointInSector(p, v, u, {within, 1, 0}, normal) ||
                math::pointInSector(p, v, u, {1, beyond, 0}, normal))
            {
                throw runtime_error("Incorrect 270 degree sector for edge length " + to_string(length));
            }
        }
    });

    test("Nearly coincident sector boundaries in a tilted plane", []
    {
        // Each nonzero cross component is the difference of two products that round to the same double.
        constexpr double n = 134'217'728.0;
        const Point p{5, 1, 5}, q{5, 11, 5};
        const Point u{n, n + 1, n}, v{n + 1, n + 2, n + 1};
        const auto normal = math::normalize(Point{-1, 0, 1});
        const auto reversed = normal * -1.0;

        if (!math::pointInSector(p, u, v, q, normal) || math::pointInSector(p, v, u, q, normal))
            throw runtime_error("Lost the reflex sector when the cross product rounded to zero");

        if (math::pointInSector(p, u, v, q, reversed) || !math::pointInSector(p, v, u, q, reversed))
            throw runtime_error("Reversing the normal did not reverse the sector");
    });

    test("A narrow sector still uses distance tolerance at its boundaries", []
    {
        constexpr double eps = math::epsilon;
        const Point p{}, normal{0, 0, 1};
        const Point u{1, 0, 0}, v{1, -0.25 * eps, 0};
        const Point middle{16, -2 * eps, 0}, nearEdge{16, -0.5 * eps, 0};

        if (!math::pointInSector(p, u, v, {0, 1, 0}, normal))
            throw runtime_error("Distance tolerance erased the reflex sector");

        if (math::pointInSector(p, u, v, middle, normal) || !math::pointInSector(p, v, u, middle, normal))
            throw runtime_error("Misclassified a point between the two rays");

        if (!math::pointInSector(p, u, v, nearEdge, normal) ||
            !math::pointInSector(p, v, u, nearEdge, normal))
        {
            throw runtime_error("Excluded a point within tolerance of the common boundary");
        }
    });

    test("Sector direction across extreme scales", []
    {
        const Point p{}, q{0, 1, 0}, normal{0, 0, 1};

        for (const double scale : {1e-200, 1e200})
        {
            const Point u{scale, scale, 0}, v{scale, 0.5 * scale, 0};

            if (!math::pointInSector(p, u, v, q, normal) || math::pointInSector(p, v, u, q, normal))
                throw runtime_error("Scaling the boundary vectors changed the sector");
        }
    });

    // Segments and closest points
    test("Distance to a long segment is independent of the starting endpoint", []
    {
        const Point a{-1e16, -1e16, 0}, b{};
        const Point on{-1, -1, 0}, off{-1, -1, 2 * math::epsilon};

        if (!math::pointOnLine(on, a, b) || !math::pointOnLine(on, b, a))
            throw runtime_error("Lost a point just before the end of a long segment");

        if (math::pointOnLine(off, a, b) || math::pointOnLine(off, b, a))
            throw runtime_error("Accepted a point too far from a long segment");
    });

    test("Crossing near the end of a long segment", []
    {
        const Point a{-1000, 0, 0};
        const Point b{0.001, 0, 0};
        const Point p{0.00099, 0, 0};
        const Point c{p.x, -1, 0};
        const Point d{p.x, 1, 0};
        const Point normal{0, 0, 1};

        if (!math::pointOnLine(p, a, b) || !math::pointOnLine(p, b, a))
            throw runtime_error("Missed a point just inside the segment");

        if (!math::lineIntersectLine(a, b, c, d, normal) || !math::lineIntersectLine(b, a, c, d, normal))
            throw runtime_error("Missed a crossing just inside the segment");

        if (math::lineIntersectLine(a, b, {0.0011, -1, 0}, {0.0011, 1, 0}, normal))
            throw runtime_error("Accepted a crossing outside the segment");
    });

    test("Crossing between almost parallel segments", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};

        for (const double height : {10.0 * math::epsilon, 0.25 * math::epsilon})
        {
            const Point c{0, -height, 0}, d{100, height, 0};

            checkIntersection(a, b, c, d, normal, true);
            checkIntersection(a, b, {0, height, 0}, {100, 2 * height, 0}, normal, false);
        }
    });

    test("Shallow crossing in a tilted plane far from the origin", []
    {
        constexpr double x = 1'000'000.0;
        constexpr double h = 10.0 * math::epsilon;
        const Point a{x, x, x}, b{x + 100, x, x + 100};
        const Point c{x, x - h, x}, d{x + 100, x + h, x + 100};
        const auto normal = math::normalize(Point{-1, 0, 1});

        checkIntersection(a, b, c, d, normal, true);

        if (!math::lineIntersectPolygon(Polygon{c, d}, a, b, normal, false, false, true))
            throw runtime_error("Missed a crossing on an open contour");
    });

    test("Shallow crossing in a large plane with a rounded unit normal", []
    {
        // All four points lie on z = 2x - y. Rounding the unit normal can move a point by more than epsilon.
        constexpr double x = 100'000'000'000.0;
        const Point a{}, b{x, x / 2, 1.5 * x};
        const Point c{x / 5, x / 10 + 1, 0.3 * x - 1};
        const Point d{0.8 * x, 0.4 * x - 1, 1.2 * x + 1};

        checkIntersection(a, b, c, d, math::normalize(Point{-2, 1, 1}), true);
    });

    test("Endpoint contact and collinear segments", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};

        checkIntersection(a, b, a, {100, 1e-5, 0}, normal, true);
        checkIntersection(a, b, {50, 0, 0}, {100, 1e-5, 0}, normal, true);
        checkIntersection(a, b, {25, 0, 0}, {75, 0, 0}, normal, false);
        checkIntersection(a, b, {0, 1e-7, 0}, {100, 1e-7, 0}, normal, false);
        checkIntersection(a, b, a, a, normal, false);
        checkIntersection(a, b, {50, -1e-7, 0}, {50, 1e-7, 0}, normal, false);
    });

    test("Distance past a segment endpoint", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * math::epsilon;
        constexpr double outside = 1.5 * math::epsilon;

        checkIntersection(a, b, {-inside, -1, 0}, {-inside, 1, 0}, normal, true);
        checkIntersection(a, b, {-outside, -1, 0}, {-outside, 1, 0}, normal, false);
    });

    test("A projected crossing must respect the distance in 3D", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * math::epsilon;
        constexpr double outside = 1.5 * math::epsilon;

        checkIntersection(a, b, {50, -1, inside}, {50, 1, inside}, normal, true);
        checkIntersection(a, b, {50, -1, outside}, {50, 1, outside}, normal, false);
        checkIntersection(a, b, {0, -1e-5, outside}, {100, 1e-5, outside}, normal, false);

        // At the midpoint the gap is half the height of the last endpoint.
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 2 * math::epsilon}, normal, true);
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 3 * math::epsilon}, normal, false);
    });

    test("Short and nearly parallel segments", []
    {
        const Point a{0, 0, 0};
        const Point normal{0, 0, 1};

        if (!math::lineIntersectLine(a, {0.001, 0, 0}, {0.0005, -0.001, 0}, {0.0005, 0.001, 0}, normal))
            throw runtime_error("Short perpendicular segments treated as parallel");

        const Point b{1000000, 0, 0};
        const Point c{0, -2.0 * math::epsilon * b.x, 0};

        if (!math::lineIntersectLine(a, b, c, {b.x, 10.0 * math::epsilon, 0}, normal))
            throw runtime_error("Missed a shallow crossing");

        double t1 = 0.0, t2 = 0.0;

        if (math::intersect(a, b, c, b, t1, t2))
            throw runtime_error("Parallel lines have no unique closest pair");

        // The intersection of the infinite lines lies beyond both segments.
        const Point shallow{b.x, 0.5 * math::epsilon * b.x, 0};

        if (!math::intersect(a, b, c, shallow, t1, t2) ||
            !math::equal(t1, 4.0, 1e-12) || !math::equal(t2, 4.0, 1e-12))
        {
            throw runtime_error("Lost the crossing of two nonparallel lines");
        }
    });

    test("Closest points across the polygon plane", []
    {
        const Point a{0, 0, 0}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * math::epsilon;
        constexpr double outside = 1.5 * math::epsilon;

        checkIntersection(a, b, {50, 0, -1}, {50, 0, 1}, normal, true);
        checkIntersection(a, b, {50, inside, -1}, {50, inside, 1}, normal, true);
        checkIntersection(a, b, {50, outside, -1}, {50, outside, 1}, normal, false);
    });

    test("Rounded directions must not create a crossing", []
    {
        for (const double k : {0x1p-19, 0x1p-23})
        {
            const double x = std::ldexp(k, 54), y = 0.75 * x;
            const Point a{-k, k, 0}, b{x, y, 0};
            const Point c{0, 3 * k, 0}, d{x - 2 * k, y, 0};

            checkIntersection(a, b, c, d, {0, 0, 1}, false);
            checkIntersection(a, b, {0, 0, 0}, d, {0, 0, 1}, true);
        }
    });

    test("Closest points at extreme scales", []
    {
        double t1 = 0.0, t2 = 0.0;

        for (const double scale : {1e-200, 1e200})
        {
            const math::Vector u{scale, 0, 0}, v{0, scale, 0};
            const math::Vector offset{0.5 * scale, -0.5 * scale, 0};

            if (!math::closestPointParameters(offset, u, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
                throw runtime_error("The closest points should be at the midpoints");

            if (math::closestPointParameters(offset, u, u, t1, t2))
                throw runtime_error("Parallel lines have no unique closest pair");
        }

        checkIntersection({}, {1e200, 0, 0}, {5e199, -5e199, 0}, {5e199, 5e199, 0}, {0, 0, 1}, true);

        if (math::closestPointParameters({1e200, 0, 0}, {1e-200, 0, 0}, {0, 1, 0}, t1, t2))
            throw runtime_error("Accepted a parameter outside the range of double");
    });

    test("Closest points at a tiny nonzero angle", []
    {
        const Point a{}, u{1, 0, 0};
        const Point b{0, -1e-200, 0}, v{1, 2e-200, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!math::intersect(a, u, b, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
            throw runtime_error("Squaring the cross product erased the intersection");
    });

    test("Parallelism with nearly equal products", []
    {
        constexpr double n = 134'217'728.0;
        const Point u{n, n + 1, 0}, v{n + 1, n + 2, 0};
        const Point offset{-1, -1, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!math::intersect(Point{}, u, offset, v, t1, t2) || t1 != 1.0 || t2 != 1.0)
            throw runtime_error("The directions have a nonzero determinant");
    });

    // Point and vector operators
    test("Operators add, subtract and scale every coordinate", []
    {
        struct Position32
        {
            float x, y, z;
        };

        const Point a{1, 2, 3}, b{4, 6, 8};

        Vector sum = a;
        sum += b;

        Vector difference = b;
        difference -= a;

        if (!math::equal(sum, Point{5, 8, 11}, 0.0) || !math::equal(a + b, sum, 0.0))
            throw runtime_error("Incorrect sum");

        if (!math::equal(difference, Vector{3, 4, 5}, 0.0) || !math::equal(b - a, difference, 0.0))
            throw runtime_error("Incorrect difference");

        if (!math::equal(a * 2.0, Point{2, 4, 6}, 0.0) || !math::equal(b / 2.0, Point{2, 3, 4}, 0.0))
            throw runtime_error("Incorrect scaled point");

        // Another point type is converted first.
        if (!math::equal(Vector(Position32{4096, 1, 0}) - a, Vector{4095, -1, -3}, 0.0))
            throw runtime_error("Incorrect difference for custom coordinates");

        for (const double zero : {0.0, -0.0})
        {
            try
            {
                static_cast<void>(a / zero);
            }
            catch (const runtime_error&)
            {
                continue;
            }

            throw runtime_error("Expected division by zero to throw");
        }
    });

    std::cout << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
