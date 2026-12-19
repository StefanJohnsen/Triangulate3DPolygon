// Build from test with cl /EHsc /std:c++17 /O2 TriangulatePolygonTests.cpp
// Add /I..\.. to test contours from the sibling Unify3DPolygon repository.
// Run TriangulatePolygonTests --stress for three large polygons and 10,000 radial contours.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "../TriangulatePolygon.h"

#if __has_include(<Unify3DPolygon/UnifyPolygon.h>)
#include <Unify3DPolygon/UnifyPolygon.h>
#endif

namespace fs = std::filesystem;
using std::runtime_error;
using std::size_t;
using std::string;
using std::to_string;
using std::vector;
using triangulate::Point;
using triangulate::TurnDirection;
using triangulate::Vector;
using Polygon = vector<Point>;

static constexpr double pi = 3.14159265358979323846;

struct Position
{
    // A caller's point type may require all three coordinates.
    Position(double x, double y, double z) : x(x), y(y), z(z) {}

    double x, y, z;
};

static void require(bool condition, const char* message)
{
    if (!condition)
        throw runtime_error(message);
}

// Project onto XY, YZ or ZX. The expected signed area is in that plane.
enum class Plane
{
    XY,
    YZ,
    ZX
};

template <typename P = Position>
static void checkMesh(const vector<P>& points, size_t count, double area, Plane plane = Plane::XY)
{
    using Vertex = std::array<double, 3>;
    using Edge = std::pair<Vertex, Vertex>;

    const auto vertex = [](const P& p) -> Vertex
    {
        return {p.x, p.y, p.z};
    };

    const auto x = static_cast<size_t>(plane);
    const auto y = (x + 1) % 3;

    const auto triangles = triangulate::triangulate(points);

    if (triangles.size() != count)
        throw runtime_error("Expected " + to_string(count) + " triangles, got " + to_string(triangles.size()));

    std::set<Vertex> vertices;

    for (const auto& p : points)
        vertices.insert(vertex(p));

    std::set<Edge> edges;
    double sum = 0;

    for (const auto& t : triangles)
    {
        const auto a = vertex(t.p0);
        const auto b = vertex(t.p1);
        const auto c = vertex(t.p2);
        require(vertices.count(a) == 1 && vertices.count(b) == 1 && vertices.count(c) == 1, "New vertex");

        const double twiceArea = (b[x] - a[x]) * (c[y] - a[y]) - (c[x] - a[x]) * (b[y] - a[y]);
        require(twiceArea * area > 0, "Triangle winding or zero area");

        if (!edges.emplace(a, b).second || !edges.emplace(b, c).second || !edges.emplace(c, a).second)
            throw runtime_error("Repeated directed triangle edge");

        sum += twiceArea / 2;
    }

    if (!std::isfinite(sum) || std::abs(sum - area) > std::abs(area) * 1e-8)
        throw runtime_error("Expected area " + to_string(area) + ", got " + to_string(sum));

    // Remove the boundary, including both directions of each bridge.
    // Every remaining diagonal must join two triangles of opposite edge direction.

    for (size_t i = 0; i < points.size(); ++i)
    {
        const auto a = vertex(points[i]);
        const auto b = vertex(points[(i + 1) % points.size()]);

        if (a != b && !edges.erase({a, b}))
            throw runtime_error("Missing contour edge at vertex " + to_string(i));
    }

    for (const auto& [a, b] : edges)
        require(edges.count({b, a}) == 1, "Unpaired diagonal");
}

template <typename P>
static void checkStarts(vector<P> polygon, double area)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        for (size_t i = 0; i < polygon.size(); ++i)
        {
            try
            {
                checkMesh(polygon, polygon.size() - 2, area);
            }
            catch (const runtime_error& error)
            {
                throw runtime_error("Start " + to_string(i) + (area < 0 ? " CW, " : " CCW, ") + error.what());
            }

            std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
        }

        std::reverse(polygon.begin(), polygon.end());
        area = -area;
    }
}

// Alternating cuts leave a passage around the tip of each wall.
static Polygon maze(double gap)
{
    Polygon polygon{{0, 0, 0}};
    polygon.reserve(132);

    for (double x = 10; x < 330; x += 20)
    {
        polygon.insert(polygon.end(), {{x - 2, 0, 0}, {x - 2, 100 - gap, 0},
                                       {x + 2, 100 - gap, 0}, {x + 2, 0, 0}});
    }

    polygon.insert(polygon.end(), {{330, 0, 0}, {330, 100, 0}});

    for (double x = 320; x > 0; x -= 20)
        polygon.insert(polygon.end(), {{x + 2, 100, 0}, {x + 2, gap, 0}, {x - 2, gap, 0}, {x - 2, 100, 0}});

    polygon.emplace_back(0.0, 100.0, 0.0);
    return polygon;
}

static Polygon diamondChain(size_t count)
{
    // Each hole connects to the next at mid-height. The return path retraces every bridge.
    Polygon polygon{{0, 5, 0}};
    polygon.reserve(6 * count + 5);

    for (size_t i = 0; i < count; ++i)
    {
        const double x = 3 + 6 * static_cast<double>(i);
        polygon.insert(polygon.end(), {{x - 2, 5, 0}, {x, 9, 0}, {x + 2, 5, 0}});
    }

    for (size_t i = count; i > 0; --i)
    {
        const double x = 6 * static_cast<double>(i) - 3;
        polygon.insert(polygon.end(), {{x, 1, 0}, {x - 2, 5, 0}});

        if (i > 1)
            polygon.emplace_back(x - 4, 5.0, 0.0);
    }

    const double width = 6 * static_cast<double>(count);
    polygon.insert(polygon.end(), {{0, 5, 0}, {2, 0, 0}, {width, 0, 0}, {width, 10, 0}, {2, 10, 0}});
    return polygon;
}

// The example files use positive vertex indices and one face per contour.
static vector<Polygon> readFaces(const fs::path& file)
{
    std::ifstream input(file);

    if (!input)
        throw runtime_error("Cannot open " + file.string());

    Polygon vertices;
    vector<Polygon> faces;
    string line;

    while (std::getline(input, line))
    {
        std::istringstream stream(line);
        string tag;
        stream >> tag;

        if (tag == "v")
        {
            Point p;

            if (!(stream >> p.x >> p.y >> p.z))
                throw runtime_error("Invalid vertex in " + file.string());

            vertices.push_back(p);
        }
        else if (tag == "f")
        {
            auto& face = faces.emplace_back();
            size_t index;

            while (stream >> index)
                face.push_back(vertices.at(index - 1));

            if (!stream.eof() || face.size() < 3)
                throw runtime_error("Invalid face in " + file.string());
        }
    }

    if (input.bad() || faces.empty())
        throw runtime_error("Cannot read faces from " + file.string());

    return faces;
}

static void checkRadialContours()
{
    std::mt19937 random(4132);
    constexpr double circle = 2 * pi;

    for (const double scale : {100.0 * triangulate::epsilon, 0.001, 0.01, 1.0, 1e20})
    {
        for (size_t sample = 0; sample < 2000; ++sample)
        {
            const size_t n = 5 + random() % 45;
            const double step = circle / static_cast<double>(n);

            vector<Position> polygon;
            polygon.reserve(n);

            // Adjacent radii form a triangle of known area with the origin.
            double area = 0, previous = 0;

            for (size_t i = 0; i < n; ++i)
            {
                const double radius = scale * (150 + random() % 851) / 1000;
                const double angle = step * static_cast<double>(i);
                polygon.push_back({radius * std::cos(angle), radius * std::sin(angle), 0});

                area += previous * radius;
                previous = radius;
            }

            area += previous * polygon.front().x;
            area *= std::sin(step) / 2;

            if (sample % 2 == 1)
            {
                std::reverse(polygon.begin(), polygon.end());
                area = -area;
            }

            try
            {
                checkMesh(polygon, n - 2, area);
            }
            catch (const runtime_error& error)
            {
                const auto label = "Scale " + to_string(scale) + ", sample " + to_string(sample);
                throw runtime_error(label + ", " + error.what());
            }
        }
    }
}

static void checkKochSnowflake()
{
    // Starting at 3^5 keeps the coordinates integral through five subdivisions.
    constexpr double side = 243;
    Polygon polygon{{side, 0, 0}, {0, side, 0}, {0, 0, side}};
    double area = side * side / 2;
    double tipArea = area;

    for (int level = 0; level < 5; ++level)
    {
        Polygon next;
        next.reserve(4 * polygon.size());

        for (size_t i = 0; i < polygon.size(); ++i)
        {
            const auto& a = polygon[i];
            const auto& b = polygon[(i + 1) % polygon.size()];

            const Point d{(b.x - a.x) / 3, (b.y - a.y) / 3, (b.z - a.z) / 3};
            const Point first{a.x + d.x, a.y + d.y, a.z + d.z};

            // In the plane x + y + z = 243, (-d.z, -d.x, -d.y) turns d outwards by 60 degrees.
            next.push_back(a);
            next.push_back(first);
            next.emplace_back(first.x - d.z, first.y - d.x, first.z - d.y);
            next.emplace_back(b.x - d.x, b.y - d.y, b.z - d.z);
        }

        // Each old edge adds one triangle with a ninth of the previous tip's projected area.
        tipArea /= 9;
        area += static_cast<double>(polygon.size()) * tipArea;

        checkMesh(next, 4 * polygon.size() - 2, area);
        polygon.swap(next);
    }

    std::reverse(polygon.begin(), polygon.end());
    checkMesh(polygon, 3070, -area);
}

static void checkHilbertStrip()
{
    Polygon curve{{0, 0, 0}};

    for (double size = 1; size < 32; size *= 2)
    {
        // Turn the first and last quadrants so consecutive points stay one unit apart.
        Polygon next;
        next.reserve(4 * curve.size());

        for (const auto& p : curve)
            next.emplace_back(p.y, p.x, 0.0);

        for (const auto& p : curve)
            next.emplace_back(p.x, p.y + size, 0.0);

        for (const auto& p : curve)
            next.emplace_back(p.x + size, p.y + size, 0.0);

        for (const auto& p : curve)
            next.emplace_back(2 * size - 1 - p.y, size - 1 - p.x, 0.0);

        curve.swap(next);
    }

    // Follow the right edge out and back. Only bends and endpoints need vertices.
    constexpr double halfWidth = 0.375;
    Polygon polygon;
    polygon.reserve(2 * curve.size());

    for (int side = 0; side < 2; ++side)
    {
        for (size_t i = 0; i < curve.size(); ++i)
        {
            const auto& prev = curve[i == 0 ? i : i - 1];
            const auto& next = curve[i + 1 == curve.size() ? i : i + 1];

            const double dx = next.x - prev.x;
            const double dy = next.y - prev.y;

            if (std::abs(dx) == 2 || std::abs(dy) == 2)
                continue;

            polygon.emplace_back(curve[i].x + halfWidth * dy, curve[i].y - halfWidth * dx, 0.0);
        }

        std::reverse(curve.begin(), curve.end());
    }

    // The 1,023 unit segments meet at square corners, with no extra length at either end.
    checkMesh(polygon, 1638, 1023 * 2 * halfWidth);
}

static void checkSpiral()
{
    constexpr size_t segmentsPerTurn = 96;
    constexpr size_t turns = 12;
    constexpr size_t segments = turns * segmentsPerTurn;
    constexpr double step = 2 * pi / segmentsPerTurn;
    constexpr double width = 0.875;
    constexpr double radius = 2;

    vector<Position> polygon, inner;
    polygon.reserve(2 * (segments + 1));
    inner.reserve(segments + 1);

    for (size_t i = 0; i <= segments; ++i)
    {
        const double angle = step * static_cast<double>(i % segmentsPerTurn);
        const double r = radius + static_cast<double>(i) / segmentsPerTurn;
        const double x = std::cos(angle), y = std::sin(angle);

        polygon.emplace_back((r + width) * x, (r + width) * y, 0);
        inner.emplace_back(r * x, r * y, 0);
    }

    polygon.insert(polygon.end(), inner.rbegin(), inner.rend());

    // The two radial ends contribute no area. Subtract the inner chord areas from the outer ones.
    const double area = segments * std::sin(step) * width * (2 * radius + turns + width) / 2;
    checkMesh(polygon, 2 * segments, area);
}

static void checkTriangleArea(Polygon triangle, Point expected)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        const auto area = triangulate::multiply(expected, -1.0);
        const auto normal = triangulate::zero(area, 0.0) ? Point{0, 0, 1} : triangulate::normalize(area);

        for (size_t i = 0; i < triangle.size(); ++i)
        {
            const auto cross = triangulate::triangleAreaVector(triangle[0], triangle[1], triangle[2]);

            if (!triangulate::equal(cross, expected, 0.0))
                throw runtime_error("Incorrect cross product at start vertex " + to_string(i));

            if (!triangulate::equal(triangulate::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Incorrect triangle winding at start vertex " + to_string(i));

            triangle.push_back(triangle.front());

            if (!triangulate::equal(triangulate::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Closing the triangle changed its area vector");

            if (!triangulate::equal(triangulate::normalPolygon(triangle), normal, 1e-12))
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
        const auto normal = triangulate::normalize(expected);

        for (size_t i = 0; i < polygon.size(); ++i)
        {
            if (!triangulate::equal(triangulate::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Incorrect polygon area vector at start vertex " + to_string(i));

            if (!triangulate::clockwiseOriented(polygon, normal))
                throw runtime_error("Incorrect polygon winding at start vertex " + to_string(i));

            polygon.push_back(polygon.front());

            if (!triangulate::equal(triangulate::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Closing the polygon changed its area vector");

            if (!triangulate::equal(triangulate::normalPolygon(polygon), normal, 1e-12))
                throw runtime_error("Incorrect polygon normal at start vertex " + to_string(i));

            polygon.pop_back();
            std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
        }

        std::reverse(polygon.begin(), polygon.end());
        expected = triangulate::multiply(expected, -1.0);
    }
}

static void checkIntersection(Point a, Point b, Point c, Point d, const Point& normal, bool expected)
{
    for (int order = 0; order < 2; ++order)
    {
        for (const auto& n : {normal, triangulate::multiply(normal, -1.0)})
        {
            if (triangulate::lineIntersectLine(a, b, c, d, n) != expected ||
                triangulate::lineIntersectLine(b, a, c, d, n) != expected ||
                triangulate::lineIntersectLine(a, b, d, c, n) != expected ||
                triangulate::lineIntersectLine(b, a, d, c, n) != expected)
            {
                throw runtime_error(expected ? "Missed a segment intersection" : "Unexpected segment intersection");
            }
        }

        std::swap(a, c);
        std::swap(b, d);
    }
}

int main(int argc, char* argv[])
{
    if (argc > 1 && (argc != 2 || string(argv[1]) != "--stress"))
    {
        std::cerr << "Usage: TriangulatePolygonTests [--stress]\n";
        return 2;
    }

    int passed = 0, failed = 0;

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

    test("Euclidean distance", []
    {
        require(triangulate::distance(Point{}, Point{3, 4, 0}) == 5, "Distance");
    });

    test("Double precision at large coordinates", []
    {
        static_assert(std::is_same_v<decltype(Point::x), double>);

        constexpr double delta = 1.0 / 1024;
        const Point p{1000000, 1000000, 0};
        const Point q{1000000 + delta, 1000000, 0};

        if (triangulate::distance2(p, q) != delta * delta)
            throw runtime_error("Lost a small edge far from the origin");

        constexpr double scale = 1.0 + 1.0 / 33554432;
        const auto scaled = triangulate::multiply(Point{1, 0, 0}, scale);

        if (scaled.x != scale || triangulate::divide(scaled, scale).x != 1.0)
            throw runtime_error("Rounded a scale factor to float");
    });

    test("Length and distance when the squared length is out of range", []
    {
        for (const double scale : {1e-200, 1e-160, 1e200})
        {
            const Point p{3 * scale, 0, -4 * scale};
            const Point q{0, 0, -4 * scale};

            if (!triangulate::equal(triangulate::magnitude(p) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the length of a scaled 3-4-5 triangle");

            if (!triangulate::equal(triangulate::distance(Point{p.x, 0, 0}, q) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the distance between scaled points");

            if (!triangulate::equal(triangulate::normalize(p), Point{0.6, 0, -0.8}, 1e-15))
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

        if (triangulate::distance(a, b) != 2.0 * largest)
            throw runtime_error("The coordinate difference must be computed in double");
    });

    test("Normalize a vector whose length exceeds double range", []
    {
        constexpr double largest = (std::numeric_limits<double>::max)();
        const Vector v{largest, -largest, 0};
        const double component = std::sqrt(0.5);

        if (triangulate::magnitude(largest, 0, 0) != largest || !std::isinf(triangulate::magnitude(v)))
            throw runtime_error("Incorrect length near the largest double");

        if (!triangulate::equal(triangulate::normalize(v), Vector{component, -component, 0}, 1e-15))
            throw runtime_error("Expected a unit vector even when the length overflows");
    });

    test("Normalize the smallest nonzero components", []
    {
        constexpr double smallest = std::numeric_limits<double>::denorm_min();
        const Point v{0, smallest, -smallest};
        const double component = std::sqrt(0.5);

        if (triangulate::magnitude(v) != smallest || triangulate::distance(v, Point{}) != smallest)
            throw runtime_error("Expected the length to round to the smallest positive double");

        if (!triangulate::equal(triangulate::normalize(v), Point{0, component, -component}, 1e-15))
            throw runtime_error("Lost the direction of a subnormal vector");

        if (!triangulate::zero(triangulate::normalize(Point{}), 0.0))
            throw runtime_error("The zero vector must remain zero");
    });

    test("Polygon normal with a finite area but an overflowing squared area", []
    {
        constexpr double side = 1e100;
        const Polygon square{{0, 0, 0}, {side, 0, 0}, {side, side, 0}, {0, side, 0}};

        if (!triangulate::equal(triangulate::normalPolygon(square), Point{0, 0, -1}, 1e-15))
            throw runtime_error("Lost the normal of a large square");
    });

    test("Centroid tolerance is independent of normal length", []
    {
        constexpr double e = triangulate::epsilon;
        const Polygon face{{0, 0, 1}, {4 * e, 0, 1}, {0, 2 * e, 1}};
        const Polygon thin{{0, 0, 1}, {4 * e, 0, 1}, {0, e / 8, 1}};
        const Point expected{4 * e / 3, 2 * e / 3, 1};

        for (const double z : {1.0, -1e-200, 1e200})
        {
            const Point normal{0, 0, z};

            if (!triangulate::equal(triangulate::centroidPolygon(face, normal), expected, e * 0.01))
                throw runtime_error("Scaling the normal erased a valid centroid");

            if (!triangulate::zero(triangulate::centroidPolygon(thin, normal), 0.0))
                throw runtime_error("Scaling the normal changed the area threshold");
        }
    });

    test("Distance to a long segment is independent of the starting endpoint", []
    {
        const Point a{-1e16, -1e16, 0}, b{};
        const Point on{-1, -1, 0}, off{-1, -1, 2 * triangulate::epsilon};

        if (!triangulate::pointOnLine(on, a, b) || !triangulate::pointOnLine(on, b, a))
            throw runtime_error("Lost a point just before the end of a long segment");

        if (triangulate::pointOnLine(off, a, b) || triangulate::pointOnLine(off, b, a))
            throw runtime_error("Accepted a point too far from a long segment");
    });

    test("Perpendicular distance at a diagonal sector boundary", []
    {
        const Point p{}, u{1, 1, 0}, v{-1, 1, 0}, normal{0, 0, 1};
        constexpr double e = triangulate::epsilon;

        // These points are both inside the coordinate box. Only the first is within epsilon of the ray.
        if (!triangulate::pointInSector(p, u, v, {0.5 * e, -0.5 * e, 0}, normal) ||
            triangulate::pointInSector(p, u, v, {0.9 * e, -0.9 * e, 0}, normal))
        {
            throw runtime_error("The vertex shortcut changed the perpendicular distance limit");
        }
    });

    test("Signed area of a nearly flat triangle in a tilted plane", []
    {
        // The two products in each nonzero cross component differ by one.
        constexpr double n = 134'217'728.0;
        const Vector a{}, b{n, n + 1, n}, c{n + 1, n + 2, n + 1};
        const auto normal = triangulate::normalize(Vector{-1, 0, 1});
        const double expected = std::sqrt(0.5);

        require(triangulate::equal(triangulate::signedArea(a, b, c, normal), expected, 1e-15), "Lost signed area");
        require(triangulate::equal(triangulate::signedArea(a, c, b, normal), -expected, 1e-15), "Wrong area sign");
    });

    test("A vertex on the diagonal blocks an ear in a tilted plane", []
    {
        const auto normal = triangulate::normalize(Point{1, 1, -1});
        Polygon face{{0, 0, 0}, {4, 0, 4}, {4, 4, 8}, {2, 2, 4}};
        require(!triangulate::isEar(1, face, normal), "Ignored a vertex on the diagonal");

        // The bounds may reject distant vertices. Only the sign decides which side of the diagonal is inside.
        constexpr double step = 1.0 / 4194304;
        face.back() = {2, 2 - step, 4 - step};
        require(!triangulate::isEar(1, face, normal), "Ignored a vertex just inside the ear");

        face.back() = {2, 2 + step, 4 + step};
        require(triangulate::isEar(1, face, normal), "A vertex just outside the ear blocked it");

        face.back() = {-5, 6, 1};
        require(triangulate::isEar(1, face, normal), "A distant vertex blocked the ear");
    });

    test("A concave corner whose two cross products round to the same double", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 134'217'728.0 * step;
        const Polygon polygon{{0, 0, 0}, {x, x + step, 0}, {x + step, x + 2 * step, 0}, {0, x + 2 * step, 0}};

        // The notch removes a triangle with twice its area equal to step squared.
        const double area = ((x + step) * (x + 2 * step) - step * step) / 2;
        checkStarts(polygon, area);
    });

    test("A point beyond an acute corner is outside the triangle", []
    {
        const Point a{}, b{100, 0, 0}, c{100, 1e-5, 0};
        bool edge = false;

        require(!triangulate::pointInsideOrEdgeTriangle(a, b, c, Point{-5, 0, 0}, edge) && !edge, "Past the tip");
        require(triangulate::pointInsideOrEdgeTriangle(a, b, c, a, edge) && edge, "The tip");
        require(triangulate::pointInsideOrEdgeTriangle(a, b, c, Point{90, 4e-6, 0}, edge) && !edge, "Interior");
    });

    test("Preserve the vertices of a triangle with nearly equal products", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 134'217'728.0 * step;
        const Point a{}, b{x, x + step, 0}, c{x + step, x + 2 * step, 0};
        bool edge = false;

        require(triangulate::pointInsideOrEdgeTriangle(a, b, c, a, edge) && edge, "Lost a vertex");
        require(triangulate::pointInsideOrEdgeTriangle(c, b, a, a, edge) && edge, "Lost a reversed vertex");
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
                if (!triangulate::equal(triangulate::polygonAreaVector(face), Point{-area, area, 0}, twiceArea * 1e-12))
                    throw runtime_error("Incorrect area vector at start vertex " + to_string(i));

                if (!triangulate::equal(triangulate::normalPolygon(face), Point{-component, component, 0}, 1e-12))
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

    test("A thin concave quadrilateral always yields two triangles with the input winding", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        Polygon polygon{{0, 0, 0}, {4 * x, 4 * (x + step), 0}, {x + step, x + 2 * step, 0}, {4 * step, 4 * step, 0}};
        double expected = -4 * step * step;

        for (int winding = 0; winding < 2; ++winding)
        {
            for (size_t i = 0; i < polygon.size(); ++i)
            {
                const auto triangles = triangulate::triangulate(polygon);
                require(triangles.size() == 2, "Lost a triangle after rotating the contour");

                for (const auto& t : triangles)
                {
                    const auto area = triangulate::triangleAreaVector(t.p0, t.p1, t.p2);
                    require(area.z == expected, "Incorrect area or winding for a thin ear");
                }

                std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
            }

            std::reverse(polygon.begin(), polygon.end());
            expected = -expected;
        }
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
            const auto area = triangulate::triangleAreaVector(Point{}, Point{side, 0, 0}, Point{0, side, 0});

            if (!triangulate::equal(area, Point{0, 0, side * side}, 0.0))
                throw runtime_error("Incorrect scaled cross product");
        }
    });

    test("Thin triangle with very different coordinate scales", []
    {
        const double x = std::ldexp(1.0, 700);
        const double y = std::ldexp(1.0, -700);
        checkTriangleArea({{0, 0, 0}, {x, 0, 0}, {x / 2, y, 0}}, {0, 0, 1});
    });

    test("Triangulation distinguishes thin and collinear triangles", []
    {
        constexpr double x = 1e16;
        const Polygon thin{{1, 0, 0}, {x, x, 0}, {2, 1, 0}};
        const Polygon line{{0, 0, 0}, {1'000'000, 3'000'000, 0}, {0.03, 0.09, 0}};

        require(triangulate::triangleAreaSquared(thin[0], thin[1], thin[2]) == 0.25, "Lost triangle area");
        require(triangulate::triangulate(thin).size() == 1, "Discarded a thin triangle");
        require(triangulate::triangulate(line).empty(), "Triangulated a straight line");
    });

    test("Collinear points far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        const Polygon line{{a, a, 0}, {a + 1, a + 1, 0}, {a + 0.125, a + 0.125, 0},
                           {a + 0.00001, a + 0.00001, 0}};

        if (!triangulate::equal(triangulate::normalPolygon(line), Point{0, 0, 1}))
            throw runtime_error("Expected the default normal for collinear points");
    });

    test("Closest vertex with nearly equal squared distances", []
    {
        const Vector normal{0, 0, 1};

        const vector<Vector> left{{0, 0, 0}, {-1, 0, 0}, {-1, -1, 0}, {0, -1, 0}};
        const vector<Vector> right{{4096, 1, 0}, {4096, 0, 0}, {4097, 0, 0}, {4097, 1, 0}};

        if (triangulate::getClosestVertex(right, left.front(), normal) != 1)
            throw runtime_error("Expected the vertex at distance 4096");

        const auto [i, j] = triangulate::getClosestVertex(right, left, normal);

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
        const auto nearest = triangulate::getClosestVertex(right, left.front(), normal);
        const auto [i, j] = triangulate::getClosestVertex(right, left, normal);

        if (nearest != 0 || i != 0 || j != 0)
            throw runtime_error("Rounding the best distance changed the closest vertex");
    });

    test("Empty polygons have no closest vertex pair", []
    {
        const Point normal{0, 0, 1};
        const Polygon empty;
        const Polygon triangle{{0, 0, 0}, {0, 1, 0}, {1, 0, 0}};
        const auto missing = std::pair(triangulate::invalidIndex, triangulate::invalidIndex);

        if (triangulate::getClosestVertex(empty, triangle, normal) != missing ||
            triangulate::getClosestVertex(triangle, empty, normal) != missing ||
            triangulate::getClosestVertex(empty, empty, normal) != missing)
        {
            throw runtime_error("Expected two invalid indices for empty input");
        }
    });

    test("Convex and reflex sectors with short and long edges", []
    {
        const Point p{0, 0, 0};
        const Point normal{0, 0, 1};

        constexpr double within = 0.5 * triangulate::epsilon;
        constexpr double beyond = 2.0 * triangulate::epsilon;

        for (const double length : {0.001, 1000.0})
        {
            const Point u{length, 0, 0};
            const Point v{0, length, 0};

            if (!triangulate::pointInSector(p, u, v, p, normal) || !triangulate::pointInSector(p, u, v, u, normal) ||
                !triangulate::pointInSector(p, u, v, v, normal))
            {
                throw runtime_error("Sector excluded its vertex or boundary");
            }

            if (!triangulate::pointInSector(p, u, v, {1, -within, 0}, normal) ||
                triangulate::pointInSector(p, u, v, {-beyond, 1, 0}, normal))
            {
                throw runtime_error("Incorrect 90 degree sector for edge length " + to_string(length));
            }

            if (!triangulate::pointInSector(p, v, u, {within, 1, 0}, normal) ||
                triangulate::pointInSector(p, v, u, {1, beyond, 0}, normal))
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
        const auto normal = triangulate::normalize(Point{-1, 0, 1});
        const auto reversed = triangulate::multiply(normal, -1.0);

        if (!triangulate::pointInSector(p, u, v, q, normal) || triangulate::pointInSector(p, v, u, q, normal))
            throw runtime_error("Lost the reflex sector when the cross product rounded to zero");

        if (triangulate::pointInSector(p, u, v, q, reversed) || !triangulate::pointInSector(p, v, u, q, reversed))
            throw runtime_error("Reversing the normal did not reverse the sector");
    });

    test("A narrow sector still uses distance tolerance at its boundaries", []
    {
        constexpr double eps = triangulate::epsilon;
        const Point p{}, normal{0, 0, 1};
        const Point u{1, 0, 0}, v{1, -0.25 * eps, 0};
        const Point middle{16, -2 * eps, 0}, nearEdge{16, -0.5 * eps, 0};

        if (!triangulate::pointInSector(p, u, v, {0, 1, 0}, normal))
            throw runtime_error("Distance tolerance erased the reflex sector");

        if (triangulate::pointInSector(p, u, v, middle, normal) || !triangulate::pointInSector(p, v, u, middle, normal))
            throw runtime_error("Misclassified a point between the two rays");

        if (!triangulate::pointInSector(p, u, v, nearEdge, normal) ||
            !triangulate::pointInSector(p, v, u, nearEdge, normal))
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

            if (!triangulate::pointInSector(p, u, v, q, normal) || triangulate::pointInSector(p, v, u, q, normal))
                throw runtime_error("Scaling the boundary vectors changed the sector");
        }
    });

    test("Crossing near the end of a long segment", []
    {
        const Point a{-1000, 0, 0};
        const Point b{0.001, 0, 0};
        const Point p{0.00099, 0, 0};
        const Point c{p.x, -1, 0};
        const Point d{p.x, 1, 0};
        const Point normal{0, 0, 1};

        if (!triangulate::pointOnLine(p, a, b) || !triangulate::pointOnLine(p, b, a))
            throw runtime_error("Missed a point just inside the segment");

        if (!triangulate::lineIntersectLine(a, b, c, d, normal) || !triangulate::lineIntersectLine(b, a, c, d, normal))
            throw runtime_error("Missed a crossing just inside the segment");

        if (triangulate::lineIntersectLine(a, b, {0.0011, -1, 0}, {0.0011, 1, 0}, normal))
            throw runtime_error("Accepted a crossing outside the segment");
    });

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

            if (triangulate::turn(Point{}, u, normal, inside, limit) != TurnDirection::NoTurn ||
                triangulate::turn(Point{}, u, normal, boundary, limit) != TurnDirection::NoTurn ||
                triangulate::turn(Point{}, u, normal, outside, limit) != TurnDirection::Left)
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

        const auto normal = triangulate::normalize(Point{-1, 0, 1});

        if (triangulate::turn(a, b, normal, q, 0.0) != TurnDirection::Right ||
            triangulate::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            triangulate::turnOnLine(a, b, normal, b, 0.0) != TurnDirection::NoTurn)
        {
            throw runtime_error("Lost the orientation of a nearly collinear triple");
        }
    });

    test("Turn recovers coordinate differences", []
    {
        // Subtracting one from 1e16 rounds back to 1e16 in double.
        const Point a{1, 0, 0}, b{1e16, 1e16, 0}, q{2, 1, 0};
        const Point normal{0, 0, 1};

        if (triangulate::turnOnLine(a, b, normal, q, 0.0) != TurnDirection::Right ||
            triangulate::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            triangulate::turn(a, Point{1, 1, 0}, normal, b, 0.0) != TurnDirection::Left)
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
                if (triangulate::turnOnLine(a, b, normal, c, tolerance) != left ||
                    triangulate::turnOnLine(a, b, normal, d, tolerance) != right ||
                    triangulate::turnOnLine(c, d, normal, a, tolerance) != right ||
                    triangulate::turnOnLine(c, d, normal, b, tolerance) != left ||
                    triangulate::turnOnLine(d, c, normal, b, tolerance) != right)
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

            if (triangulate::turn(Point{}, u, normal, q, 0.0) != TurnDirection::Left ||
                triangulate::turn(Point{}, u, normal, q, scale) != TurnDirection::NoTurn ||
                triangulate::turn(Point{}, u, normal, q, 0.5 * scale) != TurnDirection::Left)
            {
                throw runtime_error("Scaling the geometry changed the turn");
            }
        }
    });

    test("Crossing between almost parallel segments", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};

        for (const double height : {10.0 * triangulate::epsilon, 0.25 * triangulate::epsilon})
        {
            const Point c{0, -height, 0}, d{100, height, 0};

            checkIntersection(a, b, c, d, normal, true);
            checkIntersection(a, b, {0, height, 0}, {100, 2 * height, 0}, normal, false);
        }
    });

    test("Shallow crossing in a tilted plane far from the origin", []
    {
        constexpr double x = 1'000'000.0;
        constexpr double h = 10.0 * triangulate::epsilon;
        const Point a{x, x, x}, b{x + 100, x, x + 100};
        const Point c{x, x - h, x}, d{x + 100, x + h, x + 100};
        const auto normal = triangulate::normalize(Point{-1, 0, 1});

        checkIntersection(a, b, c, d, normal, true);

        if (!triangulate::lineIntersectPolygon(Polygon{c, d}, a, b, normal, false, false, true))
            throw runtime_error("Missed a crossing on an open contour");
    });

    test("Shallow crossing in a large plane with a rounded unit normal", []
    {
        // All four points lie on z = 2x - y. Rounding the unit normal can move a point by more than epsilon.
        constexpr double x = 100'000'000'000.0;
        const Point a{}, b{x, x / 2, 1.5 * x};
        const Point c{x / 5, x / 10 + 1, 0.3 * x - 1};
        const Point d{0.8 * x, 0.4 * x - 1, 1.2 * x + 1};

        checkIntersection(a, b, c, d, triangulate::normalize(Point{-2, 1, 1}), true);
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
        constexpr double inside = 0.5 * triangulate::epsilon;
        constexpr double outside = 1.5 * triangulate::epsilon;

        checkIntersection(a, b, {-inside, -1, 0}, {-inside, 1, 0}, normal, true);
        checkIntersection(a, b, {-outside, -1, 0}, {-outside, 1, 0}, normal, false);
    });

    test("A projected crossing must respect the distance in 3D", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * triangulate::epsilon;
        constexpr double outside = 1.5 * triangulate::epsilon;

        checkIntersection(a, b, {50, -1, inside}, {50, 1, inside}, normal, true);
        checkIntersection(a, b, {50, -1, outside}, {50, 1, outside}, normal, false);
        checkIntersection(a, b, {0, -1e-5, outside}, {100, 1e-5, outside}, normal, false);

        // At the midpoint the gap is half the height of the last endpoint.
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 2 * triangulate::epsilon}, normal, true);
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 3 * triangulate::epsilon}, normal, false);
    });

    test("Short and nearly parallel segments", []
    {
        const Point a{0, 0, 0};
        const Point normal{0, 0, 1};

        if (!triangulate::lineIntersectLine(a, {0.001, 0, 0}, {0.0005, -0.001, 0}, {0.0005, 0.001, 0}, normal))
            throw runtime_error("Short perpendicular segments treated as parallel");

        const Point b{1000000, 0, 0};
        const Point c{0, -2.0 * triangulate::epsilon * b.x, 0};

        if (!triangulate::lineIntersectLine(a, b, c, {b.x, 10.0 * triangulate::epsilon, 0}, normal))
            throw runtime_error("Missed a shallow crossing");

        double t1 = 0.0, t2 = 0.0;

        if (triangulate::intersect(a, b, c, b, t1, t2))
            throw runtime_error("Parallel lines have no unique closest pair");

        // The intersection of the infinite lines lies beyond both segments.
        const Point shallow{b.x, 0.5 * triangulate::epsilon * b.x, 0};

        if (!triangulate::intersect(a, b, c, shallow, t1, t2) ||
            !triangulate::equal(t1, 4.0, 1e-12) || !triangulate::equal(t2, 4.0, 1e-12))
        {
            throw runtime_error("Lost the crossing of two nonparallel lines");
        }
    });

    test("Closest points across the polygon plane", []
    {
        const Point a{0, 0, 0}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * triangulate::epsilon;
        constexpr double outside = 1.5 * triangulate::epsilon;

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
            const triangulate::Vector u{scale, 0, 0}, v{0, scale, 0};
            const triangulate::Vector offset{0.5 * scale, -0.5 * scale, 0};

            if (!triangulate::closestPointParameters(offset, u, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
                throw runtime_error("The closest points should be at the midpoints");

            if (triangulate::closestPointParameters(offset, u, u, t1, t2))
                throw runtime_error("Parallel lines have no unique closest pair");
        }

        checkIntersection({}, {1e200, 0, 0}, {5e199, -5e199, 0}, {5e199, 5e199, 0}, {0, 0, 1}, true);

        if (triangulate::closestPointParameters({1e200, 0, 0}, {1e-200, 0, 0}, {0, 1, 0}, t1, t2))
            throw runtime_error("Accepted a parameter outside the range of double");
    });

    test("Closest points at a tiny nonzero angle", []
    {
        const Point a{}, u{1, 0, 0};
        const Point b{0, -1e-200, 0}, v{1, 2e-200, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!triangulate::intersect(a, u, b, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
            throw runtime_error("Squaring the cross product erased the intersection");
    });

    test("Parallelism with nearly equal products", []
    {
        constexpr double n = 134'217'728.0;
        const Point u{n, n + 1, 0}, v{n + 1, n + 2, 0};
        const Point offset{-1, -1, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!triangulate::intersect(Point{}, u, offset, v, t1, t2) || t1 != 1.0 || t2 != 1.0)
            throw runtime_error("The directions have a nonzero determinant");
    });

    test("Concave centroid at large coordinates", []
    {
        // Scaling the L by 14 puts its centroid exactly at (19, 19, 0) before translation.
        Polygon shape = {{0, 56, 0}, {14, 56, 0}, {14, 14, 0}, {56, 14, 0}, {56, 0, 0}, {0, 0, 0}};

        const Point offset{1000000, 1000000, 0};

        for (auto& p : shape)
            p = triangulate::add(p, offset);

        const Point expected{1000019, 1000019, 0};

        const auto normal = triangulate::normalPolygon(shape);

        for (size_t i = 0; i < shape.size(); ++i)
        {
            if (!triangulate::equal(triangulate::centroidPolygon(shape, normal), expected))
                throw runtime_error("Incorrect centroid at start vertex " + to_string(i));

            std::rotate(shape.begin(), shape.begin() + 1, shape.end());
        }
    });

    test("Custom single precision coordinates", []
    {
        struct Position32
        {
            float x, y, z;
        };

        const Position32 p{4096, 1, 0};

        if (triangulate::distance2(p, Position32{}) != 16777217.0 ||
            !triangulate::equal(p, triangulate::divide(p, 1.0)))
            throw runtime_error("Incorrect result for custom coordinates");
    });

    test("Length and distance preserve coordinate precision", []
    {
        static_assert(std::is_same_v<decltype(triangulate::magnitude(Point{})), double>);
        static_assert(std::is_same_v<decltype(triangulate::magnitude2(Point{})), double>);
        static_assert(std::is_same_v<decltype(triangulate::distance(Point{}, Point{})), double>);
        static_assert(std::is_same_v<decltype(triangulate::distance2(Point{}, Point{})), double>);

        const Position p{4096, 1, 0}, origin{0, 0, 0};

        // The squared length is the first positive integer that float cannot represent exactly.
        constexpr double squared = 16777217;

        require(triangulate::magnitude2(p) == squared, "Squared length");
        require(triangulate::distance2(p, origin) == squared, "Squared distance");
        require(triangulate::magnitude(p) == std::sqrt(squared), "Length");
        require(triangulate::distance(p, origin) == std::sqrt(squared), "Distance");
    });

    test("Squared triangle area beyond the float range", []
    {
        constexpr double side = 1e12;
        const auto squared = triangulate::triangleAreaSquared(Point{}, Point{side, 0, 0}, Point{0, side, 0});
        const double area = side * side / 2.0;
        require(squared == area * area, "Squared triangle area rounded to float");
    });

    test("Large vector normalization", []
    {
        const auto unit = triangulate::normalize(Position{0, 0, 1e100});
        require(unit.z == 1, "Unit vector");
    });

    test("Distance tolerance along short and long edges", []
    {
        for (double length : {0.001, 10000.0})
        {
            const Point edge{length, 0, 0}, normal{0, 0, 1};

            for (double offset : {-2.0, -0.5, 0.0, 0.5, 2.0})
            {
                const Point point{0, offset * triangulate::epsilon, 0};
                const auto direction = triangulate::turn(Point{}, edge, normal, point);

                if (offset < -1)
                    require(direction == TurnDirection::Right, "Right");
                else if (offset > 1)
                    require(direction == TurnDirection::Left, "Left");
                else
                    require(direction == TurnDirection::NoTurn, "On line");
            }

            constexpr double e = triangulate::epsilon;
            const Point above{0, 0.5 * e, 0}, below{0, -0.5 * e, 0};

            require(triangulate::turn(Point{}, edge, normal, above, 0.f) == TurnDirection::Left, "Strict left");
            require(triangulate::turn(Point{}, edge, normal, below, 0.f) == TurnDirection::Right, "Strict right");
            require(triangulate::turn(Point{}, edge, normal, edge, 0.f) == TurnDirection::NoTurn, "Strict on line");

            const auto narrow = triangulate::turn(Point{}, edge, normal, above, 0.25 * e);
            const auto wide = triangulate::turn(Point{}, edge, normal, Point{0, 2.0 * e, 0}, 4.0 * e);
            require(narrow == TurnDirection::Left, "Reduced tolerance");
            require(wide == TurnDirection::NoTurn, "Increased tolerance");
        }

        // Squaring this offset would round it to zero.
        const Position origin{0, 0, 0}, edge{1, 0, 0}, normal{0, 0, 1};
        const auto side = triangulate::turn(origin, edge, normal, Position{0, 1e-200, 0}, 0.0);
        require(side == TurnDirection::Left, "Zero tolerance lost the sign of a small double precision offset");
    });

    test("Triangle boundary", []
    {
        const Point a{}, b{2, 0, 0}, c{0, 2, 0};
        bool edge = false;

        for (const Point p : {a, b, c, Point{1, 0, 0}, Point{1, 1, 0}, Point{0, 1, 0}})
            require(triangulate::pointInsideOrEdgeTriangle(a, b, c, p, edge) && edge, "Missing boundary");

        require(triangulate::pointInsideOrEdgeTriangle(a, b, c, Point{0.5f, 0.5f, 0}, edge) && !edge, "Interior");
        require(!triangulate::pointInsideOrEdgeTriangle(a, b, c, Point{3, 0, 0}, edge) && !edge, "Extension");
        require(!triangulate::pointInsideOrEdgeTriangle(a, b, a, c, edge), "Degenerate triangle");
    });

    test("Nearly parallel vectors", []
    {
        const auto area = triangulate::cross(Point{32768, 32767, 0}, Point{32769, 32768, 0});
        require(area.z == 1, "Cross product lost the unit difference");
    });

    test("Inclined polygon normal and triangle winding", []
    {
        vector<Point> polygon{{1000000, 1000000, 1000000}, {1000002, 1000000, 1000002},
                              {1000002, 1000002, 1000004}, {1000000, 1000002, 1000002}};

        for (int winding = 0; winding < 2; ++winding)
        {
            const auto normal = triangulate::normalPolygon(polygon);
            const double component = (winding == 0 ? 1 : -1) / std::sqrt(3.0);
            require(std::abs(normal.x - component) < 1e-6 && std::abs(normal.y - component) < 1e-6 &&
                    std::abs(normal.z + component) < 1e-6, "Inclined normal");

            const auto triangles = triangulate::triangulate(polygon);
            require(triangles.size() == 2, "Inclined triangle count");

            for (const auto& t : triangles)
            {
                const auto ab = triangulate::subtract(t.p1, t.p0);
                const auto area = triangulate::cross(ab, triangulate::subtract(t.p2, t.p0));
                require(std::abs(triangulate::dot(area, normal) + 4 * std::sqrt(3.0)) < 1e-6, "Inclined area");
            }

            std::reverse(polygon.begin(), polygon.end());
        }
    });

    test("Short contours", []
    {
        for (size_t n = 0; n < 3; ++n)
            require(triangulate::triangulate(vector<Point>(n)).empty(), "Expected empty result");
    });

    test("Convex fan", []
    {
        checkMesh({{0, 0, 0}, {0, 4, 0}, {0, 4, 3}, {0, 0, 3}}, 2, 12, Plane::YZ);
    });

    test("Bridged square hole", []
    {
        checkMesh({{0, 0, 0}, {0, 1, 1}, {0, 1, 3}, {0, 3, 3}, {0, 3, 1},
                   {0, 1, 1}, {0, 0, 0}, {0, 4, 0}, {0, 4, 4}, {0, 0, 4}}, 8, 12, Plane::YZ);
    });

    for (const double scale : {1.0 / 1024, 1.0, 10000.0})
    {
        for (const bool reverse : {false, true})
        {
            test("Concave contour, scale " + to_string(scale) + (reverse ? " CW" : " CCW"), [=]
            {
                vector<Position> polygon{{0, 0, 0}, {0, 4, 0}, {0, 4, 1}, {0, 1, 1}, {0, 1, 4}, {0, 0, 4}};

                for (auto& point : polygon)
                {
                    point.y = 1e7 + point.y * scale;
                    point.z = -1e7 + point.z * scale;
                }

                if (reverse)
                    std::reverse(polygon.begin(), polygon.end());

                for (size_t i = 0; i < polygon.size(); ++i)
                {
                    auto closed = polygon;
                    closed.push_back(closed.back());
                    closed.push_back(closed.front());
                    checkMesh(closed, 4, (reverse ? -7 : 7) * scale * scale, Plane::YZ);
                    std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
                }
            });
        }
    }

    test("Orthogonal direction near the Z axis", []
    {
        const Point normal{1e-7, 2e-7, 1};

        const auto v = triangulate::orthogonal(normal);
        require(triangulate::dot(v, v) > 0.99 && triangulate::dot(normal, v) == 0, "Orthogonal direction");
    });

    test("Tiny triangle with an interior point", []
    {
        const double s = 8 * triangulate::epsilon;
        bool edge = false;
        require(triangulate::pointInsideOrEdgeTriangle(Point{}, Point{4 * s, 0, 0}, Point{0, 4 * s, 0},
                                                       Point{s, s, 0}, edge) && !edge, "Lost interior");
    });

    test("Long thin triangle with almost parallel sides", []
    {
        const Position a{0, 0, 0}, b{1e8, 0, 0}, c{1e8, 0.125, 0};
        bool edge = false;
        require(triangulate::pointInsideOrEdgeTriangle(a, b, c, Position{5e7, 0.03125, 0}, edge) && !edge,
                "Lost interior");
        require(!triangulate::pointInsideOrEdgeTriangle(a, b, c, Position{5e7, 0.125, 0}, edge) && !edge,
                "Spurious interior");
    });

    test("Collinear contours and repeated endpoints", []
    {
        Polygon line{{1, 1, 1}, {2, 3, 4}, {3, 5, 7}};
        require(triangulate::triangulate(line).empty(), "Degenerate triangle");

        line.insert(line.end(), {{4, 7, 10}, {4, 7, 10}, {1, 1, 1}});
        require(triangulate::triangulate(line).empty(), "Degenerate fan");
    });

    test("Closed triangle with a custom point type", []
    {
        const vector<Position> polygon{{1, 2, 3}, {5, 2, 3}, {1, 5, 3}, {1, 2, 3}};
        checkMesh(polygon, 1, 6);
    });

    test("Rectangle with vertices along all four edges", []
    {
        checkStarts(Polygon{{0, 0, 0}, {1, 0, 0}, {3, 0, 0}, {6, 0, 0}, {6, 3, 0},
                            {6, 4, 0}, {4, 4, 0}, {2, 4, 0}, {0, 4, 0}, {0, 1, 0}}, 24);
    });

    test("Shallow notch near a diagonal at the tolerance scale", []
    {
        const double s = triangulate::epsilon;
        checkStarts(vector<Position>{{0, 0, 0}, {-2 * s, -5 * s, 0}, {-3 * s, -7 * s, 0},
                                     {-20 * s, -14 * s, 0}, {-4 * s, -14 * s, 0}}, 62.5 * s * s);
    });

    test("Concave contour with area beyond the float range", []
    {
        checkStarts(vector<Position>{{4e20, 0, 0}, {4e20, 1e20, 0}, {1e20, 1e20, 0},
                                     {1e20, 4e20, 0}, {0, 4e20, 0}, {0, 0, 0}}, 7e40);
    });

    test("Concave vertex on a candidate diagonal", []
    {
        checkStarts(Polygon{{0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {2, 2, 0}, {0, 4, 0}}, 12);
    });

    test("Consecutive duplicates around the closing edge", []
    {
        const Polygon polygon{{0, 0, 0}, {0, 0, 0}, {4, 0, 0}, {4, 4, 0}, {2, 2, 0},
                              {2, 2, 0}, {0, 4, 0}, {0, 0, 0}, {0, 0, 0}};
        checkMesh(polygon, 3, 12);
    });

    test("U-shaped hole with a bridge to the exterior", []
    {
        checkStarts(Polygon{{0, 0, 0}, {2, 2, 0}, {2, 10, 0}, {4, 10, 0}, {4, 4, 0}, {8, 4, 0}, {8, 10, 0},
                            {10, 10, 0}, {10, 2, 0}, {2, 2, 0}, {0, 0, 0}, {12, 0, 0}, {12, 12, 0}, {0, 12, 0}}, 104);
    });

    for (const double scale : {1.0, 0.01, 4.0 * triangulate::epsilon})
    {
        test("Two holes sharing a bridge endpoint, scale " + to_string(scale), [=]
        {
            vector<Position> polygon{{0, 0, 0}, {1, 2, 0}, {1, 3, 0}, {2, 3, 0}, {2, 2, 0}, {1, 2, 0},
                                     {0, 0, 0}, {4, 2, 0}, {4, 3, 0}, {5, 3, 0}, {5, 2, 0}, {4, 2, 0},
                                     {0, 0, 0}, {6, 0, 0}, {6, 6, 0}, {0, 6, 0}};

            for (auto& p : polygon)
            {
                p.x *= scale;
                p.y *= scale;
            }

            checkStarts(polygon, 34 * scale * scale);
        });
    }

    test("Chain of 32 diamond holes with collinear bridges", []
    {
        auto polygon = diamondChain(32);
        checkMesh(polygon, 195, 1398);

        std::reverse(polygon.begin(), polygon.end());
        checkMesh(polygon, 195, -1398);
    });

    test("Maze with 32 alternating walls and 1/1024 gaps", []
    {
        constexpr double gap = 1.0 / 1024;
        const auto polygon = maze(gap);
        checkMesh(polygon, 130, 33000 - 32 * 4 * (100 - gap));
    });

    test("Inclined maze far from the origin", []
    {
        auto polygon = maze(4);

        // The projection onto XY scales the area by three.

        for (auto& p : polygon)
            p = {1000000 + p.x - 2 * p.y, -1000000 + 2 * p.x - p.y, 500000 + 2 * p.x + 2 * p.y};

        checkMesh(polygon, 130, 3 * 20712);

        std::reverse(polygon.begin(), polygon.end());
        checkMesh(polygon, 130, -3 * 20712);
    });

    test("128-tooth gear in the ZX plane", []
    {
        constexpr size_t teeth = 128;
        constexpr double step = pi / teeth;

        vector<Position> gear;
        gear.reserve(2 * teeth);

        for (size_t i = 0; i < 2 * teeth; ++i)
        {
            const double angle = step * static_cast<double>(i);
            const double radius = i % 2 == 0 ? 120 : 90;
            gear.push_back({radius * std::sin(angle), 5, radius * std::cos(angle)});
        }

        checkMesh(gear, 254, teeth * 90 * 120 * std::sin(step), Plane::ZX);
    });

    auto testDir = fs::path(__FILE__).parent_path();

    if (!fs::exists(testDir / "falcon.obj"))
        testDir = fs::exists("falcon.obj") ? fs::path(".") : fs::path("test");

    test("falcon.obj with its closing vertex", [&]
    {
        const auto faces = readFaces(testDir / "falcon.obj");
        require(faces.size() == 1 && faces.front().size() == 88, "Unexpected falcon contour");
        checkMesh(faces.front(), 85, 1873.0929533085);
    });

#if __has_include(<Unify3DPolygon/UnifyPolygon.h>)
    test("Labyrinth seal with 48 alternating slots and a centre bore", []
    {
        const Polygon plate{{-100, -100, 0}, {100, -100, 0}, {100, 100, 0}, {-100, 100, 0}};
        vector<Polygon> holes{{{-1, -1, 0}, {-1, 1, 0}, {1, 1, 0}, {1, -1, 0}}};
        holes.reserve(49);

        constexpr double gap = 1.0 / 32;
        constexpr double g = gap / 2;
        double area = 40000 - 4;

        for (size_t i = 0; i < 48; ++i)
        {
            const double r = 3 + 2 * static_cast<double>(i);
            const double s = r - 1;

            Polygon slot{{r, -g, 0}, {r, -r, 0}, {-r, -r, 0}, {-r, r, 0}, {r, r, 0}, {r, g, 0},
                         {s, g, 0}, {s, s, 0}, {-s, s, 0}, {-s, -s, 0}, {s, -s, 0}, {s, -g, 0}};

            if (i % 2 == 1)
            {
                for (auto& p : slot)
                    p = {-p.x, -p.y, 0};
            }

            holes.push_back(std::move(slot));
            area -= 4 * (r * r - s * s) - gap;
        }

        checkMesh(unify::unify(plate, holes), 680, area);
    });

    test("Closely spaced bores using Unify points directly", []
    {
        using Contour = vector<unify::Point>;

        constexpr double pitch = 10.125;
        constexpr double width = 6 * pitch;

        const Contour plate{{0, 0, 0}, {width, 0, 0}, {width, width, 0}, {0, width, 0}};
        const Contour bore{{5, 0, 0}, {4, -3, 0}, {3, -4, 0}, {0, -5, 0}, {-3, -4, 0}, {-4, -3, 0},
                           {-5, 0, 0}, {-4, 3, 0}, {-3, 4, 0}, {0, 5, 0}, {3, 4, 0}, {4, 3, 0}};

        vector<Contour> holes;
        holes.reserve(36);

        for (double x = pitch / 2; x < width; x += pitch)
        {
            for (double y = pitch / 2; y < width; y += pitch)
            {
                auto& hole = holes.emplace_back(bore);

                for (auto& p : hole)
                {
                    p.x += x;
                    p.y += y;
                }
            }
        }

        checkMesh(unify::unify(plate, holes), 506, width * width - 36 * 74);
    });

    test("falcon.obj with three holes from hole.obj", [&]
    {
        const auto faces = readFaces(testDir / "falcon.obj");
        const auto holes = readFaces(testDir / "hole.obj");

        checkMesh(unify::unify(faces.front(), holes), 163, 1620.7444020515);
    });

    test("Plate with 50 holes from Unify3DPolygon", [&]
    {
        const auto faces = readFaces(testDir / "../../Unify3DPolygon/test/plate.obj");
        const vector<Polygon> holes(faces.begin() + 1, faces.end());

        checkMesh(unify::unify(faces.front(), holes), 525, -650464.713919);
    });
#else
    std::cout << "SKIP  Unify3DPolygon integration tests (add the parent directory to the include path)\n";
#endif

    if (argc == 2)
    {
        test("Inclined Koch snowflake with 3,072 vertices", checkKochSnowflake);
        test("Hilbert strip on a 32 by 32 grid", checkHilbertStrip);
        test("Twelve-turn spiral with a 1/8 radial gap", checkSpiral);
        test("10,000 radial contours at five scales", checkRadialContours);
    }

    std::cout << passed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
