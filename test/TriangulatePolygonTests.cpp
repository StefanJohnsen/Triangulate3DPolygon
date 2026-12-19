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

    test("Triangulation distinguishes thin and collinear triangles", []
    {
        constexpr double x = 1e16;
        const Polygon thin{{1, 0, 0}, {x, x, 0}, {2, 1, 0}};
        const Polygon line{{0, 0, 0}, {1'000'000, 3'000'000, 0}, {0.03, 0.09, 0}};

        require(triangulate::triangleAreaSquared(thin[0], thin[1], thin[2]) == 0.25, "Lost triangle area");
        require(triangulate::triangulate(thin).size() == 1, "Discarded a thin triangle");
        require(triangulate::triangulate(line).empty(), "Triangulated a straight line");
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
