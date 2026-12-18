// Build from test with cl /EHsc /std:c++17 /O2 TriangulatePolygonTests.cpp
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../TriangulatePolygon.h"

using std::runtime_error;
using std::string;
using std::vector;
using triangulate::Point;
using triangulate::TurnDirection;

struct Position
{
    double x, y, z;
};

static void require(bool condition, const char* message)
{
    if (!condition)
        throw runtime_error(message);
}

static void checkMesh(const vector<Position>& points, std::size_t count, double area)
{
    const auto triangles = triangulate::triangulate(points);
    require(triangles.size() == count, "Triangle count");
    double sum = 0;
    for (const auto& t : triangles)
    {
        const double twiceArea = (t.p1.y - t.p0.y) * (t.p2.z - t.p0.z) - (t.p2.y - t.p0.y) * (t.p1.z - t.p0.z);
        require(twiceArea * area > 0, "Triangle winding or zero area");
        sum += twiceArea / 2;
    }
    require(std::abs(sum - area) <= std::abs(area) * 1e-8, "Covered area");
}

int main()
{
    int failed = 0;
    const auto test = [&](const string& name, auto run)
    {
        try
        {
            run();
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
    test("Large vector normalization", []
    {
        const auto unit = triangulate::normalize(Position{0, 0, 1e100});
        require(unit.z == 1, "Unit vector");
    });
    test("Distance tolerance along short and long edges", []
    {
        for (float length : {0.001f, 10000.f})
        {
            const Point edge{length, 0, 0}, normal{0, 0, 1};
            for (float offset : {-2.f, -0.5f, 0.f, 0.5f, 2.f})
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
        }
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
    test("Nearly parallel float vectors", []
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
        for (std::size_t n = 0; n < 3; ++n)
            require(triangulate::triangulate(vector<Point>(n)).empty(), "Expected empty result");
    });
    test("Convex fan", []
    {
        checkMesh({{0, 0, 0}, {0, 4, 0}, {0, 4, 3}, {0, 0, 3}}, 2, 12);
    });
    test("Bridged square hole", []
    {
        checkMesh({{0, 0, 0}, {0, 1, 1}, {0, 1, 3}, {0, 3, 3}, {0, 3, 1},
                   {0, 1, 1}, {0, 0, 0}, {0, 4, 0}, {0, 4, 4}, {0, 0, 4}}, 8, 12);
    });

    for (const double scale : {1.0 / 1024, 1.0, 10000.0})
    {
        for (const bool reverse : {false, true})
        {
            test("Concave contour, scale " + std::to_string(scale) + (reverse ? " CW" : " CCW"), [=]
            {
                vector<Position> polygon{{0, 0, 0}, {0, 4, 0}, {0, 4, 1}, {0, 1, 1}, {0, 1, 4}, {0, 0, 4}};
                for (auto& point : polygon)
                {
                    point.y = 1e7 + point.y * scale;
                    point.z = -1e7 + point.z * scale;
                }
                if (reverse)
                    std::reverse(polygon.begin(), polygon.end());
                for (std::size_t i = 0; i < polygon.size(); ++i)
                {
                    auto closed = polygon;
                    closed.push_back(closed.back());
                    closed.push_back(closed.front());
                    checkMesh(closed, 4, (reverse ? -7 : 7) * scale * scale);
                    std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
                }
            });
        }
    }
    return failed == 0 ? 0 : 1;
}
