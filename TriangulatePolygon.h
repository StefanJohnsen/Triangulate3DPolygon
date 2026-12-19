#pragma once
/*
  TriangulatePolygon.h

  C++17 header for triangulating a planar 3D polygon.

  Copyright (c) 2026 FalconCoding

  Author: Stefan Falk Johnsen
  Email: stefan.johnsen@outlook.com

  This software is released under the MIT License.

  The turn and triangle area calculations use expansion arithmetic adapted from Jonathan Richard
  Shewchuk's public-domain predicates.c (1996). See https://www.cs.cmu.edu/~quake/robust.html
 */

#ifndef TRIANGULATE_POLYGON
#define TRIANGULATE_POLYGON

#include <vector>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <limits>
#include <utility>

#ifndef TRIANGULATE_EPSILON
#define TRIANGULATE_EPSILON 1e-6
#endif

namespace triangulate
{
    static constexpr double epsilon = TRIANGULATE_EPSILON;
    static constexpr double epsilon2 = epsilon * epsilon;

	static constexpr size_t invalidIndex = (std::numeric_limits<size_t>::max)();

	using iteratorPosition = std::vector<uint32_t>::iterator::difference_type;

    struct Point
    {
        Point() = default;

        Point(double x, double y, double z) : x(x), y(y), z(z)
        {
        }

        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
    };

    inline bool equal(double a, double b, double eps)
    {
        return std::fabs(a - b) <= eps;
    }

    inline bool equal(double a, double b)
    {
        return triangulate::equal(a, b, epsilon);
    }

    inline bool zero(double d)
    {
        return triangulate::equal(d, 0.0);
    }

    inline bool unit(double d)
    {
        return triangulate::equal(d, 1.0);
    }

    inline double magnitude2(double x, double y, double z)
    {
        return x * x + y * y + z * z;
    }

    inline double magnitude(double x, double y, double z)
    {
        const double squared = triangulate::magnitude2(x, y, z);

        if (std::isnormal(squared))
            return std::sqrt(squared);

        return std::hypot(x, y, z);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool equal(const T& p, const T& q, double eps)
    {
        if (!triangulate::equal(p.x, q.x, eps))
            return false;

        if (!triangulate::equal(p.y, q.y, eps))
            return false;

        return triangulate::equal(p.z, q.z, eps);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool equal(const T& p, const T& q)
    {
        return triangulate::equal(p, q, epsilon);
    }

    template <typename T = Point>
    bool zero(const T& p, double tolerance)
    {
        if (!triangulate::equal(p.x, 0.0, tolerance))
            return false;

        if (!triangulate::equal(p.y, 0.0, tolerance))
            return false;

        return triangulate::equal(p.z, 0.0, tolerance);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool zero(const T& p)
    {
        return triangulate::zero(p, epsilon);
    }

    template <typename T>
    T add(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) + q.x;
        const double y = static_cast<double>(p.y) + q.y;
        const double z = static_cast<double>(p.z) + q.z;

        return {static_cast<decltype(p.x)>(x), static_cast<decltype(p.y)>(y), static_cast<decltype(p.z)>(z)};
    }

    template <typename T>
    T subtract(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - q.x;
        const double y = static_cast<double>(p.y) - q.y;
        const double z = static_cast<double>(p.z) - q.z;

        return {static_cast<decltype(p.x)>(x), static_cast<decltype(p.y)>(y), static_cast<decltype(p.z)>(z)};
    }

    template <typename T>
    T multiply(const T& v, double factor)
    {
        return {static_cast<decltype(v.x)>(v.x * factor), static_cast<decltype(v.y)>(v.y * factor),
                static_cast<decltype(v.z)>(v.z * factor)};
    }

    template <typename T>
    T divide(const T& v, double factor)
    {
        if (factor == 0.0)
            throw std::runtime_error("Division by zero is not allowed.");

        return {static_cast<decltype(v.x)>(v.x / factor), static_cast<decltype(v.y)>(v.y / factor),
                static_cast<decltype(v.z)>(v.z / factor)};
    }

    template <typename T = Point>
    double magnitude(const T& u)
    {
        return triangulate::magnitude(u.x, u.y, u.z);
    }

    template <typename T = Point>
    double magnitude2(const T& u)
    {
        return triangulate::magnitude2(u.x, u.y, u.z);
    }

    template <typename T = Point>
    double distance2(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - q.x;
        const double y = static_cast<double>(p.y) - q.y;
        const double z = static_cast<double>(p.z) - q.z;

        return triangulate::magnitude2(x, y, z);
    }

    template <typename T = Point>
    double distance(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - q.x;
        const double y = static_cast<double>(p.y) - q.y;
        const double z = static_cast<double>(p.z) - q.z;

        return triangulate::magnitude(x, y, z);
    }

    template <typename T = Point>
    T normalize(const T& p)
    {
        double x = p.x;
        double y = p.y;
        double z = p.z;

        double squared = triangulate::magnitude2(x, y, z);

        // The direction can be represented even when the length overflows or rounds to a subnormal.
        if (!std::isnormal(squared))
        {
            const double scale = (std::max)({std::abs(x), std::abs(y), std::abs(z)});

            if (scale == 0.0)
                return p;

            x /= scale;
            y /= scale;
            z /= scale;

            squared = triangulate::magnitude2(x, y, z);
        }

        const auto invLength = 1.0 / std::sqrt(squared);

        return {
            static_cast<decltype(p.x)>(x * invLength),
            static_cast<decltype(p.y)>(y * invLength),
            static_cast<decltype(p.z)>(z * invLength)
        };
    }

	template <typename T = Point>
	double dot(const T& u, const T& v)
	{
		const auto dx = static_cast<double>(u.x) * static_cast<double>(v.x);
		const auto dy = static_cast<double>(u.y) * static_cast<double>(v.y);
		const auto dz = static_cast<double>(u.z) * static_cast<double>(v.z);

		return dx + dy + dz;
	}

	template <typename T = Point>
	T cross(const T& u, const T& v)
	{
		const double ux = u.x;
		const double uy = u.y;
		const double uz = u.z;

		const double vx = v.x;
		const double vy = v.y;
		const double vz = v.z;

        const auto x = static_cast<decltype(u.x)>(uy * vz - uz * vy);
        const auto y = static_cast<decltype(u.y)>(uz * vx - ux * vz);
        const auto z = static_cast<decltype(u.z)>(ux * vy - uy * vx);

		return {x, y, z};
	}

	enum class TurnDirection : int8_t
	{
		Right = 1,
		Left = -1,
		NoTurn = 0
	};

    // C++17 adaptation of Two_Sum and grow_expansion_zeroelim from Jonathan Richard Shewchuk's
    // public-domain predicates.c (1996). Components are ordered from least to most significant.
    // https://www.cs.cmu.edu/afs/cs/project/quake/public/code/predicates.c
    // Requires round-to-nearest arithmetic without reassociation (no fast-math).
    class Expansion
    {
    public:
        explicit Expansion(double value = 0.0)
        {
            add(value);
        }

        Expansion(double a, double b, int exponent)
        {
            if (a == b)
                return;

            add(std::scalbn(a, exponent));
            add(-std::scalbn(b, exponent));
        }

        // Scale by powers of two to keep products and squares in range.
        template <typename T>
        static int shift(const T& first, const T& last, double distance = 0.0)
        {
            const auto extent = [](double x, double y)
            {
                return x == y ? 0.0 : (std::max)(std::abs(x), std::abs(y));
            };

            int exponent = 0;
            std::frexp((std::max)({extent(first.x, last.x), extent(first.y, last.y),
                                   extent(first.z, last.z), distance}), &exponent);

            return -exponent;
        }

        double leading() const
        {
            return terms.empty() ? 0.0 : terms.back();
        }

        double value() const
        {
            double sum = 0.0;

            for (const double term : terms)
                sum += term;

            return sum;
        }

        friend Expansion operator+(Expansion a, const Expansion& b)
        {
            for (const double value : b.terms)
                a.add(value);

            return a;
        }

        friend Expansion operator-(Expansion a, const Expansion& b)
        {
            for (const double value : b.terms)
                a.add(-value);

            return a;
        }

        friend Expansion operator*(const Expansion& a, const Expansion& b)
        {
            Expansion result;

            for (const double x : a.terms)
            {
                for (const double y : b.terms)
                {
                    const double product = x * y;

                    // A fused multiply-add recovers the product residual without splitting x and y.
                    result.add(std::fma(x, y, -product));
                    result.add(product);
                }
            }

            return result;
        }

    private:
        void add(double value)
        {
            if (value == 0.0)
                return;

            size_t count = 0;

            for (const double term : terms)
            {
                const double sum = value + term;
                const double part = sum - value;
                const double error = (value - (sum - part)) + (term - part);

                if (error != 0.0)
                    terms[count++] = error;

                value = sum;
            }

            terms.resize(count);

            if (value != 0.0)
                terms.push_back(value);
        }

        std::vector<double> terms;
    };

    // Evaluate ((q - p) x (b - a)) . n from the original coordinates. Keep the low parts
    // of both subtractions and compare the squared distance without rounding a square root.
    template <typename T>
    TurnDirection exactTurn(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        // The distance tolerance scales with q - p.
        const int u = Expansion::shift(a, b);
        const int v = Expansion::shift(p, q, tolerance);

        const Expansion ux(b.x, a.x, u), uy(b.y, a.y, u), uz(b.z, a.z, u);

        const Expansion vx(q.x, p.x, v), vy(q.y, p.y, v), vz(q.z, p.z, v);

        const auto side = (vy * uz - vz * uy) * Expansion(n.x) +
                          (vz * ux - vx * uz) * Expansion(n.y) +
                          (vx * uy - vy * ux) * Expansion(n.z);

        if (side.leading() == 0.0)
            return TurnDirection::NoTurn;

        if (tolerance > 0.0)
        {
            const Expansion distance(std::scalbn(tolerance, v));
            const auto length2 = ux * ux + uy * uy + uz * uz;

            if ((side * side - distance * distance * length2).leading() <= 0.0)
                return TurnDirection::NoTurn;
        }

        return side.leading() > 0.0 ? TurnDirection::Right : TurnDirection::Left;
    }

    template <typename T>
    TurnDirection turnVectors(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        const double ux = static_cast<double>(b.x) - a.x;
        const double uy = static_cast<double>(b.y) - a.y;
        const double uz = static_cast<double>(b.z) - a.z;

        const double vx = static_cast<double>(q.x) - p.x;
        const double vy = static_cast<double>(q.y) - p.y;
        const double vz = static_cast<double>(q.z) - p.z;

        if ((ux == 0.0 && uy == 0.0 && uz == 0.0) || (vx == 0.0 && vy == 0.0 && vz == 0.0))
            return TurnDirection::NoTurn;

        const double yz = vy * uz, zy = vz * uy;
        const double zx = vz * ux, xz = vx * uz;
        const double xy = vx * uy, yx = vy * ux;

        const double side = (yz - zy) * n.x + (zx - xz) * n.y + (xy - yx) * n.z;

        const double length2 = triangulate::magnitude2(ux, uy, uz);

        if (tolerance > 0.0 && length2 < (std::numeric_limits<double>::min)())
            return triangulate::exactTurn(a, b, p, q, n, tolerance);

        const double limit = tolerance > 0.0 ? tolerance * std::sqrt(length2) : 0.0;

        // Bound roundoff before cancellation. The longest term uses two subtractions, two products
        // and three sums. Leave room for the rounded bound and the distance comparison as well.
        const double sum = (std::abs(yz) + std::abs(zy)) * std::abs(n.x) +
                           (std::abs(zx) + std::abs(xz)) * std::abs(n.y) +
                           (std::abs(xy) + std::abs(yx)) * std::abs(n.z);

        constexpr double roundoff = 16.0 * std::numeric_limits<double>::epsilon();
        const double error = roundoff * (sum + limit) + (std::numeric_limits<double>::min)();

        if (std::abs(side) > limit + error)
            return side > 0.0 ? TurnDirection::Right : TurnDirection::Left;

        if (std::abs(side) < limit - error)
            return TurnDirection::NoTurn;

        return triangulate::exactTurn(a, b, p, q, n, tolerance);
    }

    // Use a unit normal for distance tolerances. Zero tolerance tests the sign alone.
    template <typename T = Point>
    TurnDirection turn(const T& p, const T& u, const T& n, const T& q, double tolerance = epsilon)
    {
        return triangulate::turnVectors(T{0.0, 0.0, 0.0}, u, p, q, n, tolerance);
    }

    // Keep both endpoints so the fallback can recover rounding in b - a.
    template <typename T = Point>
    TurnDirection turnOnLine(const T& a, const T& b, const T& n, const T& q, double tolerance = epsilon)
    {
        return triangulate::turnVectors(a, b, a, q, n, tolerance);
    }

	template <typename T = Point>
	size_t sizePolygon(const std::vector<T>& polygon)
	{
		const auto n = polygon.size();

        if (n < 2)
            return 0;

		return triangulate::equal(polygon.front(), polygon.back()) ? n - 1 : n;
	}

	inline size_t nextIndex(const size_t n, const size_t index)
	{
		const auto i = index < n ? index : index % n;

		return i + 1 == n ? 0 : i + 1;
	}

	template <typename T = Point>
	void makeOpenPolygon(std::vector<T>& polygon)
	{
		if (!polygon.empty() && triangulate::equal(polygon.front(), polygon.back()))
			polygon.pop_back();
	}

	inline void makeOpenPolygon(std::vector<uint32_t>& polygon)
	{
		if (!polygon.empty() && polygon.front() == polygon.back())
			polygon.pop_back();
	}

    // Use the first triangle with enough area to define a normal.
    template <typename T = Point>
    T fastApproxNormalPolygon(const std::vector<T>& polygon, const T& area = {0.0, 0.0, 0.0})
    {
        const auto n = polygon.size();

        if (n < 3)
            return {0.0, 0.0, 1.0};

        const T& p0 = polygon[0];

        for (size_t i = 1; i < n; ++i)
        {
            const T& p1 = polygon[i];
            const auto u = triangulate::subtract(p1, p0);

            if (triangulate::magnitude2(u) <= epsilon2)
                continue;

            for (size_t j = i + 1; j < n; ++j)
            {
                const auto v = triangulate::subtract(polygon[j], p1);

                if (triangulate::magnitude2(v) <= epsilon2)
                    continue;

                const auto normal = triangulate::cross(v, u);

                if (triangulate::dot(normal, normal) > epsilon2 * epsilon2)
                {
                    // A triangle in a concave polygon can have the opposite winding.
                    const auto direction = triangulate::normalize(normal);
                    return triangulate::dot(direction, area) < 0.0 ? triangulate::multiply(direction, -1.0) : direction;
                }
            }
        }

        return {0.0, 0.0, 1.0};
    }

    // Recover both coordinate differences from the original endpoints before multiplying.
    inline Point preciseTriangleArea(const Point& a, const Point& b, const Point& c)
    {
        // Keep small components when the edges span very different scales. Each difference can
        // double its largest coordinate, and the cross product subtracts two such products.
        constexpr int target = std::numeric_limits<double>::max_exponent / 2 - 2;
        const int u = target + Expansion::shift(a, b);
        const int v = target + Expansion::shift(a, c);

        const Expansion ux(b.x, a.x, u), uy(b.y, a.y, u), uz(b.z, a.z, u);

        const Expansion vx(c.x, a.x, v), vy(c.y, a.y, v), vz(c.z, a.z, v);

        const auto x = (uy * vz - uz * vy).value();
        const auto y = (uz * vx - ux * vz).value();
        const auto z = (ux * vy - uy * vx).value();

        return {std::scalbn(x, -u - v), std::scalbn(y, -u - v), std::scalbn(z, -u - v)};
    }

    template <typename T = Point>
    T triangleAreaVector(const T& p0, const T& p1, const T& p2)
    {
        const Point a{static_cast<double>(p0.x), static_cast<double>(p0.y), static_cast<double>(p0.z)};
        const Point b{static_cast<double>(p1.x), static_cast<double>(p1.y), static_cast<double>(p1.z)};
        const Point c{static_cast<double>(p2.x), static_cast<double>(p2.y), static_cast<double>(p2.z)};

        const auto u = triangulate::subtract(b, a);
        const auto v = triangulate::subtract(c, a);

        auto area = triangulate::cross(u, v);

        // Nearly parallel edges amplify roundoff. This bound only selects the more precise calculation.
        constexpr double margin = 64.0 * std::numeric_limits<double>::epsilon();
        const double area2 = triangulate::magnitude2(area);
        const double limit = margin * (triangulate::magnitude2(u) * triangulate::magnitude2(v));
        const bool reliable = area2 > limit && std::isfinite(area2) && limit >= (std::numeric_limits<double>::min)();

        if (!reliable)
            area = triangulate::preciseTriangleArea(a, b, c);

        return {static_cast<decltype(p0.x)>(area.x), static_cast<decltype(p0.y)>(area.y),
                static_cast<decltype(p0.z)>(area.z)};
    }

    // Sum Newell's terms relative to the first vertex to preserve small faces far from the origin.
    template <typename T = Point>
    T polygonAreaVector(const std::vector<T>& polygon)
    {
        const auto n = triangulate::sizePolygon(polygon);

        if (n < 3)
            return {0.0, 0.0, 0.0};

        // Polygon normals follow the clockwise winding convention.
        if (n == 3)
            return triangulate::multiply(triangulate::triangleAreaVector(polygon[0], polygon[1], polygon[2]), -1.0);

        const auto& origin = polygon.front();
        Point item{};

        double ax = 0.0, ay = 0.0, az = 0.0;

        for (size_t i = 0; i < n; ++i)
        {
            const auto& p = polygon[triangulate::nextIndex(n, i)];

            const Point next{static_cast<double>(p.x) - static_cast<double>(origin.x),
                             static_cast<double>(p.y) - static_cast<double>(origin.y),
                             static_cast<double>(p.z) - static_cast<double>(origin.z)};

            ax += (next.y - item.y) * (next.z + item.z);
            ay += (next.z - item.z) * (next.x + item.x);
            az += (next.x - item.x) * (next.y + item.y);

            item = next;
        }

        return {static_cast<decltype(T::x)>(ax), static_cast<decltype(T::y)>(ay),
                static_cast<decltype(T::z)>(az)};
    }

    template <typename T = Point>
    T normalPolygon(const std::vector<T>& polygon)
    {
        const auto area = triangulate::polygonAreaVector(polygon);

        if (triangulate::dot(area, area) <= epsilon2 * epsilon2)
        {
            // Repeating the cross product in double can give a collinear triangle a spurious normal.
            if (triangulate::zero(area, 0.0) && triangulate::sizePolygon(polygon) == 3)
                return {0.0, 0.0, 1.0};

            return triangulate::fastApproxNormalPolygon(polygon, area);
        }

        return triangulate::normalize(area);
    }

    // A vector at right angles to the normal
    template <typename T = Point>
    T orthogonal(const T& normal)
    {
        const T x = {1.0, 0.0, 0.0};
        const T y = {0.0, 1.0, 0.0};

        if (normal.x == 0.0 && normal.y == 0.0)
            return x;

        return std::abs(normal.x) < std::abs(normal.y) ? triangulate::cross(normal, x) : triangulate::cross(normal, y);
    }

    // Our Newell sum points along the supplied normal for clockwise winding.
    template <typename T = Point>
    bool clockwiseOriented(const std::vector<T>& polygon, const T& normal)
    {
        return triangulate::dot(triangulate::polygonAreaVector(polygon), normal) > 0.0;
    }

    template <typename T = Point>
    void makeClockwiseOrientation(std::vector<T>& polygon, const T& normal)
    {
        if (triangulate::dot(triangulate::polygonAreaVector(polygon), normal) < 0.0)
            std::reverse(polygon.begin(), polygon.end());
    }

	//-------------------------------------------------------------------------------------------------------

    // Convert before subtraction to preserve small offsets along long edges.
    struct Vector
    {
        Vector() : x(0.0), y(0.0), z(0.0)
        {
        }

        Vector(double x, double y, double z) : x(x), y(y), z(z)
        {
        }

        template <typename T>
        explicit Vector(const T& p) : x(p.x), y(p.y), z(p.z)
        {
        }

        Vector operator-(const Vector& other) const
        {
            return triangulate::subtract(*this, other);
        }

        double x, y, z;
    };

    //-------------------------------------------------------------------------------------------------------

	template <typename T = Point>
	struct Triangle
	{
		Triangle(const T& p0, const T& p1, const T& p2) : p0(p0), p1(p1), p2(p2) {}
		Triangle(const Triangle& t) : p0(t.p0), p1(t.p1), p2(t.p2) {}

		T p0, p1, p2;
	};

    template <typename T = Point>
    double triangleAreaSquared(const T& a, const T& b, const T& c)
    {
        const auto area = triangulate::triangleAreaVector(Vector(a), Vector(b), Vector(c));
        return triangulate::dot(area, area) / 4.0;
    }

    // A shallow turn can still change which diagonals lie inside the polygon.
    // Positive area follows the clockwise convention of normalPolygon.
    inline double signedArea(const Vector& a, const Vector& b, const Vector& c, const Vector& normal)
    {
        return triangulate::dot(triangulate::cross(c - a, b - a), normal) / 2;
    }

    template <typename T = Point>
    bool convex(const std::vector<T>& polygon, const T& normal)
    {
        const auto n = triangulate::sizePolygon(polygon);

        if (n < 3)
            return false;

        double direction = 0;

        for (size_t i = 0; i < n; ++i)
        {
            const Vector prev(polygon[i == 0 ? n - 1 : i - 1]);
            const Vector item(polygon[i]);
            const Vector next(polygon[triangulate::nextIndex(n, i)]);

            const auto side = triangulate::signedArea(prev, item, next, Vector(normal));

            if (side == 0)
                continue;

            if (direction != 0 && (direction < 0) != (side < 0))
                return false;

            direction = side;
        }

        return direction != 0;
    }

    template <typename T = Point>
    bool pointInsideOrEdgeTriangle(const T& a, const T& b, const T& c, const T& p, bool& edge)
    {
        edge = false;

        const Vector first(a), second(b), third(c), point(p);
        const auto ab = second - first;
        const auto area = triangulate::cross(third - first, ab);
        if (triangulate::dot(area, area) <= epsilon2 * epsilon2)
            return false;

        // With the clockwise normal, the interior is on the right of all three sides.
        const auto normal = triangulate::normalize(area);
        const auto sideAB = triangulate::turn(first, ab, normal, point);
        if (sideAB == TurnDirection::Left)
            return false;

        const auto sideBC = triangulate::turn(second, third - second, normal, point);
        if (sideBC == TurnDirection::Left)
            return false;

        const auto sideCA = triangulate::turn(third, first - third, normal, point);
        if (sideCA == TurnDirection::Left)
            return false;

        edge = sideAB == TurnDirection::NoTurn || sideBC == TurnDirection::NoTurn || sideCA == TurnDirection::NoTurn;
        return true;
    }

    template <typename T = Point>
    void removeConsecutiveEqualItems(std::vector<T>& polygon)
    {
        const auto end = std::unique(polygon.begin(), polygon.end(), [](const T& a, const T& b)
        {
            return triangulate::equal(a, b);
        });

        polygon.erase(end, polygon.end());
    }

    template <typename T = Point>
    bool isEar(const size_t index, const std::vector<T>& polygon, const T& normal)
    {
        const auto n = triangulate::sizePolygon(polygon);

        if (n < 3)
            return false;

        const auto i = index % n;
        const auto& prev = polygon[i == 0 ? n - 1 : i - 1];
        const auto& item = polygon[i];
        const auto& next = polygon[triangulate::nextIndex(n, i)];

        const Vector a(prev), b(item), c(next), direction(normal);
        if (triangulate::signedArea(a, b, c, direction) <= 0)
            return false;

        for (const auto& p : polygon)
        {
            // The two ends of a bridge occur more than once in the unified contour.
            if (triangulate::equal(p, prev) || triangulate::equal(p, item) || triangulate::equal(p, next))
                continue;

            // A vertex on the diagonal blocks the ear, even in a very thin triangle.
            const Vector point(p);
            if (triangulate::signedArea(c, a, point, direction) >= 0 &&
                triangulate::signedArea(a, b, point, direction) >= 0 &&
                triangulate::signedArea(b, c, point, direction) >= 0)
                return false;
        }

        return true;
    }

    template <typename T = Point>
    int getBiggestEar(const std::vector<T>& polygon, const T& normal)
    {
        const auto n = triangulate::sizePolygon(polygon);

        if (n < 3 || n - 1 > static_cast<size_t>((std::numeric_limits<int>::max)()))
            return -1;

        int index = -1;
        double maxArea = 0;

        for (size_t i = 0; i < n; ++i)
        {
            const auto& prev = polygon[i == 0 ? n - 1 : i - 1];
            const auto& next = polygon[triangulate::nextIndex(n, i)];

            const auto area = triangulate::signedArea(Vector(prev), Vector(polygon[i]), Vector(next), Vector(normal));

            if (area > maxArea && triangulate::isEar(i, polygon, normal))
            {
                index = static_cast<int>(i);
                maxArea = area;
            }
        }

        return index;
    }

    template <typename T = Point>
    int getOverlappingEar(const std::vector<T>& polygon, const T& normal)
    {
        const auto n = triangulate::sizePolygon(polygon);

        if (n < 3 || n - 1 > static_cast<size_t>((std::numeric_limits<int>::max)()))
            return -1;

        for (size_t i = 0; i < n; ++i)
        {
            const Vector prev(polygon[i == 0 ? n - 1 : i - 1]);
            const Vector item(polygon[i]);
            const Vector next(polygon[triangulate::nextIndex(n, i)]);

            const auto u = item - prev;
            if (triangulate::turn(prev, u, Vector(normal), next) == TurnDirection::NoTurn &&
                triangulate::dot(u, next - item) < 0)
                return static_cast<int>(i);
        }

        return -1;
    }

    template <typename P = Point, typename T = Triangle<P>>
    std::vector<T> fanTriangulation(std::vector<P>& polygon)
    {
        const auto n = triangulate::sizePolygon(polygon);

        if (n < 3)
            return {};

        std::vector<T> triangles;
        triangles.reserve(n - 2);

        for (size_t i = 1; i + 1 < n; ++i)
        {
            // A flat fan triangle needs a different diagonal to retain the boundary vertex.
            if (triangulate::triangleAreaSquared(polygon[0], polygon[i], polygon[i + 1]) == 0)
                return {};

            triangles.emplace_back(polygon[0], polygon[i], polygon[i + 1]);
        }

        return triangles;
    }

    template <typename P = Point, typename T = Triangle<P>>
    std::vector<T> cutTriangulation(std::vector<P>& polygon, const P& normal)
    {
        triangulate::makeOpenPolygon(polygon);

        if (polygon.size() < 3)
            return {};

        std::vector<T> triangles;
        triangles.reserve(polygon.size() - 2);

        triangulate::makeClockwiseOrientation(polygon, normal);

        while (polygon.size() >= 3)
        {
            const int index = triangulate::getBiggestEar(polygon, normal);

            if (index < 0)
            {
                const int overlap = triangulate::getOverlappingEar(polygon, normal);

                if (overlap < 0)
                    return {};

                // A retraced edge encloses no area.
                polygon.erase(polygon.begin() + overlap);
                triangulate::removeConsecutiveEqualItems(polygon);
                triangulate::makeOpenPolygon(polygon);
                continue;
            }

            const auto n = polygon.size();
            const auto i = static_cast<size_t>(index);

            triangles.emplace_back(polygon[i == 0 ? n - 1 : i - 1], polygon[i], polygon[triangulate::nextIndex(n, i)]);
            polygon.erase(polygon.begin() + index);
        }

        return triangles;
    }

    template <typename P = Point, typename T = Triangle<P>>
    std::vector<T> triangulate(const std::vector<P>& polygon)
    {
        std::vector<P> copy(polygon);
        triangulate::removeConsecutiveEqualItems(copy);
        triangulate::makeOpenPolygon(copy);

        if (copy.size() < 3)
            return {};

        if (copy.size() == 3)
            return triangulate::fanTriangulation<P, T>(copy);

        const auto normal = triangulate::normalPolygon(copy);

        if (triangulate::convex(copy, normal))
        {
            auto triangles = triangulate::fanTriangulation<P, T>(copy);

            if (!triangles.empty())
                return triangles;
        }

        return triangulate::cutTriangulation<P, T>(copy, normal);
    }
}

#endif // TRIANGULATE_POLYGON
