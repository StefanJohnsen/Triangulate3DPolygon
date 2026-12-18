#pragma once
/*
  TriangulatePolygon.h

  C++ Template Class for triangulate a 3D polygon

  Copyright (c) 2026 FalconCoding

  Author: Stefan Falk Johnsen
  Email: stefan.johnsen@outlook.com

  This software is released under the MIT License.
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

#ifndef TRIANGULATE_EPSILON
#define TRIANGULATE_EPSILON 1e-6f
#endif

namespace triangulate
{
    static constexpr float epsilon = TRIANGULATE_EPSILON;
	static constexpr float epsilon2 = epsilon * epsilon;

	static constexpr size_t invalidIndex = (std::numeric_limits<size_t>::max)();

	using iteratorPosition = std::vector<uint32_t>::iterator::difference_type;

	struct Point
	{
		Point() : x(0.0f), y(0.0f), z(0.0f) {}
		Point(const float& x, const float& y, const float& z) : x(x), y(y), z(z) {}
		float x;
		float y;
		float z;
	};

	inline bool equal(const double& a, const double& b, const float& eps)
	{
		return std::fabs(a - b) <= eps;
	}

	inline bool equal(const float& a, const float& b, const float& eps)
	{
		return std::fabs(a - b) <= eps;
	}

	inline bool equal(const double& a, const double& b)
	{
		return triangulate::equal(a, b, epsilon);
	}

	inline bool equal(const float& a, const float& b)
	{
		return triangulate::equal(a, b, epsilon);
	}

	inline bool zero(const double& f)
	{
		return triangulate::equal(f, 0);
	}

	inline bool zero(const float& f)
	{
		return triangulate::equal(f, 0.f);
	}

	inline bool unit(const double& f)
	{
		return triangulate::equal(f, 1);
	}

	inline bool unit(const float& f)
	{
		return triangulate::equal(f, 1.f);
	}

	inline double magnitude(const double& x, const double& y, const double& z)
	{
		return std::sqrt(x * x + y * y + z * z);
	}

	inline float magnitude(const float& x, const float& y, const float& z)
	{
		return std::sqrt(x * x + y * y + z * z);
	}

	inline double magnitude2(const double& x, const double& y, const double& z)
	{
		return x * x + y * y + z * z;
	}

	inline float magnitude2(const float& x, const float& y, const float& z)
	{
		return x * x + y * y + z * z;
	}

	template <typename T = Point>
	bool equal(const T& p, const T& q, const float& eps)
	{
		if (!triangulate::equal(p.x, q.x, eps)) return false;
		if (!triangulate::equal(p.y, q.y, eps)) return false;
		if (!triangulate::equal(p.z, q.z, eps)) return false;

		return true;
	}

	template <typename T = Point>
	bool equal(const T& p, const T& q)
	{
		if (!triangulate::equal(p.x, q.x)) return false;
		if (!triangulate::equal(p.y, q.y)) return false;
		if (!triangulate::equal(p.z, q.z)) return false;

		return true;
	}

	template <typename T = Point>
	bool zero(const T& p)
	{
		if (!triangulate::zero(p.x)) return false;
		if (!triangulate::zero(p.y)) return false;
		if (!triangulate::zero(p.z)) return false;

		return true;
	}

	template <typename T = Point>
	bool zero(const T& p, const float& tolerance)
	{
		if (!triangulate::equal(p.x, {}, tolerance)) return false;
		if (!triangulate::equal(p.y, {}, tolerance)) return false;
		if (!triangulate::equal(p.z, {}, tolerance)) return false;

		return true;
	}

	template <typename T>
	T add(const T& p, const T& q)
	{
		return { p.x + q.x, p.y + q.y, p.z + q.z };
	}

	template <typename T>
	T subtract(const T& p, const T& q)
	{
		return { p.x - q.x, p.y - q.y, p.z - q.z };
	}

	template <typename T>
	T multiply(const T& v, float factor)
	{
		return { v.x * factor, v.y * factor, v.z * factor };
	}

	template <typename T>
	T divide(const T& v, float factor)
	{
        if (factor == 0.f)
			throw std::runtime_error("Division by zero is not allowed.");

		return { v.x / factor, v.y / factor, v.z / factor };
	}

    template <typename T = Point>
    auto magnitude(const T& u)
    {
        return triangulate::magnitude(u.x, u.y, u.z);
    }

    template <typename T = Point>
    auto magnitude2(const T& u)
    {
        return triangulate::magnitude2(u.x, u.y, u.z);
    }

    template <typename T = Point>
    auto distance(const T& p, const T& q)
    {
        return triangulate::magnitude(triangulate::subtract(p, q));
    }

    template <typename T = Point>
    auto distance2(const T& p, const T& q)
    {
        return triangulate::magnitude2(triangulate::subtract(p, q));
    }

    template <typename T = Point>
    T normalize(const T& p)
    {
        const double x = p.x;
        const double y = p.y;
        const double z = p.z;

        const auto length = triangulate::magnitude(x, y, z);

        if (length == 0.0)
            return p;

        const auto invLength = 1.0 / length;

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

    template <typename T = Point>
    TurnDirection turn(const T& p, const T& u, const T& n, const T& q, float tolerance = epsilon)
    {
        const auto v = triangulate::subtract(q, p);
        const auto side = triangulate::dot(triangulate::cross(v, u), n);

        if (side == 0.0)
            return TurnDirection::NoTurn;

        if (tolerance > 0.f)
        {
            const auto limit2 = tolerance * tolerance * triangulate::dot(u, u);
            if (side * side <= limit2)
                return TurnDirection::NoTurn;
        }

        return side > 0.0 ? TurnDirection::Right : TurnDirection::Left;
    }

	template <typename T = Point>
	size_t sizePolygon(const std::vector<T>& polygon)
	{
		const auto n = polygon.size();

		if (n < 2) return 0;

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
    T fastApproxNormalPolygon(const std::vector<T>& polygon, const T& area = {0.f, 0.f, 0.f})
    {
        const auto n = polygon.size();

        if (n < 3)
            return {0.0f, 0.0f, 1.0f};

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
                    return triangulate::dot(direction, area) < 0.0 ? triangulate::multiply(direction, -1.f) : direction;
                }
            }
        }

        return {0.0f, 0.0f, 1.0f};
    }

	// The cross product is taken from the corner opposite the shortest side,
	// which keeps the precision on a skinny triangle
	template <typename T = Point>
	T triangleAreaVector(const T& p0, const T& p1, const T& p2)
	{
		const auto u0 = triangulate::subtract(p0, p2);
		const auto u1 = triangulate::subtract(p1, p0);
		const auto u2 = triangulate::subtract(p2, p1);

		const auto s01 = triangulate::magnitude2(u1);
		const auto s12 = triangulate::magnitude2(u2);
		const auto s20 = triangulate::magnitude2(u0);

		if (s01 <= s12 && s01 <= s20)
			return triangulate::cross(u2, u0);
		if (s12 <= s01 && s12 <= s20)
			return triangulate::cross(u0, u1);

		return triangulate::cross(u1, u2);
	}

	// Newell's method, summed in double so that coordinates far from the origin keep their precision
	template <typename T = Point>
	T polygonAreaVector(const std::vector<T>& polygon)
	{
		const auto n = triangulate::sizePolygon(polygon);

        if (n < 3)
            return {0.f, 0.f, 0.f};

		double ax(0.0), ay(0.0), az(0.0);

		for (size_t i = 0; i < n; i++)
		{
			const auto& item = polygon[i];
			const auto& next = polygon[triangulate::nextIndex(n, i)];

			ax += (static_cast<double>(next.y) - item.y) * (static_cast<double>(next.z) + item.z);
			ay += (static_cast<double>(next.z) - item.z) * (static_cast<double>(next.x) + item.x);
			az += (static_cast<double>(next.x) - item.x) * (static_cast<double>(next.y) + item.y);
		}

        const T area = {static_cast<decltype(T::x)>(ax), static_cast<decltype(T::y)>(ay),
                        static_cast<decltype(T::z)>(az)};

		if (n == 3)
		{
			const auto temp = triangulate::triangleAreaVector(polygon[0], polygon[1], polygon[2]);

			return triangulate::dot(temp, area) < 0.0 ? triangulate::multiply(temp, -1.f) : temp;
		}

		return area;
	}

	template <typename T = Point>
	T normalPolygon(const std::vector<T>& polygon)
	{
		const auto area = triangulate::polygonAreaVector(polygon);

        if (triangulate::dot(area, area) <= epsilon2 * epsilon2)
            return triangulate::fastApproxNormalPolygon(polygon, area);

		return triangulate::normalize(area);
	}

    // A vector at right angles to the normal
    template <typename T = Point>
    T orthogonal(const T& normal)
    {
        const T x = {1.f, 0.f, 0.f};
        const T y = {0.f, 1.f, 0.f};

        if (normal.x == 0.f && normal.y == 0.f)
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

	template <typename T = Point>
	struct Triangle
	{
		Triangle(const T& p0, const T& p1, const T& p2) : p0(p0), p1(p1), p2(p2) {}
		Triangle(const Triangle& t) : p0(t.p0), p1(t.p1), p2(t.p2) {}

		T p0, p1, p2;
	};

    // Convert before subtraction to preserve small offsets along long edges.
    struct Vector
    {
        Vector() : x(0.0), y(0.0), z(0.0) {}
        Vector(double x, double y, double z) : x(x), y(y), z(z) {}

        template <typename T>
        explicit Vector(const T& p) : x(p.x), y(p.y), z(p.z) {}

        Vector operator-(const Vector& other) const
        {
            return triangulate::subtract(*this, other);
        }

        double x, y, z;
    };

    template <typename T = Point>
    float triangleAreaSquared(const T& a, const T& b, const T& c)
    {
        const auto area = triangulate::triangleAreaVector(Vector(a), Vector(b), Vector(c));
        return static_cast<float>(triangulate::dot(area, area) / 4.0);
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
