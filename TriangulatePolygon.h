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
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <ranges>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <limits>
#include <iterator>
#include <utility>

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
	float magnitude(const T& u)
	{
		return triangulate::magnitude(u.x, u.y, u.z);
	}

	template <typename T = Point>
	float magnitude2(const T& u)
	{
		return triangulate::magnitude2(u.x, u.y, u.z);
	}

	template <typename T = Point>
	float distance(const T& p, const T& q)
	{
		return triangulate::magnitude(triangulate::subtract(p, q));
	}

	template <typename T = Point>
	float distance2(const T& p, const T& q)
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
    TurnDirection turn(const T& p, const T& u, const T& n, const T& q)
    {
        const auto v = triangulate::subtract(q, p);
        const auto dot = triangulate::dot(triangulate::cross(v, u), n);

        if (dot * dot <= epsilon2 * triangulate::dot(u, u))
            return TurnDirection::NoTurn;

        return dot > 0.0 ? TurnDirection::Right : TurnDirection::Left;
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
    T fastApproxNormalPolygon(const std::vector<T>& polygon, const T& area = {})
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
			return {};

		double ax(0.0), ay(0.0), az(0.0);

		for (size_t i = 0; i < n; i++)
		{
			const auto& item = polygon[i];
			const auto& next = polygon[triangulate::nextIndex(n, i)];

			ax += (static_cast<double>(next.y) - item.y) * (static_cast<double>(next.z) + item.z);
			ay += (static_cast<double>(next.z) - item.z) * (static_cast<double>(next.x) + item.x);
			az += (static_cast<double>(next.x) - item.x) * (static_cast<double>(next.y) + item.y);
		}

		const T area = {static_cast<float>(ax), static_cast<float>(ay), static_cast<float>(az)};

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

		return std::abs(normal.x) < std::abs(normal.y) ? unify::cross(normal, x) : unify::cross(normal, y);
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

    template <typename T = Point>
    float triangleAreaSquared(const T& a, const T& b, const T& c)
    {
        const auto area = triangulate::triangleAreaVector(a, b, c);
        return static_cast<float>(triangulate::dot(area, area) / 4.0);
    }

	template <typename T = Point>
	bool convex(const std::vector<T>& polygon, const T& normal)
	{
		const auto n = sizePolygon(polygon);

		if( n < 3 ) return false;

		if( n == 3 ) return true;

		auto polygonTurn = TurnDirection::NoTurn;

		for( size_t index = 0; index < n; index++ )
		{
			const auto& prev = polygon[(index - 1 + n) % n];
			const auto& item = polygon[index % n];
			const auto& next = polygon[(index + 1) % n];

			const T v = subtract(item, prev);

			const auto u = normalize(v);

			const auto itemTurn = turn(prev, u, normal, next);

			if( itemTurn == TurnDirection::NoTurn )
				continue;

			if( polygonTurn == TurnDirection::NoTurn )
				polygonTurn = itemTurn;

			if( polygonTurn != itemTurn )
				return false;
		}

		return true;
	}

	template <typename T = Point>
	bool pointInsideOrEdgeTriangle(const T& a, const T& b, const T& c, const T& p, bool& edge)
	{
		static double zero = std::numeric_limits<double>::epsilon();

		// Initialize edge to false
		edge = false;

		// Vectors from point p to vertices of the triangle
		const T v0 = subtract(c, a);
		const T v1 = subtract(b, a);
		const T v2 = subtract(p, a);

		const auto dot00 = dot(v0, v0);
		const auto dot01 = dot(v0, v1);
		const auto dot02 = dot(v0, v2);
		const auto dot11 = dot(v1, v1);
		const auto dot12 = dot(v1, v2);

		// Check for degenerate triangle
		const auto denom = dot00 * dot11 - dot01 * dot01;

		if( std::abs(denom) < zero )
		{
			// The triangle is degenerate (i.e., has no area)
			return false;
		}

		// Compute barycentric coordinates
		const auto invDenom = 1.0 / denom;

		const auto u = (dot11 * dot02 - dot01 * dot12) * invDenom;
		const auto v = (dot00 * dot12 - dot01 * dot02) * invDenom;

		// Check for edge condition
		if( std::abs(u) < zero || std::abs(v) < zero || std::abs(u + v - 1) < zero )
			edge = true;

		// Check if point is inside the triangle (including edges)
		return (u >= 0.0) && (v >= 0.0) && (u + v < 1.0);
	}

	template <typename T = Point>
	void removeConsecutiveEqualItems(std::vector<T>& polygon)
	{
		if (sizePolygon(polygon) < 2) return;

	        auto new_end = std::unique(polygon.begin(), polygon.end(), [](const T& a, const T& b) {
	            return equal(a, b);
	            });
	
	        polygon.erase(new_end, polygon.end());
	}

    //-------------------------------------------------------------------------------------------------------

	template <typename T = Point>
	bool isEar(const size_t index, const std::vector<T>& polygon, const T& normal)
	{
		const auto n = sizePolygon(polygon);

		if( n < 3 ) return false;

		if( n == 3 ) return true;

		bool edge(false);

		const auto prevIndex = (index - 1 + n) % n;
		const auto itemIndex = index % n;
		const auto nextIndex = (index + 1) % n;

		const auto& prev = polygon[prevIndex];
		const auto& item = polygon[itemIndex];
		const auto& next = polygon[nextIndex];

		const T v = subtract(item, prev);

		const auto u = normalize(v);

		if( turn(prev, u, normal, next) != TurnDirection::Right )
			return false;

		for( size_t i = 0; i < n; i++ )
		{
			if( i == prevIndex ) continue;
			if( i == itemIndex ) continue;
			if( i == nextIndex ) continue;

			const auto& point = polygon[i];

			// A point that coincides with a corner of the triangle does not block the ear.
			// A polygon unified with its holes has such points at both ends of every bridge.
			if( equal(point, prev) || equal(point, item) || equal(point, next) ) continue;

			if( pointInsideOrEdgeTriangle(prev, item, next, point, edge) )
				return false;
		}

		return true;
	}

	template <typename T = Point>
	int getBiggestEar(const std::vector<T>& polygon, const T& normal)
	{
		const auto n = sizePolygon(polygon);

		if( n == 3 ) return 0;

		if( n == 0 ) return -1;

		int maxIndex(-1);

		double maxArea(std::numeric_limits<double>::min());

		for( size_t index = 0; index < n; index++ )
		{
			if( isEar(index, polygon, normal) )
			{
				const auto& prev = polygon[(index - 1 + n) % n];
				const auto& item = polygon[index % n];
				const auto& next = polygon[(index + 1) % n];

				const auto area = triangleAreaSquared(prev, item, next);

				if( area > maxArea )
				{
					maxIndex = static_cast<int>(index);

					maxArea = area;
				}
			}
		}

		return maxIndex;
	}

	template <typename T = Point>
	int getOverlappingEar(const std::vector<T>& polygon, const T& normal)
	{
		const auto n = sizePolygon(polygon);

		if( n == 3 ) return 0;

		if( n == 0 ) return -1;

		for( size_t index = 0; index < n; index++ )
		{
			const auto& prev = polygon[(index - 1 + n) % n];
			const auto& item = polygon[index % n];
			const auto& next = polygon[(index + 1) % n];

			const T v_prev = subtract(item, prev);

			const auto n_prev = normalize(v_prev);

			if( turn(prev, n_prev, normal, next) != TurnDirection::NoTurn )
				continue;

			const T v_next = subtract(next, item);

			const auto n_next = normalize(v_next);

			if( dot(n_prev, n_next) < 0.0 ) //Opposite direction -> ear
				return static_cast<int>(index);
		}

		return -1;
	}

	//-------------------------------------------------------------------------------------------------------

	template <typename P = Point, typename T = Triangle<P>>
	std::vector<T> fanTriangulation(std::vector<P>& polygon)
	{
		std::vector<T> triangles;

		const auto n = sizePolygon(polygon);

		if( n < 3 ) return {};

		for( size_t index = 1; index < n - 1; ++index )
			triangles.emplace_back(polygon[0], polygon[index], polygon[index + 1]);

		return triangles;
	}

	template <typename P = Point, typename T = Triangle<P>>
	std::vector<T> cutTriangulation(std::vector<P>& polygon, const P& normal)
	{
		std::vector<T> triangles;

		makeClockwiseOrientation(polygon, normal);

		while( !polygon.empty() )
		{
			int index = getBiggestEar(polygon, normal);

			if( index == -1 )
				index = getOverlappingEar(polygon, normal);

			if( index < 0 )
				return {};

			const auto n = sizePolygon(polygon);
			const auto i = static_cast<size_t>(index);

			const auto& prev = polygon[(i - 1 + n) % n];
			const auto& item = polygon[i % n];
			const auto& next = polygon[(i + 1) % n];

			triangles.emplace_back(prev, item, next);

			polygon.erase(polygon.begin() + index);

			if( polygon.size() < 3 ) break;
		}

		return polygon.size() == 2 ? triangles : std::vector<T>();
	}

	template <typename P = Point, typename T = Triangle<P>>
	std::vector<T> triangulate(const std::vector<P>& polygon)
	{
		std::vector<P> copy(polygon);

		triangulate::removeConsecutiveEqualItems(copy);
        triangulate::makeOpenPolygon(copy);

		if( copy.size() < 3 ) return {};

		if( copy.size() == 3 )
		{
			std::vector<T> triangle;

			triangle.emplace_back(copy[0], copy[1], copy[2]);

			return triangle;
		}

		const auto normal = triangulate::normalPolygon(copy);

		return convex<P>(copy, normal) ? fanTriangulation<P, T>(copy) : cutTriangulation<P, T>(copy, normal);
	}
}

#endif // TRIANGULATE_POLYGON
