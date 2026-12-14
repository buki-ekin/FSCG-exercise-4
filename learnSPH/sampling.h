#pragma once
#include <vector>
#include <array>

#include <Eigen/Dense>

namespace learnSPH
{
	namespace sampling
	{
		void fluid_box(std::vector<Eigen::Vector3d>& particles, const Eigen::Vector3d &bottom, const Eigen::Vector3d& top, const double sampling_distance);
		// Samples cell centers in [bottom, top). Unlike the legacy fluid_box
		// helper, the requested extents produce a predictable particle count.
		void centered_fluid_box(std::vector<Eigen::Vector3d>& particles,
		                        const Eigen::Vector3d& bottom,
		                        const Eigen::Vector3d& top,
		                        double sampling_distance);
		void triangle_mesh(std::vector<Eigen::Vector3d>& particles, const std::vector<Eigen::Vector3d>& vertices, const std::vector<std::array<int, 3>>& triangles, const double sampling_distance);

		void _sample_triangle(std::vector<Eigen::Vector3d>& particles, const Eigen::Vector3d& a, const Eigen::Vector3d& b, const Eigen::Vector3d& c, const double sampling_distance);
		bool _point_on_triangle(const Eigen::Vector3d& a, const Eigen::Vector3d& b, const Eigen::Vector3d& c, const Eigen::Vector3d& n, const Eigen::Vector3d& p);
	}
}
