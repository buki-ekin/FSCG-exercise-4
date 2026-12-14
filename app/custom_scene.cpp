#include <array>
#include <cmath>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../learnSPH/fluid_solver.h"
#include "../learnSPH/io.h"
#include "../learnSPH/sampling.h"
#include "../learnSPH/simulation.h"

namespace
{
struct Box { Eigen::Vector3d minimum, maximum; };

std::string frame_path(const std::filesystem::path& folder, const int frame)
{
	std::ostringstream stream;
	stream << "fluid_" << std::setfill('0') << std::setw(4) << frame << ".vtk";
	return (folder / stream.str()).string();
}

std::vector<Eigen::Vector3d> remove_near_duplicates(
	const std::vector<Eigen::Vector3d>& input, const double tolerance)
{
	std::set<std::array<long long, 3>> occupied;
	std::vector<Eigen::Vector3d> result;
	result.reserve(input.size());
	for (const auto& point : input) {
		const std::array<long long, 3> key{
			std::llround(point.x() / tolerance), std::llround(point.y() / tolerance),
			std::llround(point.z() / tolerance)};
		if (occupied.insert(key).second) result.push_back(point);
	}
	return result;
}
}

int main(int argc, char** argv)
{
	if (argc != 11 && argc != 17) {
		std::cerr << "Usage: learnSPH_custom_scene boundary.obj output duration radius "
		             "xmin ymin zmin xmax ymax zmax [xmin2 ymin2 zmin2 xmax2 ymax2 zmax2]\n";
		return 1;
	}
	const std::string mesh_path = argv[1];
	const std::filesystem::path output = argv[2];
	const double duration = std::stod(argv[3]);
	const double radius = std::stod(argv[4]);
	if (!(duration > 0.0) || !(radius > 0.0)) throw std::invalid_argument("Duration and radius must be positive.");

	std::vector<Box> boxes;
	for (int start = 5; start < argc; start += 6) {
		Box box{{std::stod(argv[start]), std::stod(argv[start + 1]), std::stod(argv[start + 2])},
		        {std::stod(argv[start + 3]), std::stod(argv[start + 4]), std::stod(argv[start + 5])}};
		if ((box.maximum.array() <= box.minimum.array()).any()) throw std::invalid_argument("Invalid fluid box.");
		boxes.push_back(box);
	}

	const auto meshes = learnSPH::read_tri_meshes_from_obj(mesh_path);
	std::vector<Eigen::Vector3d> sampled_boundary;
	Eigen::Vector3d minimum = boxes.front().minimum;
	Eigen::Vector3d maximum = boxes.front().maximum;
	for (const auto& mesh : meshes) {
		learnSPH::sampling::triangle_mesh(sampled_boundary, mesh.vertices, mesh.triangles, 2.0 * radius);
		for (const auto& vertex : mesh.vertices) {
			minimum = minimum.cwiseMin(vertex);
			maximum = maximum.cwiseMax(vertex);
		}
	}
	auto boundary = remove_near_duplicates(sampled_boundary, 0.25 * radius);
	if (boundary.empty()) throw std::runtime_error("The OBJ produced no boundary particles.");

	std::vector<Eigen::Vector3d> fluid;
	for (const auto& box : boxes) {
		learnSPH::sampling::centered_fluid_box(fluid, box.minimum, box.maximum, 2.0 * radius);
		minimum = minimum.cwiseMin(box.minimum);
		maximum = maximum.cwiseMax(box.maximum);
	}
	if (fluid.empty()) throw std::runtime_error("The inlet boxes produced no fluid particles.");

	learnSPH::FluidConfig config;
	config.particle_radius = radius;
	config.solver = learnSPH::PressureSolver::PBF;
	config.pbf_iterations = 5;
	config.maximum_time_step = 0.001;
	config.domain_min = minimum - Eigen::Vector3d::Constant(2.0 * radius);
	config.domain_max = maximum + Eigen::Vector3d::Constant(2.0 * radius);
	learnSPH::FluidSimulation simulation(config);
	simulation.initialize_scene(std::move(fluid), std::move(boundary));

	std::filesystem::create_directories(output);
	learnSPH::write_particles_to_vtk((output / "boundary.vtk").string(), simulation.boundary_positions());
	learnSPH::write_particles_to_vtk(frame_path(output, 0), simulation.positions(), simulation.densities(), simulation.velocities());
	int frame = 1;
	double next_frame_time = 1.0 / 30.0;
	while (simulation.simulation_time() + 1e-12 < duration) {
		const double remaining = duration - simulation.simulation_time();
		const double dt = std::min(remaining, learnSPH::cfl_time_step(
			simulation.velocities(), radius, config.cfl_factor,
			config.minimum_time_step, config.maximum_time_step));
		const auto statistics = simulation.step(dt);
		if (!statistics.finite) throw std::runtime_error("Simulation produced a non-finite value.");
		if (simulation.simulation_time() + 1e-12 >= next_frame_time) {
			learnSPH::write_particles_to_vtk(frame_path(output, frame++), simulation.positions(),
				simulation.densities(), simulation.velocities());
			next_frame_time += 1.0 / 30.0;
		}
	}
	std::cout << "Finished " << simulation.positions().size() << " fluid particles and "
	          << simulation.boundary_positions().size() << " boundary particles.\n";
	return 0;
}
