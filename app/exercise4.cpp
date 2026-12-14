#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../learnSPH/fluid_solver.h"
#include "../learnSPH/io.h"
#include "../learnSPH/simulation.h"

namespace
{
using Clock = std::chrono::steady_clock;

struct RunResult
{
	std::string assignment;
	learnSPH::PressureSolver solver = learnSPH::PressureSolver::PBF;
	double radius = 0.0;
	int iterations = 0;
	std::size_t particles = 0;
	std::size_t steps = 0;
	double simulated_seconds = 0.0;
	double runtime_seconds = 0.0;
	double minimum_dt = 0.0;
	double mean_dt = 0.0;
	double maximum_dt = 0.0;
	double mean_constraint_error = 0.0;
	double rms_constraint_error = 0.0;
	double maximum_constraint_error = 0.0;
	double density_standard_deviation_over_rest = 0.0;
	double maximum_speed = 0.0;
	double kinetic_energy = 0.0;
	double center_of_mass_height = 0.0;
	Eigen::Vector3d extent = Eigen::Vector3d::Zero();
	bool finite = true;
};

std::string frame_path(const std::filesystem::path& folder, const int frame)
{
	std::ostringstream stream;
	stream << "fluid_" << std::setfill('0') << std::setw(4) << frame << ".vtk";
	return (folder / stream.str()).string();
}

double choose_time_step(const learnSPH::FluidSimulation& simulation, const double remaining)
{
	const auto& config = simulation.config();
	if (!config.use_cfl) return std::min(config.time_step, remaining);
	return std::min(remaining, learnSPH::cfl_time_step(
		simulation.velocities(), config.particle_radius, config.cfl_factor,
		config.minimum_time_step, config.maximum_time_step));
}

RunResult run_case(
	const std::string& assignment,
	learnSPH::FluidConfig config,
	const double end_time,
	const std::filesystem::path& output_folder,
	const bool write_frames)
{
	learnSPH::FluidSimulation simulation(config);
	simulation.initialize_dam_break();
	if (write_frames) {
		std::filesystem::create_directories(output_folder);
		learnSPH::write_particles_to_vtk(frame_path(output_folder, 0), simulation.positions(),
			simulation.densities(), simulation.velocities());
		learnSPH::write_particles_to_vtk((output_folder / "boundary.vtk").string(),
			simulation.boundary_positions());
	}

	RunResult result;
	result.assignment = assignment;
	result.solver = config.solver;
	result.radius = config.particle_radius;
	result.iterations = config.pbf_iterations;
	result.particles = simulation.positions().size();
	result.minimum_dt = std::numeric_limits<double>::infinity();
	double dt_sum = 0.0;
	double mean_error_sum = 0.0;
	double rms_error_sum = 0.0;
	double density_deviation_sum = 0.0;
	int frame = 1;
	double next_frame_time = 1.0 / 30.0;
	const auto start = Clock::now();

	while (simulation.simulation_time() + 1e-12 < end_time) {
		const double dt = choose_time_step(simulation, end_time - simulation.simulation_time());
		const auto statistics = simulation.step(dt);
		++result.steps;
		dt_sum += dt;
		result.minimum_dt = std::min(result.minimum_dt, dt);
		result.maximum_dt = std::max(result.maximum_dt, dt);
		mean_error_sum += statistics.mean_constraint_error;
		rms_error_sum += statistics.rms_constraint_error;
		density_deviation_sum += statistics.density_standard_deviation / config.rest_density;
		result.maximum_constraint_error = std::max(
			result.maximum_constraint_error, statistics.maximum_constraint_error);
		result.maximum_speed = std::max(result.maximum_speed, statistics.maximum_speed);
		result.finite = result.finite && statistics.finite;

		if (write_frames && simulation.simulation_time() + 1e-12 >= next_frame_time) {
			learnSPH::write_particles_to_vtk(frame_path(output_folder, frame++),
				simulation.positions(), simulation.densities(), simulation.velocities());
			next_frame_time += 1.0 / 30.0;
		}
	}
	result.runtime_seconds = std::chrono::duration<double>(Clock::now() - start).count();
	result.simulated_seconds = simulation.simulation_time();
	result.mean_dt = result.steps == 0 ? 0.0 : dt_sum / result.steps;
	result.mean_constraint_error = result.steps == 0 ? 0.0 : mean_error_sum / result.steps;
	result.rms_constraint_error = result.steps == 0 ? 0.0 : rms_error_sum / result.steps;
	result.density_standard_deviation_over_rest = result.steps == 0 ? 0.0 :
		density_deviation_sum / result.steps;
	if (result.steps == 0) result.minimum_dt = 0.0;

	if (!simulation.positions().empty()) {
		Eigen::Vector3d minimum = simulation.positions().front();
		Eigen::Vector3d maximum = minimum;
		double height_sum = 0.0;
		double velocity_squared_sum = 0.0;
		for (std::size_t i = 0; i < simulation.positions().size(); ++i) {
			minimum = minimum.cwiseMin(simulation.positions()[i]);
			maximum = maximum.cwiseMax(simulation.positions()[i]);
			height_sum += simulation.positions()[i].z();
			velocity_squared_sum += simulation.velocities()[i].squaredNorm();
		}
		result.extent = maximum - minimum;
		result.center_of_mass_height = height_sum / simulation.positions().size();
		result.kinetic_energy = 0.5 * simulation.particle_mass() * velocity_squared_sum;
	}
	return result;
}

void write_csv(const std::filesystem::path& path, const std::vector<RunResult>& results)
{
	std::ofstream output(path);
	if (!output) throw std::runtime_error("Cannot create " + path.string());
	output << "assignment,solver,particle_radius,pbf_iterations,particles,steps,simulated_seconds,"
	          "runtime_seconds,min_dt,mean_dt,max_dt,mean_constraint_error,rms_constraint_error,"
	          "max_constraint_error,density_std_over_rest,max_speed,kinetic_energy,com_height,"
	          "extent_x,extent_y,extent_z,finite\n";
	output << std::setprecision(10);
	for (const auto& r : results) {
		output << r.assignment << ',' << learnSPH::to_string(r.solver) << ',' << r.radius << ','
		       << r.iterations << ',' << r.particles << ',' << r.steps << ',' << r.simulated_seconds
		       << ',' << r.runtime_seconds << ',' << r.minimum_dt << ',' << r.mean_dt << ','
		       << r.maximum_dt << ',' << r.mean_constraint_error << ',' << r.rms_constraint_error
		       << ',' << r.maximum_constraint_error << ',' << r.density_standard_deviation_over_rest
		       << ',' << r.maximum_speed << ',' << r.kinetic_energy << ','
		       << r.center_of_mass_height << ',' << r.extent.x() << ',' << r.extent.y() << ','
		       << r.extent.z() << ',' << (r.finite ? 1 : 0) << '\n';
	}
}

void print_result(const RunResult& r)
{
	std::cout << r.assignment << " | " << learnSPH::to_string(r.solver)
	          << " | r=" << r.radius << " | dt(mean)=" << r.mean_dt
	          << " | iter=" << r.iterations << " | N=" << r.particles
	          << " | runtime=" << std::fixed << std::setprecision(3) << r.runtime_seconds << "s"
	          << " | C+(rms/max)=" << std::scientific << r.rms_constraint_error << '/'
	          << r.maximum_constraint_error << " | finite=" << (r.finite ? "yes" : "NO") << '\n';
}
}

int main(int argc, char** argv)
{
	std::string selection = "all";
	bool quick = false;
	bool write_frames = true;
	double duration_override = -1.0;
	std::filesystem::path output = "output/exercise4";
	for (int i = 1; i < argc; ++i) {
		const std::string argument = argv[i];
		if (argument == "--quick") quick = true;
		else if (argument == "--no-frames") write_frames = false;
		else if (argument == "--assignment" && i + 1 < argc) selection = argv[++i];
		else if (argument == "--duration" && i + 1 < argc) duration_override = std::stod(argv[++i]);
		else if (argument == "--output" && i + 1 < argc) output = argv[++i];
		else if (argument == "--help") {
			std::cout << "Usage: learnSPH_exercise4 [--assignment a|b|c|all] [--quick] "
			             "[--duration seconds] [--no-frames] [--output folder]\n";
			return 0;
		} else {
			throw std::invalid_argument("Unknown argument: " + argument);
		}
	}
	if (selection != "a" && selection != "b" && selection != "c" && selection != "all") {
		throw std::invalid_argument("Assignment must be a, b, c or all.");
	}
	if (duration_override == 0.0) throw std::invalid_argument("Duration must be positive.");
	std::filesystem::create_directories(output);
	std::vector<RunResult> results;
	learnSPH::FluidConfig base;
	if (quick) base.particle_radius = 0.02; // Smoke test only; not an official run.

	if (selection == "a" || selection == "all") {
		auto config = base;
		config.solver = learnSPH::PressureSolver::PBF;
		config.pbf_iterations = 5;
		config.maximum_time_step = 0.001;
		config.cfl_factor = 1.0;
		const double duration = duration_override > 0.0 ? duration_override : (quick ? 0.02 : 0.50);
		const auto result = run_case("a", config, duration, output / "a_pbf_dambreak", write_frames);
		results.push_back(result); print_result(result);
	}

	if (selection == "b" || selection == "all") {
		for (const double dt : {0.0005, 0.001, 0.002, 0.004}) {
			for (const int iterations : {2, 5, 10}) {
				auto config = base;
				config.solver = learnSPH::PressureSolver::PBF;
				config.use_cfl = false;
				config.time_step = dt;
				config.pbf_iterations = iterations;
				const double duration = duration_override > 0.0 ? duration_override : (quick ? 0.01 : 0.10);
				const auto result = run_case("b", config, duration, {}, false);
				results.push_back(result); print_result(result);
			}
		}
	}

	if (selection == "c" || selection == "all") {
		const std::vector<double> radii = quick ? std::vector<double>{0.025, 0.02} :
			std::vector<double>{0.0075, 0.005, 0.004};
		for (const double radius : radii) {
			auto config = base;
			config.particle_radius = radius;
			config.solver = learnSPH::PressureSolver::PBF;
			config.pbf_iterations = 5;
			config.maximum_time_step = 0.001;
			const double duration = duration_override > 0.0 ? duration_override : (quick ? 0.01 : 0.50);
			const auto result = run_case("c_resolution", config, duration,
				output / ("c_pbf_r" + std::to_string(radius)), write_frames && !quick);
			results.push_back(result); print_result(result);
		}
		for (const auto solver : {learnSPH::PressureSolver::PBF, learnSPH::PressureSolver::WCSPH}) {
			auto config = base;
			config.solver = solver;
			config.use_cfl = false;
			config.time_step = solver == learnSPH::PressureSolver::PBF ? 0.001 : 0.0002;
			const double duration = duration_override > 0.0 ? duration_override : (quick ? 0.01 : 0.50);
			const auto result = run_case("c_compare", config, duration,
				output / ("c_compare_" + learnSPH::to_string(solver)), write_frames && !quick);
			results.push_back(result); print_result(result);
		}
	}

	write_csv(output / "exercise4_results.csv", results);
	std::cout << "Results: " << (output / "exercise4_results.csv") << '\n';
	return 0;
}
