#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include <Eigen/Dense>

namespace learnSPH
{
	enum class PressureSolver { PBF, WCSPH };

	struct FluidConfig
	{
		PressureSolver solver = PressureSolver::PBF;
		// Exercise 2/3 dam-break reference: r=5 mm and h=12 mm.
		double particle_radius = 0.005;
		double rest_density = 1000.0;
		double kinematic_viscosity = 0.01;
		double time_step = 0.001;
		double minimum_time_step = 0.00005;
		double maximum_time_step = 0.001;
		double cfl_factor = 1.0;
		bool use_cfl = true;
		int pbf_iterations = 5;
		double pbf_epsilon = 1e-4;
		double wc_sph_stiffness = 50000.0;
		Eigen::Vector3d gravity{0.0, 0.0, -9.81};
		Eigen::Vector3d domain_min{0.0, 0.0, 0.0};
		Eigen::Vector3d domain_max{0.8, 0.3, 0.6};
		Eigen::Vector3d dam_break_min{0.01, 0.01, 0.01};
		Eigen::Vector3d dam_break_max{0.26, 0.16, 0.51};
	};

	struct StepStatistics
	{
		double time_step = 0.0;
		double mean_density = 0.0;
		double minimum_density = 0.0;
		double maximum_density = 0.0;
		double density_standard_deviation = 0.0;
		double mean_constraint_error = 0.0;
		double rms_constraint_error = 0.0;
		double maximum_constraint_error = 0.0;
		double maximum_speed = 0.0;
		bool finite = true;
	};

	class FluidSimulation
	{
	public:
		explicit FluidSimulation(FluidConfig config);

		void initialize_dam_break();
		void initialize_scene(std::vector<Eigen::Vector3d> fluid_positions,
		                      std::vector<Eigen::Vector3d> boundary_positions,
		                      std::vector<Eigen::Vector3d> fluid_velocities = {});
		StepStatistics step(double requested_time_step = -1.0);

		const FluidConfig& config() const { return config_; }
		const std::vector<Eigen::Vector3d>& positions() const { return positions_; }
		const std::vector<Eigen::Vector3d>& velocities() const { return velocities_; }
		const std::vector<Eigen::Vector3d>& boundary_positions() const { return boundary_positions_; }
		const std::vector<double>& densities() const { return densities_; }
		double simulation_time() const { return simulation_time_; }
		double particle_mass() const { return particle_mass_; }

	private:
		FluidConfig config_;
		double spacing_ = 0.0;
		double smoothing_length_ = 0.0;
		double support_radius_ = 0.0;
		double particle_mass_ = 0.0;
		double simulation_time_ = 0.0;
		std::vector<Eigen::Vector3d> positions_;
		std::vector<Eigen::Vector3d> velocities_;
		std::vector<Eigen::Vector3d> boundary_positions_;
		std::vector<double> boundary_volumes_;
		std::vector<double> densities_;

		void sample_boundaries();
		void compute_boundary_volumes();
		void compute_densities();
		std::vector<Eigen::Vector3d> compute_non_pressure_accelerations() const;
		void pbf_step(double dt);
		void wcsph_step(double dt);
		void keep_inside_domain();
		StepStatistics statistics(double dt) const;
	};

	std::string to_string(PressureSolver solver);
}
