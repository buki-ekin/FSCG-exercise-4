#include "fluid_solver.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

#include "kernel.h"
#include "sampling.h"
#include "simulation.h"

namespace
{
struct Cell
{
	int x, y, z;
	bool operator==(const Cell& other) const { return x == other.x && y == other.y && z == other.z; }
};

struct CellHash
{
	std::size_t operator()(const Cell& c) const
	{
		std::size_t h = static_cast<std::size_t>(c.x) * 73856093u;
		h ^= static_cast<std::size_t>(c.y) * 19349663u;
		h ^= static_cast<std::size_t>(c.z) * 83492791u;
		return h;
	}
};

class SpatialHash
{
public:
	SpatialHash(const std::vector<Eigen::Vector3d>& points, const double cell_size)
		: points_(points), cell_size_(cell_size)
	{
		for (std::size_t i = 0; i < points.size(); ++i) {
			cells_[cell(points[i])].push_back(static_cast<unsigned int>(i));
		}
	}

	template<class Function>
	void for_each(const Eigen::Vector3d& p, Function&& function) const
	{
		const Cell center = cell(p);
		for (int x = center.x - 1; x <= center.x + 1; ++x) {
			for (int y = center.y - 1; y <= center.y + 1; ++y) {
				for (int z = center.z - 1; z <= center.z + 1; ++z) {
					const auto found = cells_.find({x, y, z});
					if (found == cells_.end()) continue;
					for (const unsigned int index : found->second) function(index);
				}
			}
		}
	}

private:
	Cell cell(const Eigen::Vector3d& p) const
	{
		return {static_cast<int>(std::floor(p.x() / cell_size_)),
		        static_cast<int>(std::floor(p.y() / cell_size_)),
		        static_cast<int>(std::floor(p.z() / cell_size_))};
	}

	const std::vector<Eigen::Vector3d>& points_;
	double cell_size_;
	std::unordered_map<Cell, std::vector<unsigned int>, CellHash> cells_;
};

std::int64_t lattice_key(const int i, const int j, const int k)
{
	return (static_cast<std::int64_t>(i) << 42) ^
	       (static_cast<std::int64_t>(j) << 21) ^ static_cast<std::int64_t>(k);
}
}

learnSPH::FluidSimulation::FluidSimulation(FluidConfig config)
	: config_(std::move(config))
{
	if (!(config_.particle_radius > 0.0) || !(config_.rest_density > 0.0) ||
	    config_.pbf_iterations < 1 || !(config_.maximum_time_step > 0.0) ||
	    (config_.domain_max.array() <= config_.domain_min.array()).any()) {
		throw std::invalid_argument("Invalid fluid simulation configuration.");
	}
	spacing_ = 2.0 * config_.particle_radius;
	smoothing_length_ = 2.4 * config_.particle_radius;
	support_radius_ = 2.0 * smoothing_length_;
	particle_mass_ = config_.rest_density * spacing_ * spacing_ * spacing_;
}

void learnSPH::FluidSimulation::initialize_dam_break()
{
	positions_.clear();
	velocities_.clear();
	boundary_positions_.clear();
	boundary_volumes_.clear();
	densities_.clear();
	simulation_time_ = 0.0;

	if ((config_.dam_break_min.array() < config_.domain_min.array()).any() ||
	    (config_.dam_break_max.array() > config_.domain_max.array()).any() ||
	    (config_.dam_break_max.array() <= config_.dam_break_min.array()).any()) {
		throw std::invalid_argument("Dam-break block must be inside the simulation domain.");
	}
	sampling::centered_fluid_box(
		positions_, config_.dam_break_min, config_.dam_break_max, spacing_);
	velocities_.assign(positions_.size(), Eigen::Vector3d::Zero());
	densities_.assign(positions_.size(), config_.rest_density);
	sample_boundaries();
	compute_boundary_volumes();
	compute_densities();
}

void learnSPH::FluidSimulation::initialize_scene(
	std::vector<Eigen::Vector3d> fluid_positions,
	std::vector<Eigen::Vector3d> boundary_positions,
	std::vector<Eigen::Vector3d> fluid_velocities)
{
	if (fluid_positions.empty() || boundary_positions.empty()) {
		throw std::invalid_argument("A custom scene needs fluid and boundary particles.");
	}
	if (!fluid_velocities.empty() && fluid_velocities.size() != fluid_positions.size()) {
		throw std::invalid_argument("Custom scene velocity and position counts must match.");
	}
	positions_ = std::move(fluid_positions);
	boundary_positions_ = std::move(boundary_positions);
	velocities_ = std::move(fluid_velocities);
	if (velocities_.empty()) {
		velocities_.assign(positions_.size(), Eigen::Vector3d::Zero());
	}
	boundary_volumes_.clear();
	densities_.assign(positions_.size(), config_.rest_density);
	simulation_time_ = 0.0;
	compute_boundary_volumes();
	compute_densities();
}

void learnSPH::FluidSimulation::sample_boundaries()
{
	const Eigen::Vector3d extent = config_.domain_max - config_.domain_min;
	const int nx = static_cast<int>(std::ceil(extent.x() / spacing_));
	const int ny = static_cast<int>(std::ceil(extent.y() / spacing_));
	const int nz = static_cast<int>(std::ceil(extent.z() / spacing_));
	std::unordered_set<std::int64_t> used;
	auto add = [&](const int i, const int j, const int k) {
		if (!used.insert(lattice_key(i, j, k)).second) return;
		const Eigen::Vector3d alpha(
			nx == 0 ? 0.0 : static_cast<double>(i) / nx,
			ny == 0 ? 0.0 : static_cast<double>(j) / ny,
			nz == 0 ? 0.0 : static_cast<double>(k) / nz);
		boundary_positions_.push_back(config_.domain_min + alpha.cwiseProduct(extent));
	};
	for (int i = 0; i <= nx; ++i) for (int j = 0; j <= ny; ++j) {
		add(i, j, 0); add(i, j, nz);
	}
	for (int i = 0; i <= nx; ++i) for (int k = 0; k <= nz; ++k) {
		add(i, 0, k); add(i, ny, k);
	}
	for (int j = 0; j <= ny; ++j) for (int k = 0; k <= nz; ++k) {
		add(0, j, k); add(nx, j, k);
	}
}

void learnSPH::FluidSimulation::compute_boundary_volumes()
{
	const kernel::CubicSplineKernel sph_kernel(smoothing_length_);
	const SpatialHash boundary_hash(boundary_positions_, support_radius_);
	boundary_volumes_.resize(boundary_positions_.size());
	for (std::size_t i = 0; i < boundary_positions_.size(); ++i) {
		double kernel_sum = 0.0;
		boundary_hash.for_each(boundary_positions_[i], [&](const unsigned int j) {
			const Eigen::Vector3d difference = boundary_positions_[i] - boundary_positions_[j];
			if (difference.squaredNorm() < support_radius_ * support_radius_) {
				kernel_sum += sph_kernel.value(difference);
			}
		});
		boundary_volumes_[i] = kernel_sum > 0.0 ? 1.0 / kernel_sum : spacing_ * spacing_ * spacing_;
	}
}

void learnSPH::FluidSimulation::compute_densities()
{
	const kernel::CubicSplineKernel sph_kernel(smoothing_length_);
	const SpatialHash fluid_hash(positions_, support_radius_);
	const SpatialHash boundary_hash(boundary_positions_, support_radius_);
	const double support_squared = support_radius_ * support_radius_;
	densities_.resize(positions_.size());
	for (std::size_t i = 0; i < positions_.size(); ++i) {
		double density = 0.0;
		fluid_hash.for_each(positions_[i], [&](const unsigned int j) {
			const Eigen::Vector3d difference = positions_[i] - positions_[j];
			if (difference.squaredNorm() < support_squared) density += particle_mass_ * sph_kernel.value(difference);
		});
		boundary_hash.for_each(positions_[i], [&](const unsigned int j) {
			const Eigen::Vector3d difference = positions_[i] - boundary_positions_[j];
			if (difference.squaredNorm() < support_squared) density += config_.rest_density * boundary_volumes_[j] * sph_kernel.value(difference);
		});
		densities_[i] = density;
	}
}

std::vector<Eigen::Vector3d> learnSPH::FluidSimulation::compute_non_pressure_accelerations() const
{
	std::vector<Eigen::Vector3d> accelerations(positions_.size(), config_.gravity);
	if (config_.kinematic_viscosity == 0.0) return accelerations;
	const kernel::CubicSplineKernel sph_kernel(smoothing_length_);
	const SpatialHash fluid_hash(positions_, support_radius_);
	const double support_squared = support_radius_ * support_radius_;
	for (std::size_t i = 0; i < positions_.size(); ++i) {
		const double density_i = std::max(densities_[i], 0.1 * config_.rest_density);
		const double momentum_correction = config_.rest_density / density_i;
		fluid_hash.for_each(positions_[i], [&](const unsigned int j) {
			if (i == j) return;
			const Eigen::Vector3d xij = positions_[i] - positions_[j];
			const double r2 = xij.squaredNorm();
			if (r2 >= support_squared || r2 == 0.0) return;
			const Eigen::Vector3d gradient = sph_kernel.gradient(xij);
			// Presentation 5: use constant dynamic viscosity mu=rho_0*nu.
			// The rho_0/rho_i factor makes pair forces equal and opposite.
			const double factor = momentum_correction * 2.0 * config_.kinematic_viscosity * particle_mass_ /
				std::max(densities_[j], 0.1 * config_.rest_density) *
				xij.dot(gradient) / (r2 + 0.01 * smoothing_length_ * smoothing_length_);
			accelerations[i] += factor * (velocities_[i] - velocities_[j]);
		});
	}
	return accelerations;
}

void learnSPH::FluidSimulation::pbf_step(const double dt)
{
	compute_densities();
	const auto accelerations = compute_non_pressure_accelerations();
	const std::vector<Eigen::Vector3d> old_positions = positions_;
	for (std::size_t i = 0; i < positions_.size(); ++i) {
		velocities_[i] += dt * accelerations[i];
		positions_[i] += dt * velocities_[i];
	}
	keep_inside_domain();

	const kernel::CubicSplineKernel sph_kernel(smoothing_length_);
	const SpatialHash boundary_hash(boundary_positions_, support_radius_);
	const double support_squared = support_radius_ * support_radius_;
	std::vector<double> lambdas(positions_.size());
	std::vector<Eigen::Vector3d> corrections(positions_.size());
	std::vector<std::vector<unsigned int>> fluid_neighbors(positions_.size());
	std::vector<std::vector<unsigned int>> boundary_neighbors(positions_.size());
	{
		// The course algorithm and the PBF paper rebuild neighborhoods once
		// after the preview step, then only re-evaluate distances per iteration.
		const SpatialHash fluid_hash(positions_, support_radius_);
		for (std::size_t i = 0; i < positions_.size(); ++i) {
			fluid_hash.for_each(positions_[i], [&](const unsigned int j) {
				if ((positions_[i] - positions_[j]).squaredNorm() < support_squared) {
					fluid_neighbors[i].push_back(j);
				}
			});
			boundary_hash.for_each(positions_[i], [&](const unsigned int j) {
				if ((positions_[i] - boundary_positions_[j]).squaredNorm() < support_squared) {
					boundary_neighbors[i].push_back(j);
				}
			});
		}
	}

	for (int iteration = 0; iteration < config_.pbf_iterations; ++iteration) {
		for (std::size_t i = 0; i < positions_.size(); ++i) {
			double density = 0.0;
			double gradient_sum_squared = 0.0;
			Eigen::Vector3d gradient_i = Eigen::Vector3d::Zero();
			for (const unsigned int j : fluid_neighbors[i]) {
				const Eigen::Vector3d xij = positions_[i] - positions_[j];
				if (xij.squaredNorm() >= support_squared) continue;
				density += particle_mass_ * sph_kernel.value(xij);
				if (i == j) continue;
				const Eigen::Vector3d g = sph_kernel.gradient(xij);
				gradient_i += (particle_mass_ / config_.rest_density) * g;
				gradient_sum_squared += (particle_mass_ / (config_.rest_density * config_.rest_density)) * g.squaredNorm();
			}
			for (const unsigned int j : boundary_neighbors[i]) {
				const Eigen::Vector3d xij = positions_[i] - boundary_positions_[j];
				if (xij.squaredNorm() >= support_squared) continue;
				density += config_.rest_density * boundary_volumes_[j] * sph_kernel.value(xij);
				gradient_i += boundary_volumes_[j] * sph_kernel.gradient(xij);
			}
			densities_[i] = density;
			const double constraint = std::max(density / config_.rest_density - 1.0, 0.0);
			const double s_i = gradient_i.squaredNorm() / particle_mass_ + gradient_sum_squared;
			lambdas[i] = constraint > 0.0 ? -constraint / (s_i + config_.pbf_epsilon) : 0.0;
		}

		for (std::size_t i = 0; i < positions_.size(); ++i) {
			Eigen::Vector3d correction = Eigen::Vector3d::Zero();
			for (const unsigned int j : fluid_neighbors[i]) {
				if (i == j) continue;
				const Eigen::Vector3d xij = positions_[i] - positions_[j];
				if (xij.squaredNorm() < support_squared) {
					correction += ((lambdas[i] + lambdas[j]) / config_.rest_density) * sph_kernel.gradient(xij);
				}
			}
			for (const unsigned int j : boundary_neighbors[i]) {
				const Eigen::Vector3d xij = positions_[i] - boundary_positions_[j];
				if (xij.squaredNorm() < support_squared) {
					correction += (boundary_volumes_[j] * lambdas[i] / particle_mass_) * sph_kernel.gradient(xij);
				}
			}
			corrections[i] = correction;
		}
		for (std::size_t i = 0; i < positions_.size(); ++i) positions_[i] += corrections[i];
		keep_inside_domain();
	}

	for (std::size_t i = 0; i < positions_.size(); ++i) velocities_[i] = (positions_[i] - old_positions[i]) / dt;
	compute_densities();
}

void learnSPH::FluidSimulation::wcsph_step(const double dt)
{
	compute_densities();
	auto accelerations = compute_non_pressure_accelerations();
	const kernel::CubicSplineKernel sph_kernel(smoothing_length_);
	const SpatialHash fluid_hash(positions_, support_radius_);
	const SpatialHash boundary_hash(boundary_positions_, support_radius_);
	const double support_squared = support_radius_ * support_radius_;
	std::vector<double> pressures(positions_.size());
	for (std::size_t i = 0; i < positions_.size(); ++i) {
		pressures[i] = config_.wc_sph_stiffness * std::max(densities_[i] / config_.rest_density - 1.0, 0.0);
	}
	for (std::size_t i = 0; i < positions_.size(); ++i) {
		fluid_hash.for_each(positions_[i], [&](const unsigned int j) {
			if (i == j) return;
			const Eigen::Vector3d xij = positions_[i] - positions_[j];
			if (xij.squaredNorm() >= support_squared) return;
			accelerations[i] -= particle_mass_ * (pressures[i] / (densities_[i] * densities_[i]) +
				pressures[j] / (densities_[j] * densities_[j])) * sph_kernel.gradient(xij);
		});
		boundary_hash.for_each(positions_[i], [&](const unsigned int j) {
			const Eigen::Vector3d xij = positions_[i] - boundary_positions_[j];
			if (xij.squaredNorm() < support_squared) {
				accelerations[i] -= config_.rest_density * boundary_volumes_[j] *
					(2.0 * pressures[i] / (densities_[i] * densities_[i])) * sph_kernel.gradient(xij);
			}
		});
	}
	semi_implicit_euler(positions_, velocities_, accelerations, dt);
	keep_inside_domain();
	compute_densities();
}

void learnSPH::FluidSimulation::keep_inside_domain()
{
	const Eigen::Vector3d minimum = config_.domain_min + Eigen::Vector3d::Constant(0.5 * spacing_);
	const Eigen::Vector3d maximum = config_.domain_max - Eigen::Vector3d::Constant(0.5 * spacing_);
	for (auto& p : positions_) p = p.cwiseMax(minimum).cwiseMin(maximum);
}

learnSPH::StepStatistics learnSPH::FluidSimulation::step(const double requested_time_step)
{
	if (positions_.empty()) throw std::logic_error("Initialize the dam-break scene before stepping.");
	double dt = requested_time_step;
	if (!(dt > 0.0)) {
		dt = config_.use_cfl ? cfl_time_step(velocities_, config_.particle_radius,
			config_.cfl_factor, config_.minimum_time_step, config_.maximum_time_step) : config_.time_step;
	}
	if (config_.solver == PressureSolver::PBF) pbf_step(dt); else wcsph_step(dt);
	simulation_time_ += dt;
	return statistics(dt);
}

learnSPH::StepStatistics learnSPH::FluidSimulation::statistics(const double dt) const
{
	StepStatistics result;
	result.time_step = dt;
	if (densities_.empty()) return result;
	result.minimum_density = std::numeric_limits<double>::infinity();
	double density_sum = 0.0;
	double density_squared_sum = 0.0;
	double constraint_sum = 0.0;
	double constraint_squared_sum = 0.0;
	for (std::size_t i = 0; i < densities_.size(); ++i) {
		const double density = densities_[i];
		density_sum += density;
		density_squared_sum += density * density;
		result.minimum_density = std::min(result.minimum_density, density);
		result.maximum_density = std::max(result.maximum_density, density);
		const double error = std::max(density / config_.rest_density - 1.0, 0.0);
		constraint_sum += error;
		constraint_squared_sum += error * error;
		result.maximum_constraint_error = std::max(result.maximum_constraint_error, error);
		result.maximum_speed = std::max(result.maximum_speed, velocities_[i].norm());
		result.finite = result.finite && std::isfinite(density) && velocities_[i].allFinite() && positions_[i].allFinite();
	}
	result.mean_density = density_sum / densities_.size();
	const double mean_density_squared = density_squared_sum / densities_.size();
	result.density_standard_deviation = std::sqrt(std::max(
		0.0, mean_density_squared - result.mean_density * result.mean_density));
	result.mean_constraint_error = constraint_sum / densities_.size();
	result.rms_constraint_error = std::sqrt(constraint_squared_sum / densities_.size());
	return result;
}

std::string learnSPH::to_string(const PressureSolver solver)
{
	return solver == PressureSolver::PBF ? "PBF" : "WCSPH";
}
