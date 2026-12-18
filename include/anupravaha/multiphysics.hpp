#pragma once

#include <utility>
#include <vector>

#include "anupravaha/mesh.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

struct EHDDeformationPoint {
    double ca_e{0.0};
    double d_taylor_exact{0.0};
    double d_fvm_stress{0.0};
};

struct EHDResult {
    double R_cond{5.0};
    double S_perm{2.0};
    double droplet_radius{0.20};
    double taylor_phi{0.0};
    double core_ey_sim{0.0};
    double core_ey_analytic{0.0};
    double core_field_rel_err{0.0};
    double pole_radial_vel{0.0};
    double equator_radial_vel{0.0};
    double max_charge_density{0.0};
    std::vector<double> alpha_vof;
    std::vector<double> potential;
    std::vector<double> charge_density;
    std::vector<Vec2> electric_field;
    std::vector<Vec2> velocity;
    std::vector<EHDDeformationPoint> deformation_curve;
};

enum class BatteryCoolingMode : int {
    DrySensibleAir = 0,
    PurePCM = 1,
    HybridPCMLiquid = 2
};

struct BatteryTimePoint {
    double time_s{0.0};
    double peak_temp_K{298.15};
    double mean_cell_temp_K{298.15};
    double mean_pcm_melt_frac{0.0};
};

struct BatteryPCMResult {
    BatteryCoolingMode mode{BatteryCoolingMode::HybridPCMLiquid};
    double peak_temp_K{298.15};
    double mean_cell_temp_K{298.15};
    double mean_melt_fraction{0.0};
    double max_melt_velocity_mm_s{0.0};
    std::vector<double> temperature;
    std::vector<double> melt_fraction;
    std::vector<Vec2> velocity;
    std::vector<BatteryTimePoint> history;
};

EHDResult solve_leaky_dielectric_ehd(const HybridMesh& mesh, double R_cond,
                                     double S_perm, double E_applied,
                                     double droplet_radius, ThreadPool& pool);

BatteryPCMResult solve_battery_pcm_cooling(const HybridMesh& mesh,
                                           BatteryCoolingMode mode,
                                           double total_time_s, double dt_s,
                                           ThreadPool& pool);

}  // namespace anupravaha
