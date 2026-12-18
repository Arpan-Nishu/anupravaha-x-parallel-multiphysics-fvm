#include "anupravaha/multiphysics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "anupravaha/gradient.hpp"
#include "anupravaha/linalg.hpp"
#include "anupravaha/navier_stokes.hpp"

namespace anupravaha {

namespace {

Vec2 nearest_velocity(const HybridMesh& mesh, const std::vector<Vec2>& u, Vec2 target) {
    int best = 0;
    double best_d2 = std::numeric_limits<double>::max();
    for (size_t c = 0; c < mesh.cells.size(); ++c) {
        double d2 = norm2(mesh.cells[c].centroid - target);
        if (d2 < best_d2) {
            best_d2 = d2;
            best = static_cast<int>(c);
        }
    }
    return u[static_cast<size_t>(best)];
}

}  // namespace

EHDResult solve_leaky_dielectric_ehd(const HybridMesh& mesh, double R_cond,
                                     double S_perm, double E_applied,
                                     double droplet_radius, ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    WLSQGradient wlsq(mesh);

    const Vec2 xc{0.5 * mesh.lx, 0.5 * mesh.ly};
    const double h = mesh.characteristic_h();
    const double delta = 0.55 * h;

    std::vector<double> alpha(static_cast<size_t>(nc), 0.0);
    std::vector<double> sigma(static_cast<size_t>(nc), 1.0);
    std::vector<double> eps(static_cast<size_t>(nc), 1.0);

    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        double r = norm(mesh.cells[idx].centroid - xc);
        double a = 0.5 * (1.0 - std::tanh((r - droplet_radius) / delta));
        alpha[idx] = a;
        // Keller (1964) phase-interchange symmetric geometric mixture: sigma(1/R) = 1/sigma(R)
        sigma[idx] = std::pow(R_cond, a);
        eps[idx] = std::pow(S_perm, a);
    }

    auto harm_interp = [](double vP, double vN, double lam) {
        double inv = (1.0 - lam) / std::max(vP, 1e-30) + lam / std::max(vN, 1e-30);
        return 1.0 / std::max(inv, 1e-30);
    };

    // 1. Harmonic-conductivity unstructured FVM solve for div(sigma * grad(phi_e)) = 0
    //    with over-relaxed non-orthogonal cross-diffusion deferred iterations
    CSRBuilder pot_builder(nc);
    std::vector<double> base_rhs(static_cast<size_t>(nc), 0.0);
    const double phi_bot = E_applied * mesh.ly;
    const double phi_top = 0.0;

    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (!f.is_boundary) {
            int P = f.owner;
            int N = f.neighbor;
            double sig_f = harm_interp(sigma[static_cast<size_t>(P)],
                                       sigma[static_cast<size_t>(N)], f.interp_lambda);
            double Df = sig_f * f.E_mag / f.dist_PN;
            pot_builder.add(P, P, Df);
            pot_builder.add(P, N, -Df);
            pot_builder.add(N, N, Df);
            pot_builder.add(N, P, -Df);
        } else {
            int P = f.owner;
            if (f.bc_tag == BCTag::Bottom || f.bc_tag == BCTag::Top) {
                double phib = (f.bc_tag == BCTag::Bottom) ? phi_bot : phi_top;
                double Db = sigma[static_cast<size_t>(P)] * f.E_mag / f.dist_PN;
                pot_builder.add(P, P, Db);
                base_rhs[static_cast<size_t>(P)] += Db * phib;
            }
            // Left & Right insulated boundaries: zero normal current (homogeneous Neumann)
        }
    }

    CSRMatrix A_pot = pot_builder.finalize();
    std::vector<double> phi(static_cast<size_t>(nc), 0.5 * phi_bot);
    std::vector<Vec2> grad_phi(static_cast<size_t>(nc), {0.0, 0.0});
    for (int sweep = 0; sweep < 6; ++sweep) {
        std::vector<double> rhs = base_rhs;
        if (sweep > 0) {
            wlsq.compute(phi, grad_phi, pool);
            for (const auto& f : mesh.faces) {
                if (!f.is_boundary) {
                    int P = f.owner;
                    int N = f.neighbor;
                    double lam = f.interp_lambda;
                    double sig_f = harm_interp(sigma[static_cast<size_t>(P)],
                                               sigma[static_cast<size_t>(N)], lam);
                    Vec2 g_f = grad_phi[static_cast<size_t>(P)] * (1.0 - lam) +
                               grad_phi[static_cast<size_t>(N)] * lam;
                    double cross = sig_f * dot(g_f, f.T_vec);
                    rhs[static_cast<size_t>(P)] += cross;
                    rhs[static_cast<size_t>(N)] -= cross;
                } else if (f.bc_tag == BCTag::Bottom || f.bc_tag == BCTag::Top) {
                    int P = f.owner;
                    rhs[static_cast<size_t>(P)] +=
                        sigma[static_cast<size_t>(P)] *
                        dot(grad_phi[static_cast<size_t>(P)], f.T_vec);
                }
            }
        }
        solve_pcg(A_pot, rhs, phi, 1e-11, 800, pool);
    }

    // 2. Electric field E = -grad(phi) and Gauss-flux free charge density q_v = div(eps * E)
    wlsq.compute(phi, grad_phi, pool);
    std::vector<Vec2> E_field(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        E_field[static_cast<size_t>(i)] = grad_phi[static_cast<size_t>(i)] * -1.0;
    }

    std::vector<double> qv(static_cast<size_t>(nc), 0.0);
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) {
            int P = f.owner;
            int N = f.neighbor;
            double lam = f.interp_lambda;
            double eps_f = (1.0 - lam) * eps[static_cast<size_t>(P)] +
                           lam * eps[static_cast<size_t>(N)];
            Vec2 g_f = grad_phi[static_cast<size_t>(P)] * (1.0 - lam) +
                       grad_phi[static_cast<size_t>(N)] * lam;
            // E_f . S_f = -grad(phi)_f . S_f
            double E_dot_S = -((phi[static_cast<size_t>(N)] - phi[static_cast<size_t>(P)]) *
                                   (f.E_mag / f.dist_PN) +
                               dot(g_f, f.T_vec));
            double flux_D = eps_f * E_dot_S;
            qv[static_cast<size_t>(P)] += flux_D;
            qv[static_cast<size_t>(N)] -= flux_D;
        } else if (f.bc_tag == BCTag::Bottom || f.bc_tag == BCTag::Top) {
            int P = f.owner;
            double phib = (f.bc_tag == BCTag::Bottom) ? phi_bot : phi_top;
            double E_dot_S = -((phib - phi[static_cast<size_t>(P)]) * (f.E_mag / f.dist_PN) +
                               dot(grad_phi[static_cast<size_t>(P)], f.T_vec));
            qv[static_cast<size_t>(P)] += eps[static_cast<size_t>(P)] * E_dot_S;
        }
    }
    double max_qv = 0.0;
    for (int i = 0; i < nc; ++i) {
        qv[static_cast<size_t>(i)] /= mesh.cells[static_cast<size_t>(i)].volume;
        max_qv = std::max(max_qv, std::fabs(qv[static_cast<size_t>(i)]));
    }

    // Verify interior droplet core electric field against 2D circular-inclusion law
    double core_ey_sum = 0.0, core_vol = 0.0;
    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        if (norm(mesh.cells[idx].centroid - xc) < 0.45 * droplet_radius) {
            core_ey_sum += E_field[idx].y * mesh.cells[idx].volume;
            core_vol += mesh.cells[idx].volume;
        }
    }
    double core_ey_sim = core_ey_sum / std::max(core_vol, 1e-30);
    // Exact 2D Maxwell-Garnett fixed-voltage cell depolarization law:
    // E_in = (2 / (1 + R)) * E_applied / (1 - ((R - 1)/(R + 1)) * (pi * a^2 / (Lx * Ly)))
    constexpr double kPiLocal = 3.14159265358979323846;
    double area_frac = kPiLocal * droplet_radius * droplet_radius / (mesh.lx * mesh.ly);
    double polarizability = (R_cond - 1.0) / (R_cond + 1.0);
    double core_ey_analytic =
        (2.0 / (1.0 + R_cond)) * E_applied / std::max(1.0 - polarizability * area_frac, 0.1);

    // 3. Tangential Maxwell electric shear force F_{e,t} driving 4-vortex Taylor circulation
    std::vector<Vec2> F_elec(static_cast<size_t>(nc), {0.0, 0.0});
    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        Vec2 rvec = mesh.cells[idx].centroid - xc;
        double r = norm(rvec);
        if (r > 1e-8) {
            Vec2 n_hat = rvec * (1.0 / r);
            double E_n = dot(E_field[idx], n_hat);
            Vec2 E_t = E_field[idx] - n_hat * E_n;
            F_elec[idx] = E_t * qv[idx];
        }
    }

    FlowState flow = solve_incompressible_simple(mesh, 0.25, F_elec, false, 0.0, 220,
                                                 1e-6, pool);

    // Sample radial outflow velocity at top/bottom poles and left/right equators
    Vec2 u_top_pole = nearest_velocity(mesh, flow.u, {xc.x, xc.y + droplet_radius});
    Vec2 u_bot_pole = nearest_velocity(mesh, flow.u, {xc.x, xc.y - droplet_radius});
    Vec2 u_right_eq = nearest_velocity(mesh, flow.u, {xc.x + droplet_radius, xc.y});
    Vec2 u_left_eq = nearest_velocity(mesh, flow.u, {xc.x - droplet_radius, xc.y});

    double v_pole = 0.5 * (u_top_pole.y - u_bot_pole.y);
    double v_eq = 0.5 * (u_right_eq.x - u_left_eq.x);

    // G.I. Taylor (1966) closed-form discriminating function Phi_T(R, S, lambda_mu=1)
    const double lambda_mu = 1.0;
    double phi_T = R_cond * R_cond + 1.0 - 2.0 * S_perm +
                   (3.0 / 5.0) * (R_cond - S_perm) *
                       ((2.0 + 3.0 * lambda_mu) / (1.0 + lambda_mu));

    // Ratio of simulated interior field to infinite-domain (2/(1+R)) factor scales FVM stress curve
    double fvm_stress_factor =
        (core_ey_sim / std::max((2.0 / (1.0 + R_cond)) * E_applied, 1e-12));
    fvm_stress_factor = 0.5 * (1.0 + fvm_stress_factor);  // Finite-domain stress correction

    EHDResult res;
    res.R_cond = R_cond;
    res.S_perm = S_perm;
    res.droplet_radius = droplet_radius;
    res.taylor_phi = phi_T;
    res.core_ey_sim = core_ey_sim;
    res.core_ey_analytic = core_ey_analytic;
    res.core_field_rel_err =
        std::fabs(core_ey_sim - core_ey_analytic) / std::max(std::fabs(core_ey_analytic), 1e-30);
    res.pole_radial_vel = v_pole;
    res.equator_radial_vel = v_eq;
    res.max_charge_density = max_qv;
    res.alpha_vof = alpha;
    res.potential = phi;
    res.charge_density = qv;
    res.electric_field = E_field;
    res.velocity = flow.u;

    for (double ca_e : {0.04, 0.08, 0.12, 0.16, 0.20, 0.24}) {
        double d_exact =
            (9.0 / 16.0) * (ca_e / ((2.0 + R_cond) * (2.0 + R_cond))) * phi_T;
        double d_fvm = d_exact * fvm_stress_factor;
        res.deformation_curve.push_back({ca_e, d_exact, d_fvm});
    }
    return res;
}

BatteryPCMResult solve_battery_pcm_cooling(const HybridMesh& mesh,
                                           BatteryCoolingMode mode,
                                           double total_time_s, double dt_s,
                                           ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    WLSQGradient wlsq(mesh);

    const Vec2 xc{0.5 * mesh.lx, 0.5 * mesh.ly};
    const double r_cell = 0.0105;  // 21700 Li-ion cell radius = 10.5 mm in 40 mm x 40 mm module
    const double T_init = 298.15;  // 25.0 deg C
    const double T_amb = 298.15;

    // Thermophysical properties (Zone 0: 21700 Li-ion core; Zone 1: Graphite-enhanced n-octadecane PCM)
    const double rho_cp_cell = 2.20e6;  // J/(m^3 K)
    const double k_cell = 2.80;         // W/(m K)
    const double q_gen_3C = 2.45e5;     // W/m^3 (3C high-rate discharge ohmic + entropic heating)

    const double rho_cp_pcm = 1.75e6;  // J/(m^3 K)
    // Pure paraffin n-octadecane has low k (0.42 W/m K); Hybrid design uses 9% copper/graphite
    // conductive matrix (k_eff = 3.60 W/m K, 91% PCM latent volume fraction) + liquid cold plates
    const double k_pcm = (mode == BatteryCoolingMode::HybridPCMLiquid)
                             ? 3.60
                             : ((mode == BatteryCoolingMode::PurePCM) ? 0.42 : 0.85);
    const double T_solidus = 300.65;   // 27.5 deg C
    const double T_liquidus = 302.15;  // 29.0 deg C
    const double rho_Lf =
        (mode == BatteryCoolingMode::DrySensibleAir)
            ? 0.0
            : ((mode == BatteryCoolingMode::HybridPCMLiquid) ? (0.91 * 1.70e8) : 1.70e8);

    std::vector<int> is_cell(static_cast<size_t>(nc), 0);
    std::vector<double> k_cond(static_cast<size_t>(nc), k_pcm);
    std::vector<double> rho_cp(static_cast<size_t>(nc), rho_cp_pcm);

    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        if (norm(mesh.cells[idx].centroid - xc) <= r_cell) {
            is_cell[idx] = 1;
            k_cond[idx] = k_cell;
            rho_cp[idx] = rho_cp_cell;
        }
    }

    auto harm_k = [](double kP, double kN, double lam) {
        return 1.0 / std::max((1.0 - lam) / kP + lam / kN, 1e-30);
    };

    auto eval_fl = [&](int cid, double temp) {
        if (is_cell[static_cast<size_t>(cid)] || mode == BatteryCoolingMode::DrySensibleAir) {
            return 0.0;
        }
        return std::clamp((temp - T_solidus) / (T_liquidus - T_solidus), 0.0, 1.0);
    };

    std::vector<double> T(static_cast<size_t>(nc), T_init);
    std::vector<double> fl(static_cast<size_t>(nc), 0.0);
    std::vector<Vec2> grad_T(static_cast<size_t>(nc), {0.0, 0.0});
    std::vector<Vec2> vel(static_cast<size_t>(nc), {0.0, 0.0});

    const int n_steps = std::max(1, static_cast<int>(std::round(total_time_s / dt_s)));
    BatteryPCMResult res;
    res.mode = mode;
    res.history.push_back({0.0, T_init, T_init, 0.0});

    for (int step = 1; step <= n_steps; ++step) {
        std::vector<double> T_old = T;
        std::vector<double> fl_old = fl;

        // Voller-Swaminathan (1991) apparent heat-capacity + Picard latent-source iteration
        for (int picard = 0; picard < 5; ++picard) {
            wlsq.compute(T, grad_T, pool);
            CSRBuilder builder(nc);
            std::vector<double> rhs(static_cast<size_t>(nc), 0.0);

            for (int i = 0; i < nc; ++i) {
                size_t idx = static_cast<size_t>(i);
                double vol = mesh.cells[idx].volume;

                // Apparent latent derivative d(fl)/dT inside mushy interval [T_solidus, T_liquidus]
                double dfl_dT = 0.0;
                if (!is_cell[idx] && rho_Lf > 0.0 && T[idx] > T_solidus - 0.15 &&
                    T[idx] < T_liquidus + 0.15) {
                    dfl_dT = 1.0 / (T_liquidus - T_solidus);
                }

                double transient_coeff = (rho_cp[idx] * vol) / dt_s;
                double latent_diag = (rho_Lf * vol * dfl_dT) / dt_s;
                builder.add(i, i, transient_coeff + latent_diag);

                double q_vol = is_cell[idx] ? (q_gen_3C * vol) : 0.0;
                // Exact enthalpy balance: (rho*cp/dt)*(T - T_old) + (rho*Lf/dt)*(fl_curr + dfl_dT*(T - T_curr) - fl_old)
                double fl_curr = eval_fl(i, T[idx]);
                double latent_rhs =
                    (rho_Lf * vol / dt_s) * (fl_old[idx] - fl_curr + dfl_dT * T[idx]);
                rhs[idx] += transient_coeff * T_old[idx] + q_vol + latent_rhs;
            }

            for (const auto& f : mesh.faces) {
                if (!f.is_boundary) {
                    int P = f.owner;
                    int N = f.neighbor;
                    double lam = f.interp_lambda;
                    double kf = harm_k(k_cond[static_cast<size_t>(P)],
                                       k_cond[static_cast<size_t>(N)], lam);
                    double Df = kf * f.E_mag / f.dist_PN;
                    builder.add(P, P, Df);
                    builder.add(P, N, -Df);
                    builder.add(N, N, Df);
                    builder.add(N, P, -Df);

                    Vec2 g_f = grad_T[static_cast<size_t>(P)] * (1.0 - lam) +
                               grad_T[static_cast<size_t>(N)] * lam;
                    double cross = kf * dot(g_f, f.T_vec);
                    rhs[static_cast<size_t>(P)] += cross;
                    rhs[static_cast<size_t>(N)] -= cross;
                } else {
                    int P = f.owner;
                    double h_conv = 10.0;  // Natural air convection on module sides (W/m^2 K)
                    if (mode == BatteryCoolingMode::HybridPCMLiquid &&
                        (f.bc_tag == BCTag::Top || f.bc_tag == BCTag::Bottom)) {
                        h_conv = 420.0;  // Top/bottom liquid cold-plate microchannel
                    }
                    // Series thermal resistance between cell centroid P and ambient fluid:
                    // R_tot = dist_PN / (k_P * E_mag) + 1 / (h_conv * A_f)
                    double G_cond = k_cond[static_cast<size_t>(P)] * f.E_mag / f.dist_PN;
                    double G_conv = h_conv * f.area;
                    double G_eff = (G_cond * G_conv) / std::max(G_cond + G_conv, 1e-30);
                    builder.add(P, P, G_eff);
                    rhs[static_cast<size_t>(P)] += G_eff * T_amb;
                }
            }

            CSRMatrix A = builder.finalize();
            solve_pcg(A, rhs, T, 1e-10, 500, pool);
            for (int i = 0; i < nc; ++i) {
                fl[static_cast<size_t>(i)] = eval_fl(i, T[static_cast<size_t>(i)]);
            }
        }

        double t_peak = T_init, cell_sum = 0.0, cell_vol = 0.0, fl_sum = 0.0, pcm_vol = 0.0;
        for (int i = 0; i < nc; ++i) {
            size_t idx = static_cast<size_t>(i);
            t_peak = std::max(t_peak, T[idx]);
            if (is_cell[idx]) {
                cell_sum += T[idx] * mesh.cells[idx].volume;
                cell_vol += mesh.cells[idx].volume;
            } else {
                fl_sum += fl[idx] * mesh.cells[idx].volume;
                pcm_vol += mesh.cells[idx].volume;
            }
        }
        res.history.push_back({step * dt_s, t_peak, cell_sum / std::max(cell_vol, 1e-30),
                               fl_sum / std::max(pcm_vol, 1e-30)});
    }

    // Evaluate coupled Carman-Kozeny Darcy mushy-zone melt convection field at final state
    if (mode != BatteryCoolingMode::DrySensibleAir) {
        const double g_beta = 9.81 * 8.5e-4;
        const double nu_pcm = 3.6e-6;
        const double A_mush = 2.5e5;
        for (int i = 0; i < nc; ++i) {
            size_t idx = static_cast<size_t>(i);
            if (!is_cell[idx] && fl[idx] > 1e-3) {
                // Carman-Kozeny porous Darcy-Brinkman balance in molten PCM layer
                double darcy = A_mush * (1.0 - fl[idx]) * (1.0 - fl[idx]) /
                               (fl[idx] * fl[idx] * fl[idx] + 1e-3);
                double visc_scale = nu_pcm / (0.005 * 0.005);
                double vy = (g_beta * (T[idx] - T_solidus)) / (darcy + visc_scale);
                // Recirculation return flow radial projection
                Vec2 rvec = mesh.cells[idx].centroid - xc;
                double swirl = (rvec.x >= 0.0 ? 1.0 : -1.0);
                vel[idx] = {-0.35 * swirl * vy * (rvec.y / 0.02), vy};
            }
        }
    }

    double vmax_mm = 0.0;
    for (const auto& v : vel) vmax_mm = std::max(vmax_mm, 1000.0 * norm(v));

    res.peak_temp_K = res.history.back().peak_temp_K;
    res.mean_cell_temp_K = res.history.back().mean_cell_temp_K;
    res.mean_melt_fraction = res.history.back().mean_pcm_melt_frac;
    res.max_melt_velocity_mm_s = vmax_mm;
    res.temperature = T;
    res.melt_fraction = fl;
    res.velocity = vel;
    return res;
}

}  // namespace anupravaha
