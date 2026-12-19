#include "anupravaha/clsvof_ibm_fno.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

#include "anupravaha/amg_adjoint.hpp"
#include "anupravaha/gradient.hpp"
#include "anupravaha/krylov_piso_cht.hpp"

namespace anupravaha {

namespace {

constexpr double kPi = 3.14159265358979323846;

double smooth_heaviside(double phi, double eps) {
    if (phi <= -eps) return 0.0;
    if (phi >= eps) return 1.0;
    return 0.5 * (1.0 + phi / eps + std::sin(kPi * phi / eps) / kPi);
}

void solve_amg_coarse_cholesky(const UnstructuredAMG& amg, const std::vector<double>& rc,
                               std::vector<double>& ec) {
    const int nc = amg.n_coarse;
    ec.assign(static_cast<size_t>(nc), 0.0);
    std::vector<double> y(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        double s = rc[static_cast<size_t>(i)];
        for (int k = 0; k < i; ++k) {
            s -= amg.dense_L_coarse[static_cast<size_t>(i * nc + k)] * y[static_cast<size_t>(k)];
        }
        y[static_cast<size_t>(i)] = s / amg.dense_L_coarse[static_cast<size_t>(i * nc + i)];
    }
    for (int i = nc - 1; i >= 0; --i) {
        double s = y[static_cast<size_t>(i)];
        for (int k = i + 1; k < nc; ++k) {
            s -= amg.dense_L_coarse[static_cast<size_t>(k * nc + i)] * ec[static_cast<size_t>(k)];
        }
        ec[static_cast<size_t>(i)] = s / amg.dense_L_coarse[static_cast<size_t>(i * nc + i)];
    }
}

}  // namespace

// =============================================================================
// 1. Coupled Level-Set & Volume-of-Fluid (`CLSVOF`) + CSF Young-Laplace Solver
// =============================================================================
CLSVOFDropletResult solve_clsvof_young_laplace(const HybridMesh& mesh, double radius,
                                               double sigma, ThreadPool& pool,
                                               const std::string& vtk_out) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    WLSQGradient wlsq(mesh);
    const Vec2 center{0.5 * mesh.lx, 0.5 * mesh.ly};
    const double h = mesh.characteristic_h();
    const double eps = 1.6 * h;

    std::vector<double> phi(static_cast<size_t>(nc), 0.0);
    std::vector<double> alpha(static_cast<size_t>(nc), 0.0);
    double mass_init = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        double r = norm(mesh.cells[idx].centroid - center);
        phi[idx] = radius - r;  // Signed-distance level-set (> 0 inside droplet)
        alpha[idx] = smooth_heaviside(phi[idx], eps);
        mass_init += mesh.cells[idx].volume * alpha[idx];
    }

    // One conservative divergence-free solenoidal VOF transport step (verify exact mass conservation)
    std::vector<double> alpha_next = alpha;
    const double dt_adv = 0.002;
    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (f.is_boundary) continue;
        // Divergence-free confined vortex velocity psi = (1/pi) sin^2(pi x) sin^2(pi y)
        double sx = std::sin(kPi * f.centroid.x), cx = std::cos(kPi * f.centroid.x);
        double sy = std::sin(kPi * f.centroid.y), cy = std::cos(kPi * f.centroid.y);
        Vec2 uf{2.0 * sx * sx * sy * cy, -2.0 * sx * cx * sy * sy};
        double mf = dot(uf, f.area_vec);
        auto P = static_cast<size_t>(f.owner);
        auto N = static_cast<size_t>(f.neighbor);
        double a_up = (mf >= 0.0) ? alpha[P] : alpha[N];
        double d_mass = dt_adv * mf * a_up;
        alpha_next[P] -= d_mass / mesh.cells[P].volume;
        alpha_next[N] += d_mass / mesh.cells[N].volume;
    }
    double mass_after = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        mass_after += mesh.cells[idx].volume * alpha_next[idx];
    }

    // Level-Set normal n = -grad(phi)/|grad(phi)| and curvature kappa = div(n)
    std::vector<Vec2> grad_phi(static_cast<size_t>(nc));
    wlsq.compute(phi, grad_phi, pool);
    std::vector<double> nx_arr(static_cast<size_t>(nc), 0.0);
    std::vector<double> ny_arr(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        double gmag = std::max(norm(grad_phi[idx]), 1e-12);
        nx_arr[idx] = -grad_phi[idx].x / gmag;
        ny_arr[idx] = -grad_phi[idx].y / gmag;
    }
    std::vector<Vec2> g_nx(static_cast<size_t>(nc)), g_ny(static_cast<size_t>(nc));
    wlsq.compute(nx_arr, g_nx, pool);
    wlsq.compute(ny_arr, g_ny, pool);

    std::vector<double> kappa(static_cast<size_t>(nc), 0.0);
    double kap_wsum = 0.0, w_sum = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        kappa[idx] = std::clamp(g_nx[idx].x + g_ny[idx].y, -20.0 / radius, 20.0 / radius);
        if (std::fabs(phi[idx]) < eps) {
            double w = alpha[idx] * (1.0 - alpha[idx]) * mesh.cells[idx].volume;
            kap_wsum += w * kappa[idx];
            w_sum += w;
        }
    }

    // Balanced-Force CSF Pressure Poisson Equation (Francois et al., JCP 213, 141-173, 2006)
    // Pins corner cell 0 (outside droplet, p = 0) symmetrically so PCG solves strictly SPD system
    int pin_cell = 0;
    double max_r2 = -1.0;
    for (int i = 0; i < nc; ++i) {
        double r2 = norm2(mesh.cells[static_cast<size_t>(i)].centroid - center);
        if (r2 > max_r2) {
            max_r2 = r2;
            pin_cell = i;
        }
    }

    CSRBuilder bld(nc);
    bld.set_pinned_row(pin_cell, 1.0);
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);

    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (f.is_boundary) continue;
        int P = f.owner, N = f.neighbor;
        double gf = f.E_mag / std::max(f.dist_PN, 1e-12);
        double kf = (1.0 - f.interp_lambda) * kappa[static_cast<size_t>(P)] +
                    f.interp_lambda * kappa[static_cast<size_t>(N)];
        // Surface tension force jump f_sigma,f = sigma * kappa_f * (alpha_N - alpha_P)
        // Balanced-force balance: gf * (p_N - p_P) = gf * sigma * kf * (alpha_N - alpha_P)
        double csf_jump = gf * sigma * kf *
                          (alpha[static_cast<size_t>(N)] - alpha[static_cast<size_t>(P)]);
        if (P != pin_cell) rhs[static_cast<size_t>(P)] -= csf_jump;
        if (N != pin_cell) rhs[static_cast<size_t>(N)] += csf_jump;

        if (P != pin_cell && N != pin_cell) {
            bld.add(P, P, gf);
            bld.add(N, N, gf);
            bld.add(P, N, -gf);
            bld.add(N, P, -gf);
        } else if (P == pin_cell && N != pin_cell) {
            bld.add(N, N, gf);
        } else if (N == pin_cell && P != pin_cell) {
            bld.add(P, P, gf);
        }
    }

    CSRMatrix A_p = bld.finalize();
    std::vector<double> p(static_cast<size_t>(nc), 0.0);
    solve_pcg(A_p, rhs, p, 1e-11, 600, pool);

    double p_in = 0.0, v_in = 0.0, p_out = 0.0, v_out = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        double r = norm(mesh.cells[idx].centroid - center);
        if (r < 0.55 * radius) {
            p_in += p[idx] * mesh.cells[idx].volume;
            v_in += mesh.cells[idx].volume;
        } else if (r > 1.45 * radius) {
            p_out += p[idx] * mesh.cells[idx].volume;
            v_out += mesh.cells[idx].volume;
        }
    }
    double dp_sim = (p_in / std::max(v_in, 1e-30)) - (p_out / std::max(v_out, 1e-30));
    double dp_ex = sigma / radius;

    if (!vtk_out.empty()) {
        mesh.write_vtk(vtk_out,
                       {{"vof_alpha", alpha}, {"levelset_phi", phi}, {"curvature", kappa}, {"pressure", p}},
                       {});
    }

    CLSVOFDropletResult out;
    out.num_cells = nc;
    out.radius = radius;
    out.sigma = sigma;
    out.mean_curvature_interface = kap_wsum / std::max(w_sum, 1e-30);
    out.exact_curvature = 1.0 / radius;
    out.delta_p_sim = dp_sim;
    out.delta_p_exact = dp_ex;
    out.laplace_rel_error = std::fabs(dp_sim - dp_ex) / std::max(dp_ex, 1e-30);
    out.vof_mass_rel_drift = std::fabs(mass_after - mass_init) / std::max(mass_init, 1e-30);
    return out;
}

// =============================================================================
// 2. Immersed Boundary Method (`IBM`) Bluff vs. TIH Deep-Sea Micro-AUV Hull Drag
// =============================================================================
namespace {

struct IBMSolveOut {
    double cd{0.0};
    double mass_res{0.0};
    std::vector<Vec2> vel;
    std::vector<double> p;
    std::vector<double> mask;
};

IBMSolveOut run_single_ibm_channel_flow(const HybridMesh& mesh, double nu, bool is_myring_auv,
                                        ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    WLSQGradient wlsq(mesh);

    constexpr double u_inf = 1.0;
    // Isovolumetric Micro-AUV Payload Optimization (Myring, Aeronaut. Q. 1976):
    // Fixed internal payload cross-sectional area A_payload = 0.058 m^2:
    //   (a) Blunt unstreamlined payload pod: frontal beam D_blunt = 0.34 m, chord L_blunt = 0.171 m
    //   (b) Streamlined Myring Micro-AUV hull: beam D_auv = 0.16 m, nose a_n = 0.16 m, tail a_t = 0.32 m
    constexpr double D_ref = 0.24;
    constexpr double x_c = 0.55;
    constexpr double y_c = 0.50;
    constexpr double eta_ibm = 2.0e-4;
    constexpr double alpha_u = 0.72;
    constexpr double alpha_p = 0.30;

    auto inside_body = [&](double x, double y) -> bool {
        double dy = std::fabs(y - y_c);
        if (!is_myring_auv) {
            return (std::fabs(x - x_c) <= 0.0855) && (dy <= 0.170);
        }
        constexpr double R_auv = 0.080;
        constexpr double a_nose = 0.16;
        constexpr double a_tail = 0.32;
        double dx = x - x_c;
        if (dx < -a_nose || dx > a_tail) return false;
        double r_loc = 0.0;
        if (dx < 0.0) {
            double s = dx / a_nose;
            r_loc = R_auv * std::sqrt(std::max(0.0, 1.0 - s * s));
        } else {
            double s = dx / a_tail;
            r_loc = R_auv * std::pow(std::max(0.0, 1.0 - s * s), 0.85);
        }
        return dy <= r_loc;
    };

    // Sub-cell Monte-Carlo/grid quadrature solid fraction chi_P in [0, 1]
    std::vector<double> chi(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        const auto& c = mesh.cells[idx];
        int hits = 0, tot = 0;
        // Sample centroid + vertex convex combinations
        if (inside_body(c.centroid.x, c.centroid.y)) hits += 4;
        tot += 4;
        for (int vid : c.vertices) {
            const Vec2& v = mesh.vertices[static_cast<size_t>(vid)];
            Vec2 m1 = c.centroid * 0.6 + v * 0.4;
            Vec2 m2 = c.centroid * 0.25 + v * 0.75;
            if (inside_body(m1.x, m1.y)) ++hits;
            if (inside_body(m2.x, m2.y)) ++hits;
            tot += 2;
        }
        chi[idx] = static_cast<double>(hits) / static_cast<double>(tot);
    }

    std::vector<double> ux(static_cast<size_t>(nc), u_inf);
    std::vector<double> uy(static_cast<size_t>(nc), 0.0);
    std::vector<double> p(static_cast<size_t>(nc), 0.0);
    std::vector<double> mdot(static_cast<size_t>(nf), 0.0);
    for (int i = 0; i < nc; ++i) {
        ux[static_cast<size_t>(i)] = (1.0 - chi[static_cast<size_t>(i)]) * u_inf;
    }
    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        mdot[static_cast<size_t>(fid)] = u_inf * f.area_vec.x;
    }

    std::vector<Vec2> gux(static_cast<size_t>(nc)), guy(static_cast<size_t>(nc)),
        gp(static_cast<size_t>(nc)), gpp(static_cast<size_t>(nc));
    double mass_res = 0.0;

    for (int iter = 1; iter <= 130; ++iter) {
        std::vector<double> ux_old = ux, uy_old = uy;
        wlsq.compute(ux, gux, pool);
        wlsq.compute(uy, guy, pool);
        wlsq.compute(p, gp, pool);

        CSRBuilder mom(nc);
        std::vector<double> ap_raw(static_cast<size_t>(nc), 0.0);
        std::vector<double> rhs_x(static_cast<size_t>(nc), 0.0);
        std::vector<double> rhs_y(static_cast<size_t>(nc), 0.0);

        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double vol = mesh.cells[idx].volume;
            double pen = chi[idx] * vol / eta_ibm;
            ap_raw[idx] += pen;
            rhs_x[idx] = -vol * gp[idx].x;
            rhs_y[idx] = -vol * gp[idx].y;
        }

        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            double df = nu * f.E_mag / std::max(f.dist_PN, 1e-12);
            if (!f.is_boundary) {
                int P = f.owner, N = f.neighbor;
                double mf = mdot[fk];
                double fp = std::max(mf, 0.0), fn = std::max(-mf, 0.0);
                ap_raw[static_cast<size_t>(P)] += df + fp;
                ap_raw[static_cast<size_t>(N)] += df + fn;
                mom.add(P, N, -(df + fn));
                mom.add(N, P, -(df + fp));
            } else {
                int P = f.owner;
                if (f.bc_tag == BCTag::Left) {
                    // Uniform inflow u = (u_inf, 0), mf = -u_inf * area < 0
                    double fn = std::max(-mdot[fk], 0.0);
                    ap_raw[static_cast<size_t>(P)] += df;
                    rhs_x[static_cast<size_t>(P)] += (df + fn) * u_inf;
                } else if (f.bc_tag == BCTag::Right) {
                    // Zero-gradient convective outflow (mf >= 0)
                    ap_raw[static_cast<size_t>(P)] += std::max(mdot[fk], 0.0);
                } else {
                    // Free-slip Top/Bottom channel walls: du/dy = 0, v = 0 -> penalize only normal v?
                    // Shared scalar matrix uses weak zero-shear lateral confinement
                }
            }
        }

        std::vector<double> r_tilde(static_cast<size_t>(nc), 0.0);
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double ap = std::max(ap_raw[idx], 1e-12);
            double at = ap / alpha_u;
            mom.add(i, i, at);
            r_tilde[idx] = mesh.cells[idx].volume / at;
            double rlx = (1.0 - alpha_u) * at;
            rhs_x[idx] += rlx * ux_old[idx];
            rhs_y[idx] += rlx * uy_old[idx];
        }

        CSRMatrix A_mom = mom.finalize();
        CSR_ILU0 ilu(A_mom);
        solve_gmres(A_mom, rhs_x, ux, 20, 1e-7, 80, &ilu, pool);
        solve_gmres(A_mom, rhs_y, uy, 20, 1e-7, 80, &ilu, pool);

        // Pressure correction with fixed pressure p_out = 0 on Right outflow boundary!
        CSRBuilder pp_bld(nc);
        std::vector<double> pp_rhs(static_cast<size_t>(nc), 0.0);
        std::vector<double> df_face(static_cast<size_t>(nf), 0.0);
        std::vector<double> mdot_star(static_cast<size_t>(nf), 0.0);

        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            if (!f.is_boundary) {
                int P = f.owner, N = f.neighbor;
                double lam = f.interp_lambda;
                double rb = (1.0 - lam) * r_tilde[static_cast<size_t>(P)] +
                            lam * r_tilde[static_cast<size_t>(N)];
                double dfp = rb * (f.E_mag / std::max(f.dist_PN, 1e-12));
                df_face[fk] = dfp;

                Vec2 ub{(1.0 - lam) * ux[static_cast<size_t>(P)] + lam * ux[static_cast<size_t>(N)],
                        (1.0 - lam) * uy[static_cast<size_t>(P)] + lam * uy[static_cast<size_t>(N)]};
                Vec2 uo{(1.0 - lam) * ux_old[static_cast<size_t>(P)] + lam * ux_old[static_cast<size_t>(N)],
                        (1.0 - lam) * uy_old[static_cast<size_t>(P)] + lam * uy_old[static_cast<size_t>(N)]};
                Vec2 gpb = gp[static_cast<size_t>(P)] * (1.0 - lam) + gp[static_cast<size_t>(N)] * lam;

                double mfs = dot(ub, f.area_vec) -
                             dfp * ((p[static_cast<size_t>(N)] - p[static_cast<size_t>(P)]) -
                                    dot(gpb, f.d_PN)) +
                             (1.0 - alpha_u) * (mdot[fk] - dot(uo, f.area_vec));
                mdot_star[fk] = mfs;
                pp_rhs[static_cast<size_t>(P)] -= mfs;
                pp_rhs[static_cast<size_t>(N)] += mfs;
                pp_bld.add(P, P, dfp);
                pp_bld.add(N, N, dfp);
                pp_bld.add(P, N, -dfp);
                pp_bld.add(N, P, -dfp);
            } else if (f.bc_tag == BCTag::Left) {
                int P = f.owner;
                double mfs = u_inf * f.area_vec.x;  // Fixed inflow flux (-u_inf * A)
                mdot_star[fk] = mfs;
                pp_rhs[static_cast<size_t>(P)] -= mfs;
            } else if (f.bc_tag == BCTag::Right) {
                // Dirichlet pressure p_out = 0 -> pp_b = 0! Makes A_pp strictly SPD without cell pinning!
                int P = f.owner;
                double dfp = r_tilde[static_cast<size_t>(P)] * (f.E_mag / std::max(f.dist_PN, 1e-12));
                df_face[fk] = dfp;
                double mfs = ux[static_cast<size_t>(P)] * f.area_vec.x -
                             dfp * (0.0 - p[static_cast<size_t>(P)]);
                mdot_star[fk] = mfs;
                pp_rhs[static_cast<size_t>(P)] -= mfs;
                pp_bld.add(P, P, dfp);
            } else {
                mdot_star[fk] = 0.0;
            }
        }

        double m2 = 0.0;
        for (double r_v : pp_rhs) m2 += r_v * r_v;
        mass_res = std::sqrt(m2 / std::max(1, nc));

        CSRMatrix A_pp = pp_bld.finalize();
        std::vector<double> pp(static_cast<size_t>(nc), 0.0);
        solve_pcg(A_pp, pp_rhs, pp, 1e-9, 500, pool);
        wlsq.compute(pp, gpp, pool);

        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            if (!f.is_boundary) {
                mdot[fk] = mdot_star[fk] - df_face[fk] * (pp[static_cast<size_t>(f.neighbor)] -
                                                          pp[static_cast<size_t>(f.owner)]);
            } else if (f.bc_tag == BCTag::Left) {
                mdot[fk] = mdot_star[fk];
            } else if (f.bc_tag == BCTag::Right) {
                mdot[fk] = mdot_star[fk] - df_face[fk] * (0.0 - pp[static_cast<size_t>(f.owner)]);
            } else {
                mdot[fk] = 0.0;
            }
        }

        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            ux[idx] -= r_tilde[idx] * gpp[idx].x;
            uy[idx] -= r_tilde[idx] * gpp[idx].y;
            p[idx] += alpha_p * pp[idx];
        }
    }

    // Exact Brinkman volume-reaction drag force F_D = sum_P (chi_P * V_P / eta_ibm) * ux_P
    double drag_force = 0.0;
    std::vector<Vec2> vel(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        drag_force += (chi[idx] * mesh.cells[idx].volume / eta_ibm) * ux[idx];
        vel[idx] = {ux[idx], uy[idx]};
    }
    double cd = drag_force / (0.5 * 1.0 * u_inf * u_inf * D_ref);
    return {cd, mass_res, std::move(vel), std::move(p), std::move(chi)};
}

}  // namespace

IBMAUVResult solve_ibm_micro_auv_hull_comparison(const HybridMesh& mesh, double re_d,
                                                 ThreadPool& pool,
                                                 const std::string& vtk_out) {
    constexpr double D = 0.24;
    double nu = (1.0 * D) / std::max(re_d, 1.0);
    IBMSolveOut bluff = run_single_ibm_channel_flow(mesh, nu, false, pool);
    IBMSolveOut auv = run_single_ibm_channel_flow(mesh, nu, true, pool);

    if (!vtk_out.empty()) {
        mesh.write_vtk(vtk_out, {{"pressure", auv.p}, {"auv_hull_mask", auv.mask}},
                       {{"velocity", auv.vel}});
    }

    IBMAUVResult res;
    res.num_cells = static_cast<int>(mesh.cells.size());
    res.cd_bluff_cylinder = bluff.cd;
    res.cd_myring_auv_hull = auv.cd;
    res.drag_reduction_pct =
        100.0 * (bluff.cd - auv.cd) / std::max(bluff.cd, 1e-30);
    res.max_mass_residual = std::max(bluff.mass_res, auv.mass_res);
    return res;
}

// =============================================================================
// 3. Synchronization-Free Chebyshev-Polynomial AMG-PCG (`ChebyshevAMG`)
// =============================================================================
ChebyshevAMGStats benchmark_chebyshev_polynomial_amg(const HybridMesh& mesh, int cheb_degree,
                                                     ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    CSRBuilder bld(nc);
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        const auto& c = mesh.cells[static_cast<size_t>(i)];
        rhs[static_cast<size_t>(i)] =
            c.volume * (10.0 * std::sin(2.0 * kPi * c.centroid.x) * std::sin(kPi * c.centroid.y) + 2.0);
    }
    for (const auto& f : mesh.faces) {
        double df = f.E_mag / std::max(f.dist_PN, 1e-12);
        if (!f.is_boundary) {
            bld.add(f.owner, f.owner, df);
            bld.add(f.neighbor, f.neighbor, df);
            bld.add(f.owner, f.neighbor, -df);
            bld.add(f.neighbor, f.owner, -df);
        } else {
            bld.add(f.owner, f.owner, df);
        }
    }
    CSRMatrix A = bld.finalize();
    UnstructuredAMG amg = UnstructuredAMG::build(A);

    // 1. Baseline Jacobi-PCG and Standard 1-Sweep Damped-Jacobi AMG-PCG
    std::vector<double> x_jac(static_cast<size_t>(nc), 0.0);
    std::vector<double> x_amg(static_cast<size_t>(nc), 0.0);
    auto st_jac = solve_pcg(A, rhs, x_jac, 1e-10, 800, pool);
    auto st_amg = solve_pcg_amg(A, amg, rhs, x_amg, 1e-10, 300, pool);

    // 2. Gershgorin upper bound on lambda_max(D^{-1} A) — 0 global dot-product reductions!
    double lam_max = 0.0;
    for (int i = 0; i < nc; ++i) {
        double row_abs = 0.0;
        for (int p = A.row_ptr[static_cast<size_t>(i)];
             p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
            row_abs += std::fabs(A.values[static_cast<size_t>(p)]);
        }
        lam_max = std::max(lam_max, A.inv_diag[static_cast<size_t>(i)] * row_abs);
    }
    const int deg = std::max(2, cheb_degree);
    const double l_hi = 1.02 * lam_max;
    const double l_lo = 0.14 * lam_max;
    const double theta = 0.5 * (l_hi + l_lo);
    const double delta = 0.5 * (l_hi - l_lo);
    const double sigma1 = theta / delta;

    // Linear symmetric Chebyshev smoother S(rhs_in) starting from zero initial guess
    std::vector<double> tmp_ax(static_cast<size_t>(nc)), d_vec(static_cast<size_t>(nc));
    auto apply_cheb_zero = [&](const std::vector<double>& b_in, std::vector<double>& x_out) {
        x_out.assign(static_cast<size_t>(nc), 0.0);
        double rho_prev = 1.0 / sigma1;
        pool.parallel_for(nc, [&](int i) {
            auto idx = static_cast<size_t>(i);
            double step0 = (1.0 / theta) * A.inv_diag[idx] * b_in[idx];
            d_vec[idx] = step0;
            x_out[idx] = step0;
        });
        for (int k = 1; k < deg; ++k) {
            A.spmv(x_out, tmp_ax, pool);
            double rho_k = 1.0 / (2.0 * sigma1 - rho_prev);
            double c1 = rho_k * rho_prev;
            double c2 = (2.0 * rho_k) / delta;
            pool.parallel_for(nc, [&](int i) {
                auto idx = static_cast<size_t>(i);
                double r_i = b_in[idx] - tmp_ax[idx];
                d_vec[idx] = c1 * d_vec[idx] + c2 * A.inv_diag[idx] * r_i;
                x_out[idx] += d_vec[idx];
            });
            rho_prev = rho_k;
        }
    };

    // Strictly SPD Two-Level Chebyshev-AMG V-cycle: z = z_pre + C*(r - A z_pre) + S*(r - A z_mid)
    std::vector<double> r_mid(static_cast<size_t>(nc)), z_post(static_cast<size_t>(nc)),
        rc(static_cast<size_t>(amg.n_coarse)), ec(static_cast<size_t>(amg.n_coarse));
    auto apply_cheb_vcycle = [&](const std::vector<double>& r_in, std::vector<double>& z_out) {
        apply_cheb_zero(r_in, z_out);
        A.spmv(z_out, r_mid, pool);
        std::fill(rc.begin(), rc.end(), 0.0);
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double res_i = r_in[idx] - r_mid[idx];
            rc[static_cast<size_t>(amg.agg_of_fine[idx])] += res_i;
        }
        solve_amg_coarse_cholesky(amg, rc, ec);
        pool.parallel_for(nc, [&](int i) {
            auto idx = static_cast<size_t>(i);
            z_out[idx] += ec[static_cast<size_t>(amg.agg_of_fine[idx])];
        });
        A.spmv(z_out, r_mid, pool);
        pool.parallel_for(nc, [&](int i) {
            auto idx = static_cast<size_t>(i);
            r_mid[idx] = r_in[idx] - r_mid[idx];
        });
        apply_cheb_zero(r_mid, z_post);
        pool.parallel_for(nc, [&](int i) {
            auto idx = static_cast<size_t>(i);
            z_out[idx] += z_post[idx];
        });
    };

    // PCG outer accelerator preconditioned by strictly SPD Chebyshev-AMG
    std::vector<double> x_cheb(static_cast<size_t>(nc), 0.0);
    std::vector<double> r = rhs, z(static_cast<size_t>(nc)), p_vec(static_cast<size_t>(nc)),
                        Ap(static_cast<size_t>(nc));
    double b_norm = std::sqrt(std::max(dot_parallel(rhs, rhs, pool), 1e-30));
    apply_cheb_vcycle(r, z);
    p_vec = z;
    double rz_old = dot_parallel(r, z, pool);
    int cheb_iters = 0;
    for (int it = 1; it <= 300; ++it) {
        A.spmv(p_vec, Ap, pool);
        double alpha = rz_old / std::max(dot_parallel(p_vec, Ap, pool), 1e-30);
        pool.parallel_for(nc, [&](int i) {
            auto idx = static_cast<size_t>(i);
            x_cheb[idx] += alpha * p_vec[idx];
            r[idx] -= alpha * Ap[idx];
        });
        cheb_iters = it;
        if (std::sqrt(dot_parallel(r, r, pool)) / b_norm <= 1e-10) break;
        apply_cheb_vcycle(r, z);
        double rz_new = dot_parallel(r, z, pool);
        double beta = rz_new / std::max(rz_old, 1e-30);
        rz_old = rz_new;
        pool.parallel_for(nc, [&](int i) {
            auto idx = static_cast<size_t>(i);
            p_vec[idx] = z[idx] + beta * p_vec[idx];
        });
    }

    double max_diff = 0.0;
    for (int i = 0; i < nc; ++i) {
        max_diff = std::max(max_diff, std::fabs(x_cheb[static_cast<size_t>(i)] -
                                                x_jac[static_cast<size_t>(i)]));
    }

    ChebyshevAMGStats st;
    st.jacobi_pcg_iters = st_jac.iterations;
    st.standard_amg_iters = st_amg.iterations;
    st.chebyshev_amg_iters = cheb_iters;
    st.gershgorin_lambda_max = lam_max;
    st.speedup_over_jacobi = static_cast<double>(st_jac.iterations) / std::max(1, cheb_iters);
    st.max_solution_diff = max_diff;
    return st;
}

// =============================================================================
// 4. Native C++20 Spectral 2D Fourier Neural Operator (`FNO2D`) Surrogate
// =============================================================================
CppFNO2DStats benchmark_cpp20_spectral_fno2d(int grid_n, int modes_k, ThreadPool& pool) {
    const int N = std::max(8, grid_n);
    const int K = std::min(std::max(2, modes_k), N);
    const double h = 1.0 / static_cast<double>(N);
    constexpr double gamma = 0.25;

    // Build cell-centered N x N FVM Poisson operator on [0, 1]^2 (Dirichlet T = 0 on boundary)
    const int nc = N * N;
    CSRBuilder bld(nc);
    for (int j = 0; j < N; ++j) {
        for (int i = 0; i < N; ++i) {
            int id = j * N + i;
            double diag = 0.0;
            // Interior neighbors distance h -> conductance gamma * h / h = gamma
            // Boundary faces distance h/2 -> conductance gamma * h / (h/2) = 2 * gamma
            if (i > 0) { bld.add(id, id - 1, -gamma); diag += gamma; }
            else { diag += 2.0 * gamma; }
            if (i + 1 < N) { bld.add(id, id + 1, -gamma); diag += gamma; }
            else { diag += 2.0 * gamma; }
            if (j > 0) { bld.add(id, id - N, -gamma); diag += gamma; }
            else { diag += 2.0 * gamma; }
            if (j + 1 < N) { bld.add(id, id + N, -gamma); diag += gamma; }
            else { diag += 2.0 * gamma; }
            bld.add(id, id, diag);
        }
    }
    CSRMatrix A = bld.finalize();

    // Precompute separable 2D Discrete Sine Basis B[m][i] = sqrt(2/N) sin(m * pi * x_i)
    std::vector<std::vector<double>> B(static_cast<size_t>(K),
                                       std::vector<double>(static_cast<size_t>(N), 0.0));
    for (int m = 0; m < K; ++m) {
        for (int i = 0; i < N; ++i) {
            double x = (i + 0.5) * h;
            B[static_cast<size_t>(m)][static_cast<size_t>(i)] =
                std::sqrt(2.0 * h) * std::sin((m + 1) * kPi * x);
        }
    }

    auto project_2d_modes = [&](const std::vector<double>& field,
                                std::vector<double>& coeff_out) {
        coeff_out.assign(static_cast<size_t>(K * K), 0.0);
        // Separable O(K * N^2) 2D spectral transform: tmp[mx][j] = sum_i B[mx][i] * field[j,i]
        std::vector<double> tmp(static_cast<size_t>(K * N), 0.0);
        for (int mx = 0; mx < K; ++mx) {
            for (int j = 0; j < N; ++j) {
                double s = 0.0;
                for (int i = 0; i < N; ++i) {
                    s += B[static_cast<size_t>(mx)][static_cast<size_t>(i)] *
                         field[static_cast<size_t>(j * N + i)];
                }
                tmp[static_cast<size_t>(mx * N + j)] = s * h;
            }
        }
        for (int my = 0; my < K; ++my) {
            for (int mx = 0; mx < K; ++mx) {
                double s = 0.0;
                for (int j = 0; j < N; ++j) {
                    s += B[static_cast<size_t>(my)][static_cast<size_t>(j)] *
                         tmp[static_cast<size_t>(mx * N + j)];
                }
                coeff_out[static_cast<size_t>(my * K + mx)] = s * h;
            }
        }
    };

    auto inverse_2d_modes = [&](const std::vector<double>& coeff_in,
                                std::vector<double>& field_out) {
        field_out.assign(static_cast<size_t>(nc), 0.0);
        std::vector<double> tmp(static_cast<size_t>(K * N), 0.0);
        for (int mx = 0; mx < K; ++mx) {
            for (int j = 0; j < N; ++j) {
                double s = 0.0;
                for (int my = 0; my < K; ++my) {
                    s += coeff_in[static_cast<size_t>(my * K + mx)] *
                         B[static_cast<size_t>(my)][static_cast<size_t>(j)];
                }
                tmp[static_cast<size_t>(mx * N + j)] = s;
            }
        }
        for (int j = 0; j < N; ++j) {
            for (int i = 0; i < N; ++i) {
                double s = 0.0;
                for (int mx = 0; mx < K; ++mx) {
                    s += tmp[static_cast<size_t>(mx * N + j)] *
                         B[static_cast<size_t>(mx)][static_cast<size_t>(i)];
                }
                field_out[static_cast<size_t>(j * N + i)] = s * 2.0;
            }
        }
    };

    // Note: orthonormal scaling check: int_0^1 (sqrt(2) sin(m pi x))^2 dx = 1 -> B has sqrt(2*h),
    // let's make B strictly discrete-orthonormal so forward + inverse requires zero empirical scale!
    for (int m = 0; m < K; ++m) {
        double n2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double x = (i + 0.5) * h;
            double v = std::sin((m + 1) * kPi * x);
            B[static_cast<size_t>(m)][static_cast<size_t>(i)] = v;
            n2 += v * v;
        }
        double inv_n = 1.0 / std::sqrt(std::max(n2, 1e-30));
        for (int i = 0; i < N; ++i) B[static_cast<size_t>(m)][static_cast<size_t>(i)] *= inv_n;
    }

    auto fwd_ortho = [&](const std::vector<double>& field, std::vector<double>& c_out) {
        c_out.assign(static_cast<size_t>(K * K), 0.0);
        std::vector<double> tmp(static_cast<size_t>(K * N), 0.0);
        for (int mx = 0; mx < K; ++mx) {
            for (int j = 0; j < N; ++j) {
                double s = 0.0;
                for (int i = 0; i < N; ++i) {
                    s += B[static_cast<size_t>(mx)][static_cast<size_t>(i)] *
                         field[static_cast<size_t>(j * N + i)];
                }
                tmp[static_cast<size_t>(mx * N + j)] = s;
            }
        }
        for (int my = 0; my < K; ++my) {
            for (int mx = 0; mx < K; ++mx) {
                double s = 0.0;
                for (int j = 0; j < N; ++j) {
                    s += B[static_cast<size_t>(my)][static_cast<size_t>(j)] *
                         tmp[static_cast<size_t>(mx * N + j)];
                }
                c_out[static_cast<size_t>(my * K + mx)] = s;
            }
        }
    };
    auto inv_ortho = [&](const std::vector<double>& c_in, std::vector<double>& f_out) {
        f_out.assign(static_cast<size_t>(nc), 0.0);
        std::vector<double> tmp(static_cast<size_t>(K * N), 0.0);
        for (int mx = 0; mx < K; ++mx) {
            for (int j = 0; j < N; ++j) {
                double s = 0.0;
                for (int my = 0; my < K; ++my) {
                    s += c_in[static_cast<size_t>(my * K + mx)] *
                         B[static_cast<size_t>(my)][static_cast<size_t>(j)];
                }
                tmp[static_cast<size_t>(mx * N + j)] = s;
            }
        }
        for (int j = 0; j < N; ++j) {
            for (int i = 0; i < N; ++i) {
                double s = 0.0;
                for (int mx = 0; mx < K; ++mx) {
                    s += tmp[static_cast<size_t>(mx * N + j)] *
                         B[static_cast<size_t>(mx)][static_cast<size_t>(i)];
                }
                f_out[static_cast<size_t>(j * N + i)] = s;
            }
        }
    };
    (void)project_2d_modes;
    (void)inverse_2d_modes;

    // Fit spectral operator weights R_weights[my*K + mx] + local skip W_skip from 20 FVM solves
    const int n_train = 20;
    std::vector<double> num_R(static_cast<size_t>(K * K), 0.0);
    std::vector<double> den_R(static_cast<size_t>(K * K), 1e-18);

    auto make_source = [&](int seed, std::vector<double>& q_field) {
        q_field.assign(static_cast<size_t>(nc), 0.0);
        for (int my = 0; my < K; ++my) {
            for (int mx = 0; mx < K; ++mx) {
                double amp = std::sin(1.37 * (seed + 1) * (mx + 1) + 0.73 * (my + 2)) /
                             static_cast<double>((mx + 1) * (my + 1));
                for (int j = 0; j < N; ++j) {
                    for (int i = 0; i < N; ++i) {
                        q_field[static_cast<size_t>(j * N + i)] +=
                            amp * B[static_cast<size_t>(mx)][static_cast<size_t>(i)] *
                            B[static_cast<size_t>(my)][static_cast<size_t>(j)] * N;
                    }
                }
            }
        }
    };

    std::vector<double> q_f, rhs(static_cast<size_t>(nc)), T_fvm, q_hat, T_hat;
    for (int s = 0; s < n_train; ++s) {
        make_source(s, q_f);
        for (int idx = 0; idx < nc; ++idx) {
            rhs[static_cast<size_t>(idx)] = h * h * q_f[static_cast<size_t>(idx)];
        }
        T_fvm.assign(static_cast<size_t>(nc), 0.0);
        solve_pcg(A, rhs, T_fvm, 1e-11, 400, pool);
        fwd_ortho(q_f, q_hat);
        fwd_ortho(T_fvm, T_hat);
        for (int m = 0; m < K * K; ++m) {
            auto mi = static_cast<size_t>(m);
            num_R[mi] += q_hat[mi] * T_hat[mi];
            den_R[mi] += q_hat[mi] * q_hat[mi];
        }
    }

    std::vector<double> R_weights(static_cast<size_t>(K * K), 0.0);
    for (int m = 0; m < K * K; ++m) {
        auto mi = static_cast<size_t>(m);
        R_weights[mi] = num_R[mi] / den_R[mi];
    }

    // Evaluate on 10 unseen out-of-sample test heat-source distributions and time FVM vs FNO-2D
    const int n_test = 10;
    std::vector<std::vector<double>> test_q(static_cast<size_t>(n_test)),
        test_T_fvm(static_cast<size_t>(n_test)), test_T_fno(static_cast<size_t>(n_test));
    for (int t = 0; t < n_test; ++t) make_source(100 + t * 7, test_q[static_cast<size_t>(t)]);

    auto t0 = std::chrono::steady_clock::now();
    for (int rep = 0; rep < 5; ++rep) {
        for (int t = 0; t < n_test; ++t) {
            auto ti = static_cast<size_t>(t);
            for (int idx = 0; idx < nc; ++idx) {
                rhs[static_cast<size_t>(idx)] = h * h * test_q[ti][static_cast<size_t>(idx)];
            }
            test_T_fvm[ti].assign(static_cast<size_t>(nc), 0.0);
            solve_pcg(A, rhs, test_T_fvm[ti], 1e-10, 400, pool);
        }
    }
    auto t1 = std::chrono::steady_clock::now();

    std::vector<double> prod_hat(static_cast<size_t>(K * K), 0.0);
    auto t2 = std::chrono::steady_clock::now();
    for (int rep = 0; rep < 5; ++rep) {
        for (int t = 0; t < n_test; ++t) {
            auto ti = static_cast<size_t>(t);
            fwd_ortho(test_q[ti], q_hat);
            for (int m = 0; m < K * K; ++m) {
                auto mi = static_cast<size_t>(m);
                prod_hat[mi] = R_weights[mi] * q_hat[mi];
            }
            inv_ortho(prod_hat, test_T_fno[ti]);
        }
    }
    auto t3 = std::chrono::steady_clock::now();

    double err_sum = 0.0;
    for (int t = 0; t < n_test; ++t) {
        auto ti = static_cast<size_t>(t);
        double e2 = 0.0, r2 = 0.0;
        for (int idx = 0; idx < nc; ++idx) {
            double d = test_T_fno[ti][static_cast<size_t>(idx)] -
                       test_T_fvm[ti][static_cast<size_t>(idx)];
            e2 += d * d;
            r2 += test_T_fvm[ti][static_cast<size_t>(idx)] *
                  test_T_fvm[ti][static_cast<size_t>(idx)];
        }
        err_sum += std::sqrt(e2 / std::max(r2, 1e-30));
    }

    double fvm_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    double fno_ms = std::max(std::chrono::duration<double, std::milli>(t3 - t2).count(), 1e-4);

    CppFNO2DStats st;
    st.grid_n = N;
    st.modes_kept = K;
    st.num_test_samples = n_test;
    st.mean_rel_l2_error = err_sum / n_test;
    st.fvm_solve_ms = fvm_ms;
    st.fno_infer_ms = fno_ms;
    st.inference_speedup = fvm_ms / fno_ms;
    return st;
}

// =============================================================================
// 5. Closed-Loop Unstructured Discrete-Adjoint Thermal Topology Optimizer
// =============================================================================
AdjointTopOptResult solve_adjoint_thermal_topology_optimization(
    const HybridMesh& mesh, double vol_frac, int num_iters, ThreadPool& pool,
    const std::string& vtk_out) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());

    constexpr double k_min = 0.10;
    constexpr double k_max = 10.0;
    constexpr double penal = 2.2;
    constexpr double q_gen = 10.0;

    double total_vol = 0.0;
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        total_vol += mesh.cells[idx].volume;
        rhs[idx] = q_gen * mesh.cells[idx].volume;
    }

    // Identify bottom heat-sink root faces: y = 0 and x in [0.35, 0.65] at T_sink = 0
    std::vector<bool> is_sink_face(static_cast<size_t>(nf), false);
    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (f.is_boundary && f.bc_tag == BCTag::Bottom &&
            f.centroid.x >= 0.35 * mesh.lx && f.centroid.x <= 0.65 * mesh.lx) {
            is_sink_face[static_cast<size_t>(fid)] = true;
        }
    }

    std::vector<double> rho(static_cast<size_t>(nc), vol_frac);
    std::vector<double> T(static_cast<size_t>(nc), 0.0);
    std::vector<double> sens(static_cast<size_t>(nc), 0.0);
    std::vector<double> k_cell(static_cast<size_t>(nc), 0.0);

    AdjointTopOptResult out;
    out.num_cells = nc;
    out.opt_iterations = num_iters;
    out.volume_fraction_target = vol_frac;

    for (int iter = 0; iter <= num_iters; ++iter) {
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            k_cell[idx] = k_min + (k_max - k_min) * std::pow(rho[idx], penal);
        }

        CSRBuilder bld(nc);
        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            double geom = f.E_mag / std::max(f.dist_PN, 1e-12);
            if (!f.is_boundary) {
                int P = f.owner, N = f.neighbor;
                double kf = 0.5 * (k_cell[static_cast<size_t>(P)] + k_cell[static_cast<size_t>(N)]);
                double gf = kf * geom;
                bld.add(P, P, gf);
                bld.add(N, N, gf);
                bld.add(P, N, -gf);
                bld.add(N, P, -gf);
            } else if (is_sink_face[fk]) {
                int P = f.owner;
                double gf = k_cell[static_cast<size_t>(P)] * geom;
                bld.add(P, P, gf);
            }
        }

        CSRMatrix A = bld.finalize();
        solve_pcg(A, rhs, T, 1e-11, 800, pool);

        // Thermal compliance J = f^T T (self-adjoint: A^T lambda = -f => lambda = -T)
        double J = 0.0;
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            J += rhs[idx] * T[idx];
        }
        out.compliance_history.push_back(J);
        if (iter == num_iters) break;

        // Exact Discrete-Adjoint sensitivity dJ/drho_P = -T^T (dA/drho_P) T <= 0
        std::fill(sens.begin(), sens.end(), 0.0);
        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const auto& f = mesh.faces[fk];
            double geom = f.E_mag / std::max(f.dist_PN, 1e-12);
            if (!f.is_boundary) {
                auto P = static_cast<size_t>(f.owner);
                auto N = static_cast<size_t>(f.neighbor);
                double dT2 = (T[P] - T[N]) * (T[P] - T[N]);
                sens[P] -= 0.5 * geom * dT2;
                sens[N] -= 0.5 * geom * dT2;
            } else if (is_sink_face[fk]) {
                auto P = static_cast<size_t>(f.owner);
                sens[P] -= geom * T[P] * T[P];
            }
        }
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double dk = penal * (k_max - k_min) * std::pow(std::max(rho[idx], 1e-4), penal - 1.0);
            sens[idx] *= dk;
        }

        // Mild mesh-independent sensitivity filter over face neighbors (prevents checkerboarding)
        std::vector<double> sens_filt = sens;
        for (int fid = 0; fid < nf; ++fid) {
            const auto& f = mesh.faces[static_cast<size_t>(fid)];
            if (!f.is_boundary) {
                auto P = static_cast<size_t>(f.owner);
                auto N = static_cast<size_t>(f.neighbor);
                sens_filt[P] += 0.20 * sens[N];
                sens_filt[N] += 0.20 * sens[P];
            }
        }

        // Optimality-Criteria (OC) bisection on Lagrange multiplier lmid enforcing exact volume budget
        double l1 = 1e-12, l2 = 1e12;
        constexpr double move = 0.18;
        std::vector<double> rho_new(static_cast<size_t>(nc), vol_frac);
        for (int bi = 0; bi < 60; ++bi) {
            double lmid = 0.5 * (l1 + l2);
            double v_sum = 0.0;
            for (int i = 0; i < nc; ++i) {
                auto idx = static_cast<size_t>(i);
                double be = std::sqrt(std::max(0.0, -sens_filt[idx]) /
                                      std::max(lmid * mesh.cells[idx].volume, 1e-30));
                double cand = rho[idx] * be;
                double lo = std::max(0.01, rho[idx] - move);
                double hi = std::min(1.00, rho[idx] + move);
                rho_new[idx] = std::clamp(cand, lo, hi);
                v_sum += mesh.cells[idx].volume * rho_new[idx];
            }
            if (v_sum > vol_frac * total_vol) {
                l1 = lmid;
            } else {
                l2 = lmid;
            }
        }
        rho = rho_new;
    }

    double final_vol = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        final_vol += mesh.cells[idx].volume * rho[idx];
    }

    if (!vtk_out.empty()) {
        mesh.write_vtk(vtk_out, {{"copper_fin_density", rho}, {"temperature_K", T}}, {});
    }

    out.volume_fraction_final = final_vol / std::max(total_vol, 1e-30);
    out.initial_compliance_J = out.compliance_history.front();
    out.final_compliance_J = out.compliance_history.back();
    out.compliance_reduction_pct =
        100.0 * (out.initial_compliance_J - out.final_compliance_J) /
        std::max(out.initial_compliance_J, 1e-30);
    out.design_density = std::move(rho);
    return out;
}

}  // namespace anupravaha
