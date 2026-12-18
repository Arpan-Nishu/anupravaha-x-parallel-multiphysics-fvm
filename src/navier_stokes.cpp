#include "anupravaha/navier_stokes.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "anupravaha/gradient.hpp"
#include "anupravaha/linalg.hpp"

namespace anupravaha {

namespace {

Vec2 sample_vector_wlsq(const HybridMesh& mesh, const std::vector<Vec2>& u,
                        const std::vector<Vec2>& grad_ux,
                        const std::vector<Vec2>& grad_uy, Vec2 q) {
    int best = 0;
    double best_d2 = std::numeric_limits<double>::max();
    for (size_t c = 0; c < mesh.cells.size(); ++c) {
        double d2 = norm2(mesh.cells[c].centroid - q);
        if (d2 < best_d2) {
            best_d2 = d2;
            best = static_cast<int>(c);
        }
    }
    size_t b = static_cast<size_t>(best);
    Vec2 dq = q - mesh.cells[b].centroid;
    return {u[b].x + dot(grad_ux[b], dq), u[b].y + dot(grad_uy[b], dq)};
}

void single_simple_step(const HybridMesh& mesh, const WLSQGradient& wlsq, double nu,
                        const std::vector<Vec2>& body_force, bool moving_top_lid,
                        double lid_u, double alpha_u, double alpha_p, FlowState& st,
                        ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());

    std::vector<double> ux(static_cast<size_t>(nc)), uy(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        ux[idx] = st.u[idx].x;
        uy[idx] = st.u[idx].y;
    }

    std::vector<Vec2> grad_ux(static_cast<size_t>(nc)), grad_uy(static_cast<size_t>(nc)),
        grad_p(static_cast<size_t>(nc));
    wlsq.compute(ux, grad_ux, pool);
    wlsq.compute(uy, grad_uy, pool);
    wlsq.compute(st.p, grad_p, pool);

    CSRBuilder mom_builder(nc);
    std::vector<double> aP_raw(static_cast<size_t>(nc), 0.0);
    std::vector<double> rhs_x(static_cast<size_t>(nc), 0.0);
    std::vector<double> rhs_y(static_cast<size_t>(nc), 0.0);

    const double gamma_ho = 0.85;  // Deferred high-order convective blending
    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (!f.is_boundary) {
            int P = f.owner;
            int N = f.neighbor;
            double mdot = st.mdot[static_cast<size_t>(fid)];
            double Df = nu * f.E_mag / f.dist_PN;
            double m_pos = std::max(mdot, 0.0);
            double m_neg = std::max(-mdot, 0.0);

            double dP = Df + m_pos;
            double dN = Df + m_neg;
            mom_builder.add(P, P, dP);
            mom_builder.add(P, N, -Df - m_neg);
            mom_builder.add(N, N, dN);
            mom_builder.add(N, P, -Df - m_pos);
            aP_raw[static_cast<size_t>(P)] += dP;
            aP_raw[static_cast<size_t>(N)] += dN;

            double lam = f.interp_lambda;
            Vec2 gux_f = grad_ux[static_cast<size_t>(P)] * (1.0 - lam) +
                         grad_ux[static_cast<size_t>(N)] * lam;
            Vec2 guy_f = grad_uy[static_cast<size_t>(P)] * (1.0 - lam) +
                         grad_uy[static_cast<size_t>(N)] * lam;

            double ux_upw = (mdot >= 0.0) ? ux[static_cast<size_t>(P)] : ux[static_cast<size_t>(N)];
            double uy_upw = (mdot >= 0.0) ? uy[static_cast<size_t>(P)] : uy[static_cast<size_t>(N)];
            double ux_hi = (1.0 - lam) * ux[static_cast<size_t>(P)] +
                           lam * ux[static_cast<size_t>(N)] + dot(gux_f, f.skew_vec);
            double uy_hi = (1.0 - lam) * uy[static_cast<size_t>(P)] +
                           lam * uy[static_cast<size_t>(N)] + dot(guy_f, f.skew_vec);

            double corr_x = -mdot * gamma_ho * (ux_hi - ux_upw) + nu * dot(gux_f, f.T_vec);
            double corr_y = -mdot * gamma_ho * (uy_hi - uy_upw) + nu * dot(guy_f, f.T_vec);
            rhs_x[static_cast<size_t>(P)] += corr_x;
            rhs_x[static_cast<size_t>(N)] -= corr_x;
            rhs_y[static_cast<size_t>(P)] += corr_y;
            rhs_y[static_cast<size_t>(N)] -= corr_y;
        } else {
            int P = f.owner;
            double Db = nu * f.E_mag / f.dist_PN;
            mom_builder.add(P, P, Db);
            aP_raw[static_cast<size_t>(P)] += Db;

            Vec2 ub{0.0, 0.0};
            if (moving_top_lid && f.bc_tag == BCTag::Top) {
                ub.x = lid_u;
            }
            rhs_x[static_cast<size_t>(P)] +=
                Db * ub.x + nu * dot(grad_ux[static_cast<size_t>(P)], f.T_vec);
            rhs_y[static_cast<size_t>(P)] +=
                Db * ub.y + nu * dot(grad_uy[static_cast<size_t>(P)], f.T_vec);
        }
    }

    std::vector<double> r_tilde(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        double ap = std::max(aP_raw[idx], 1e-16);
        double relax_diag = ((1.0 - alpha_u) / alpha_u) * ap;
        mom_builder.add(i, i, relax_diag);
        double ap_tilde = ap / alpha_u;
        double vol = mesh.cells[idx].volume;
        r_tilde[idx] = vol / ap_tilde;

        rhs_x[idx] += relax_diag * ux[idx] - vol * grad_p[idx].x + vol * body_force[idx].x;
        rhs_y[idx] += relax_diag * uy[idx] - vol * grad_p[idx].y + vol * body_force[idx].y;
    }

    CSRMatrix A_mom = mom_builder.finalize();
    std::vector<double> ux_star = ux;
    std::vector<double> uy_star = uy;
    solve_bicgstab(A_mom, rhs_x, ux_star, 1e-7, 250, pool);
    solve_bicgstab(A_mom, rhs_y, uy_star, 1e-7, 250, pool);

    // Rhie-Chow face mass fluxes + SPD pressure-correction Poisson assembly (cell 0 pinned)
    CSRBuilder pp_builder(nc);
    pp_builder.set_pinned_row(0, 1.0);
    std::vector<double> rhs_pp(static_cast<size_t>(nc), 0.0);
    std::vector<double> mdot_star(static_cast<size_t>(nf), 0.0);
    std::vector<double> df_face(static_cast<size_t>(nf), 0.0);

    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (f.is_boundary) {
            mdot_star[static_cast<size_t>(fid)] = 0.0;
            continue;
        }
        int P = f.owner;
        int N = f.neighbor;
        double lam = f.interp_lambda;
        Vec2 u_bar_star{(1.0 - lam) * ux_star[static_cast<size_t>(P)] +
                            lam * ux_star[static_cast<size_t>(N)],
                        (1.0 - lam) * uy_star[static_cast<size_t>(P)] +
                            lam * uy_star[static_cast<size_t>(N)]};
        Vec2 u_bar_old{(1.0 - lam) * ux[static_cast<size_t>(P)] +
                           lam * ux[static_cast<size_t>(N)],
                       (1.0 - lam) * uy[static_cast<size_t>(P)] +
                           lam * uy[static_cast<size_t>(N)]};
        Vec2 gp_bar = grad_p[static_cast<size_t>(P)] * (1.0 - lam) +
                      grad_p[static_cast<size_t>(N)] * lam;

        double r_bar = (1.0 - lam) * r_tilde[static_cast<size_t>(P)] +
                       lam * r_tilde[static_cast<size_t>(N)];
        double df = r_bar * (f.E_mag / f.dist_PN);
        df_face[static_cast<size_t>(fid)] = df;

        double p_diff = st.p[static_cast<size_t>(N)] - st.p[static_cast<size_t>(P)];
        double rc_diss = -df * (p_diff - dot(gp_bar, f.d_PN));
        double majumdar =
            (1.0 - alpha_u) * (st.mdot[static_cast<size_t>(fid)] - dot(u_bar_old, f.area_vec));
        double mf = dot(u_bar_star, f.area_vec) + rc_diss + majumdar;
        mdot_star[static_cast<size_t>(fid)] = mf;

        if (P != 0) rhs_pp[static_cast<size_t>(P)] -= mf;
        if (N != 0) rhs_pp[static_cast<size_t>(N)] += mf;

        if (P != 0 && N != 0) {
            pp_builder.add(P, P, df);
            pp_builder.add(P, N, -df);
            pp_builder.add(N, N, df);
            pp_builder.add(N, P, -df);
        } else if (P == 0 && N != 0) {
            pp_builder.add(N, N, df);
        } else if (N == 0 && P != 0) {
            pp_builder.add(P, P, df);
        }
    }

    double mass_imb = 0.0;
    for (int i = 1; i < nc; ++i) {
        mass_imb += rhs_pp[static_cast<size_t>(i)] * rhs_pp[static_cast<size_t>(i)];
    }
    st.mass_residual = std::sqrt(mass_imb / std::max(1, nc));

    CSRMatrix A_pp = pp_builder.finalize();
    std::vector<double> p_prime(static_cast<size_t>(nc), 0.0);
    solve_pcg(A_pp, rhs_pp, p_prime, 1e-8, 500, pool);

    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (f.is_boundary) {
            st.mdot[static_cast<size_t>(fid)] = 0.0;
        } else {
            st.mdot[static_cast<size_t>(fid)] =
                mdot_star[static_cast<size_t>(fid)] -
                df_face[static_cast<size_t>(fid)] *
                    (p_prime[static_cast<size_t>(f.neighbor)] -
                     p_prime[static_cast<size_t>(f.owner)]);
        }
    }

    std::vector<Vec2> grad_pp(static_cast<size_t>(nc));
    wlsq.compute(p_prime, grad_pp, pool);

    double p_mean = 0.0, total_vol = 0.0;
    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        st.u[idx].x = ux_star[idx] - r_tilde[idx] * grad_pp[idx].x;
        st.u[idx].y = uy_star[idx] - r_tilde[idx] * grad_pp[idx].y;
        st.p[idx] += alpha_p * p_prime[idx];
        p_mean += st.p[idx] * mesh.cells[idx].volume;
        total_vol += mesh.cells[idx].volume;
    }
    p_mean /= std::max(total_vol, 1e-30);
    for (int i = 0; i < nc; ++i) {
        st.p[static_cast<size_t>(i)] -= p_mean;
    }
}

}  // namespace

FlowState solve_incompressible_simple(
    const HybridMesh& mesh, double nu, const std::vector<Vec2>& body_force,
    bool moving_top_lid, double lid_u, int max_outer_iters, double mass_tol,
    ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    WLSQGradient wlsq(mesh);

    FlowState st;
    st.u.assign(static_cast<size_t>(nc), {0.0, 0.0});
    st.p.assign(static_cast<size_t>(nc), 0.0);
    st.mdot.assign(static_cast<size_t>(nf), 0.0);

    for (int iter = 1; iter <= max_outer_iters; ++iter) {
        std::vector<Vec2> u_prev = st.u;
        single_simple_step(mesh, wlsq, nu, body_force, moving_top_lid, lid_u, 0.72, 0.25, st,
                           pool);
        st.outer_iters = iter;

        double du2 = 0.0;
        for (int i = 0; i < nc; ++i) {
            du2 += norm2(st.u[static_cast<size_t>(i)] - u_prev[static_cast<size_t>(i)]);
        }
        double du_rms = std::sqrt(du2 / std::max(1, nc));
        if (iter > 40 && st.mass_residual < mass_tol && du_rms < mass_tol) {
            break;
        }
    }
    return st;
}

CavityResult solve_lid_driven_cavity(const HybridMesh& mesh, double reynolds,
                                     int max_outer_iters, double mass_tol,
                                     ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    std::vector<Vec2> zero_force(static_cast<size_t>(nc), {0.0, 0.0});
    double nu = 1.0 / reynolds;
    FlowState st = solve_incompressible_simple(mesh, nu, zero_force, true, 1.0,
                                               max_outer_iters, mass_tol, pool);

    WLSQGradient wlsq(mesh);
    std::vector<double> ux(static_cast<size_t>(nc)), uy(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        ux[static_cast<size_t>(i)] = st.u[static_cast<size_t>(i)].x;
        uy[static_cast<size_t>(i)] = st.u[static_cast<size_t>(i)].y;
    }
    std::vector<Vec2> gux, guy;
    wlsq.compute(ux, gux, pool);
    wlsq.compute(uy, guy, pool);

    // Ghia, Ghia & Shin (J. Comput. Phys. 48, 387-411, 1982) Re=100 & Re=400 tables
    const std::vector<double> ghia_y = {0.0000, 0.0547, 0.0625, 0.0703, 0.1016, 0.1719,
                                        0.2813, 0.4531, 0.5000, 0.6172, 0.7344, 0.8516,
                                        0.9531, 0.9609, 0.9688, 0.9766, 1.0000};
    const std::vector<double> ghia_u100 = {
        0.00000,  -0.03717, -0.04192, -0.04775, -0.06434, -0.10150,
        -0.15662, -0.21090, -0.20581, -0.13641, 0.00332,  0.23151,
        0.68717,  0.73722,  0.78871,  0.84123,  1.00000};
    const std::vector<double> ghia_u400 = {
        0.00000,  -0.08186, -0.09266, -0.10338, -0.14612, -0.24299,
        -0.32726, -0.17119, -0.11477, 0.02135,  0.16256,  0.29093,
        0.55892,  0.61756,  0.68439,  0.75837,  1.00000};

    const std::vector<double> ghia_x = {0.0000, 0.0625, 0.0703, 0.0781, 0.0938, 0.1563,
                                        0.2266, 0.2344, 0.5000, 0.8047, 0.8594, 0.9063,
                                        0.9453, 0.9531, 0.9609, 0.9688, 1.0000};
    const std::vector<double> ghia_v100 = {
        0.00000,  0.09233,  0.10091,  0.10890,  0.12317,  0.16077,
        0.17507,  0.17527,  0.05454,  -0.24533, -0.22445, -0.16914,
        -0.10313, -0.08864, -0.07391, -0.05906, 0.00000};
    const std::vector<double> ghia_v400 = {
        0.00000,  0.18360,  0.19713,  0.20920,  0.22965,  0.28124,
        0.30203,  0.30174,  0.05186,  -0.38598, -0.44993, -0.33827,
        -0.22847, -0.19254, -0.15663, -0.12146, 0.00000};

    const auto& ref_u = (std::fabs(reynolds - 400.0) < 50.0) ? ghia_u400 : ghia_u100;
    const auto& ref_v = (std::fabs(reynolds - 400.0) < 50.0) ? ghia_v400 : ghia_v100;

    CavityResult res;
    res.reynolds = reynolds;
    res.outer_iters = st.outer_iters;
    res.final_mass_residual = st.mass_residual;
    res.velocity = st.u;
    res.pressure = st.p;

    double u_err2 = 0.0;
    for (size_t k = 0; k < ghia_y.size(); ++k) {
        double y = ghia_y[k];
        double u_sim = (y <= 1e-12) ? 0.0
                                    : ((y >= 1.0 - 1e-12)
                                           ? 1.0
                                           : sample_vector_wlsq(mesh, st.u, gux, guy, {0.5, y}).x);
        res.u_centerline.push_back({y, u_sim, ref_u[k]});
        double d = u_sim - ref_u[k];
        u_err2 += d * d;
    }
    res.ghia_u_rmse = std::sqrt(u_err2 / static_cast<double>(ghia_y.size()));

    double v_err2 = 0.0;
    for (size_t k = 0; k < ghia_x.size(); ++k) {
        double x = ghia_x[k];
        double v_sim = (x <= 1e-12 || x >= 1.0 - 1e-12)
                           ? 0.0
                           : sample_vector_wlsq(mesh, st.u, gux, guy, {x, 0.5}).y;
        res.v_centerline.push_back({x, v_sim, ref_v[k]});
        double d = v_sim - ref_v[k];
        v_err2 += d * d;
    }
    res.ghia_v_rmse = std::sqrt(v_err2 / static_cast<double>(ghia_x.size()));
    return res;
}

NaturalConvectionResult solve_natural_convection_cylinder(
    const HybridMesh& mesh, double rayleigh, double prandtl, int max_outer_iters,
    double tol, ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    WLSQGradient wlsq(mesh);

    FlowState st;
    st.u.assign(static_cast<size_t>(nc), {0.0, 0.0});
    st.p.assign(static_cast<size_t>(nc), 0.0);
    st.mdot.assign(static_cast<size_t>(nf), 0.0);

    std::vector<double> T(static_cast<size_t>(nc), 0.25);
    std::vector<Vec2> grad_T(static_cast<size_t>(nc), {0.0, 0.0});
    std::vector<Vec2> body_force(static_cast<size_t>(nc), {0.0, 0.0});

    const double nu = prandtl;
    const double alpha_th = 1.0;
    const double alpha_T_relax = 0.85;
    const double alpha_u_nc = (rayleigh >= 5e4) ? 0.62 : 0.72;
    const double alpha_p_nc = (rayleigh >= 5e4) ? 0.20 : 0.25;

    int final_iter = 0;
    for (int iter = 1; iter <= max_outer_iters; ++iter) {
        final_iter = iter;
        std::vector<double> T_prev = T;

        // 1. Update Boussinesq body force f_b = (0, Ra * Pr * (T - 0.5))
        for (int i = 0; i < nc; ++i) {
            size_t idx = static_cast<size_t>(i);
            body_force[idx] = {0.0, rayleigh * prandtl * (T[idx] - 0.5)};
        }

        // 2. Momentum + Rhie-Chow pressure-correction step
        single_simple_step(mesh, wlsq, nu, body_force, false, 0.0, alpha_u_nc, alpha_p_nc,
                           st, pool);

        // 3. Coupled Energy equation on hybrid Tri+Quad mesh
        wlsq.compute(T, grad_T, pool);
        CSRBuilder t_builder(nc);
        std::vector<double> aP_T(static_cast<size_t>(nc), 0.0);
        std::vector<double> rhs_T(static_cast<size_t>(nc), 0.0);

        for (int fid = 0; fid < nf; ++fid) {
            const auto& f = mesh.faces[static_cast<size_t>(fid)];
            if (!f.is_boundary) {
                int P = f.owner;
                int N = f.neighbor;
                double mdot = st.mdot[static_cast<size_t>(fid)];
                double Df = alpha_th * f.E_mag / f.dist_PN;
                double m_pos = std::max(mdot, 0.0);
                double m_neg = std::max(-mdot, 0.0);

                t_builder.add(P, P, Df + m_pos);
                t_builder.add(P, N, -Df - m_neg);
                t_builder.add(N, N, Df + m_neg);
                t_builder.add(N, P, -Df - m_pos);
                aP_T[static_cast<size_t>(P)] += Df + m_pos;
                aP_T[static_cast<size_t>(N)] += Df + m_neg;

                double lam = f.interp_lambda;
                Vec2 gT_f = grad_T[static_cast<size_t>(P)] * (1.0 - lam) +
                            grad_T[static_cast<size_t>(N)] * lam;
                double T_upw = (mdot >= 0.0) ? T[static_cast<size_t>(P)] : T[static_cast<size_t>(N)];
                double T_hi = (1.0 - lam) * T[static_cast<size_t>(P)] +
                              lam * T[static_cast<size_t>(N)] + dot(gT_f, f.skew_vec);
                double corr = -mdot * 0.85 * (T_hi - T_upw) + alpha_th * dot(gT_f, f.T_vec);
                rhs_T[static_cast<size_t>(P)] += corr;
                rhs_T[static_cast<size_t>(N)] -= corr;
            } else {
                int P = f.owner;
                double Db = alpha_th * f.E_mag / f.dist_PN;
                double Tb = (f.bc_tag == BCTag::InnerHotCylinder) ? 1.0 : 0.0;
                t_builder.add(P, P, Db);
                aP_T[static_cast<size_t>(P)] += Db;
                rhs_T[static_cast<size_t>(P)] +=
                    Db * Tb + alpha_th * dot(grad_T[static_cast<size_t>(P)], f.T_vec);
            }
        }

        for (int i = 0; i < nc; ++i) {
            size_t idx = static_cast<size_t>(i);
            double relax = ((1.0 - alpha_T_relax) / alpha_T_relax) * std::max(aP_T[idx], 1e-16);
            t_builder.add(i, i, relax);
            rhs_T[idx] += relax * T[idx];
        }

        CSRMatrix A_T = t_builder.finalize();
        solve_bicgstab(A_T, rhs_T, T, 1e-8, 300, pool);

        double dT2 = 0.0;
        for (int i = 0; i < nc; ++i) {
            size_t idx = static_cast<size_t>(i);
            T[idx] = std::clamp(T[idx], 0.0, 1.0);
            double d = T[idx] - T_prev[idx];
            dT2 += d * d;
        }
        double dT_rms = std::sqrt(dT2 / std::max(1, nc));
        if (iter > 60 && dT_rms < tol && st.mass_residual < tol * 10.0) {
            break;
        }
    }

    wlsq.compute(T, grad_T, pool);
    double q_hot = 0.0, perim_hot = 0.0, q_cold = 0.0;
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) continue;
        int P = f.owner;
        double Db = alpha_th * f.E_mag / f.dist_PN;
        if (f.bc_tag == BCTag::InnerHotCylinder) {
            // Heat entering fluid from hot inner square cylinder (Tb = 1)
            double qf = Db * (1.0 - T[static_cast<size_t>(P)]) +
                        alpha_th * dot(grad_T[static_cast<size_t>(P)], f.T_vec);
            q_hot += qf;
            perim_hot += f.area;
        } else {
            // Heat leaving fluid into cold outer square enclosure (Tb = 0)
            double qf = Db * (T[static_cast<size_t>(P)] - 0.0) -
                        alpha_th * dot(grad_T[static_cast<size_t>(P)], f.T_vec);
            q_cold += qf;
        }
    }
    // Wait: check cross-diffusion sign on boundary flux!
    // In energy balance: sum_interior + sum_boundary (-alpha_th * grad(T)_f . S_f) = 0
    // where grad(T)_f . S_f = (E_mag / dist_PN)*(Tb - T_P) + grad(T)_P . T_vec.
    // Recompute exact discrete boundary diffusive flux consistent with matrix assembly:
    q_hot = 0.0;
    q_cold = 0.0;
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) continue;
        int P = f.owner;
        double Db = alpha_th * f.E_mag / f.dist_PN;
        double Tb = (f.bc_tag == BCTag::InnerHotCylinder) ? 1.0 : 0.0;
        // Outward diffusive heat flux INTO boundary (-k grad T . S_f = -alpha_th * [(Tb - TP)*E/d + gradT . T_vec])
        double flux_into_fluid = Db * (Tb - T[static_cast<size_t>(P)]) +
                                 alpha_th * dot(grad_T[static_cast<size_t>(P)], f.T_vec);
        if (f.bc_tag == BCTag::InnerHotCylinder) {
            q_hot += flux_into_fluid;
        } else {
            q_cold += -flux_into_fluid;
        }
    }

    double umax = 0.0;
    for (const auto& v : st.u) {
        umax = std::max(umax, norm(v));
    }

    NaturalConvectionResult res;
    res.rayleigh = rayleigh;
    res.prandtl = prandtl;
    res.outer_iters = final_iter;
    res.q_hot = q_hot;
    res.q_cold = q_cold;
    res.nu_hot = q_hot / std::max(perim_hot, 1e-30);
    res.energy_balance_rel_err = std::fabs(q_hot - q_cold) / std::max(std::fabs(q_hot), 1e-30);
    res.max_velocity = umax;
    res.velocity = st.u;
    res.pressure = st.p;
    res.temperature = T;
    return res;
}

}  // namespace anupravaha
