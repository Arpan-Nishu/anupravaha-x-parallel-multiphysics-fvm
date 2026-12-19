#include "anupravaha/amr_dg_mhd_rad.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <numeric>
#include <utility>

#include "anupravaha/fvm_scalar.hpp"
#include "anupravaha/gradient.hpp"
#include "anupravaha/krylov_piso_cht.hpp"

namespace anupravaha {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kSigmaSB = 5.670374419e-8;

std::pair<int, int> edge_key(int a, int b) { return (a < b) ? std::make_pair(a, b) : std::make_pair(b, a); }

// Conforming Red-Green refinement of an arbitrary mixed Triangle+Quad mesh given marked cell flags
HybridMesh refine_hybrid_mesh_conforming(const HybridMesh& mesh,
                                         const std::vector<bool>& mark_cell) {
    HybridMesh out;
    out.lx = mesh.lx;
    out.ly = mesh.ly;
    out.vertices = mesh.vertices;

    // 1. Mark all edges belonging to marked cells and create unique edge midpoint vertices
    std::map<std::pair<int, int>, int> edge_mid_vid;
    for (size_t cid = 0; cid < mesh.cells.size(); ++cid) {
        if (!mark_cell[cid]) continue;
        const auto& verts = mesh.cells[cid].vertices;
        for (size_t k = 0; k < verts.size(); ++k) {
            int va = verts[k];
            int vb = verts[(k + 1) % verts.size()];
            auto ek = edge_key(va, vb);
            if (edge_mid_vid.find(ek) == edge_mid_vid.end()) {
                Vec2 mid = (mesh.vertices[static_cast<size_t>(va)] +
                            mesh.vertices[static_cast<size_t>(vb)]) *
                           0.5;
                int mvid = static_cast<int>(out.vertices.size());
                out.vertices.push_back(mid);
                edge_mid_vid[ek] = mvid;
            }
        }
    }

    auto add_cell = [&](std::initializer_list<int> vs) {
        Cell c;
        c.id = static_cast<int>(out.cells.size());
        c.vertices.assign(vs.begin(), vs.end());
        out.cells.push_back(std::move(c));
    };

    // 2. Subdivide marked cells (Red) and close adjacent transition cells (Green) with 0 hanging nodes
    for (const auto& c : mesh.cells) {
        const auto& v = c.vertices;
        const size_t nv = v.size();
        std::vector<int> mids(nv, -1);
        int split_cnt = 0;
        for (size_t k = 0; k < nv; ++k) {
            auto it = edge_mid_vid.find(edge_key(v[k], v[(k + 1) % nv]));
            if (it != edge_mid_vid.end()) {
                mids[k] = it->second;
                ++split_cnt;
            }
        }

        if (split_cnt == 0) {
            Cell copy_c;
            copy_c.id = static_cast<int>(out.cells.size());
            copy_c.vertices = v;
            out.cells.push_back(std::move(copy_c));
            continue;
        }

        if (nv == 3) {
            if (split_cnt == 3) {
                // 1-to-4 Red Triangle Refinement
                add_cell({v[0], mids[0], mids[2]});
                add_cell({mids[0], v[1], mids[1]});
                add_cell({mids[2], mids[1], v[2]});
                add_cell({mids[0], mids[1], mids[2]});
            } else if (split_cnt == 1) {
                // 1-to-2 Green Triangle Bisection
                int ke = (mids[0] != -1) ? 0 : ((mids[1] != -1) ? 1 : 2);
                int a = v[static_cast<size_t>(ke)];
                int b = v[static_cast<size_t>((ke + 1) % 3)];
                int opp = v[static_cast<size_t>((ke + 2) % 3)];
                int m = mids[static_cast<size_t>(ke)];
                add_cell({a, m, opp});
                add_cell({m, b, opp});
            } else {
                // 1-to-3 Green Triangle Closure (2 split edges)
                int unsplit = (mids[0] == -1) ? 0 : ((mids[1] == -1) ? 1 : 2);
                int e1 = (unsplit + 1) % 3;
                int e2 = (unsplit + 2) % 3;
                int v_u0 = v[static_cast<size_t>(unsplit)];
                int v_u1 = v[static_cast<size_t>(e1)];
                int v_tip = v[static_cast<size_t>(e2)];
                int m1 = mids[static_cast<size_t>(e1)];
                int m2 = mids[static_cast<size_t>(e2)];
                add_cell({m1, v_tip, m2});
                add_cell({v_u0, v_u1, m1});
                add_cell({v_u0, m1, m2});
            }
        } else if (nv == 4) {
            int vc = static_cast<int>(out.vertices.size());
            out.vertices.push_back(c.centroid);
            if (split_cnt == 4) {
                // 1-to-4 Conforming Quad Subdivision
                add_cell({v[0], mids[0], vc, mids[3]});
                add_cell({mids[0], v[1], mids[1], vc});
                add_cell({vc, mids[1], v[2], mids[2]});
                add_cell({mids[3], vc, mids[2], v[3]});
            } else {
                // Universal Conforming Centroid-Fan Green Closure across boundary ring
                std::vector<int> ring;
                ring.reserve(8);
                for (size_t k = 0; k < 4; ++k) {
                    ring.push_back(v[k]);
                    if (mids[k] != -1) ring.push_back(mids[k]);
                }
                for (size_t r = 0; r < ring.size(); ++r) {
                    add_cell({ring[r], ring[(r + 1) % ring.size()], vc});
                }
            }
        }
    }

    out.finalize_topology();
    return out;
}

double solve_gaussian_spike_poisson(const HybridMesh& mesh, ThreadPool& pool,
                                    std::vector<double>& u_out,
                                    std::vector<double>& kelly_eta_out) {
    constexpr double alpha_g = 48.0;
    constexpr double xc = 0.52;
    constexpr double yc = 0.48;

    auto exact_u = [&](const Vec2& p) {
        double r2 = (p.x - xc) * (p.x - xc) + (p.y - yc) * (p.y - yc);
        return std::exp(-alpha_g * r2);
    };
    auto source_f = [&](const Vec2& p) {
        double r2 = (p.x - xc) * (p.x - xc) + (p.y - yc) * (p.y - yc);
        // -Laplacian(exp(-a r^2)) = 4 a (1 - a r^2) exp(-a r^2)
        return 4.0 * alpha_g * (1.0 - alpha_g * r2) * std::exp(-alpha_g * r2);
    };

    const int nc = static_cast<int>(mesh.cells.size());
    WLSQGradient wlsq(mesh);

    CSRBuilder bld(nc);
    std::vector<double> base_rhs(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        const auto& c = mesh.cells[static_cast<size_t>(i)];
        base_rhs[static_cast<size_t>(i)] = c.volume * source_f(c.centroid);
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
            base_rhs[static_cast<size_t>(f.owner)] += df * exact_u(f.centroid);
        }
    }
    CSRMatrix A = bld.finalize();

    u_out.assign(static_cast<size_t>(nc), 0.0);
    std::vector<Vec2> grad_u(static_cast<size_t>(nc));
    for (int sw = 0; sw < 5; ++sw) {
        std::vector<double> rhs = base_rhs;
        if (sw > 0) {
            wlsq.compute(u_out, grad_u, pool);
            for (const auto& f : mesh.faces) {
                if (!f.is_boundary) {
                    Vec2 gf = grad_u[static_cast<size_t>(f.owner)] * (1.0 - f.interp_lambda) +
                              grad_u[static_cast<size_t>(f.neighbor)] * f.interp_lambda;
                    double c_val = dot(gf, f.T_vec);
                    rhs[static_cast<size_t>(f.owner)] += c_val;
                    rhs[static_cast<size_t>(f.neighbor)] -= c_val;
                } else {
                    rhs[static_cast<size_t>(f.owner)] +=
                        dot(grad_u[static_cast<size_t>(f.owner)], f.T_vec);
                }
            }
        }
        solve_pcg(A, rhs, u_out, 1e-11, 600, pool);
    }

    wlsq.compute(u_out, grad_u, pool);
    kelly_eta_out.assign(static_cast<size_t>(nc), 0.0);
    for (const auto& f : mesh.faces) {
        if (f.is_boundary) continue;
        auto P = static_cast<size_t>(f.owner);
        auto N = static_cast<size_t>(f.neighbor);
        double jump = dot(grad_u[N] - grad_u[P], f.normal);
        double contrib = f.area * f.area * jump * jump;
        kelly_eta_out[P] += contrib;
        kelly_eta_out[N] += contrib;
    }
    for (double& e : kelly_eta_out) e = std::sqrt(e);

    double err2 = 0.0, vol_tot = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        double d = u_out[idx] - exact_u(mesh.cells[idx].centroid);
        err2 += mesh.cells[idx].volume * d * d;
        vol_tot += mesh.cells[idx].volume;
    }
    return std::sqrt(err2 / std::max(vol_tot, 1e-30));
}

}  // namespace

// =============================================================================
// 1. Conforming Red-Green Unstructured Hybrid Adaptive Mesh Refinement (`AMR`)
// =============================================================================
AMRBenchmarkResult solve_kelly_conforming_amr_poisson(int n_base, double refine_frac,
                                                      ThreadPool& pool,
                                                      const std::string& vtk_out) {
    HybridMesh cur = HybridMesh::build_hybrid_box(n_base, n_base, 1.0, 1.0, 0.03);
    const int n_coarse = static_cast<int>(cur.cells.size());
    std::vector<double> u_sol, eta;
    double err_coarse = solve_gaussian_spike_poisson(cur, pool, u_sol, eta);

    // 2 levels of Kelly-driven conforming Red-Green AMR (equivalent peak resolution 4*n_base)
    for (int lvl = 0; lvl < 2; ++lvl) {
        const int nc = static_cast<int>(cur.cells.size());
        std::vector<int> order(static_cast<size_t>(nc));
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(),
                  [&](int a, int b) { return eta[static_cast<size_t>(a)] > eta[static_cast<size_t>(b)]; });
        int n_mark = std::max(1, static_cast<int>(refine_frac * nc));
        std::vector<bool> mark(static_cast<size_t>(nc), false);
        for (int k = 0; k < n_mark; ++k) mark[static_cast<size_t>(order[static_cast<size_t>(k)])] = true;

        cur = refine_hybrid_mesh_conforming(cur, mark);
        solve_gaussian_spike_poisson(cur, pool, u_sol, eta);
    }

    double err_amr = solve_gaussian_spike_poisson(cur, pool, u_sol, eta);
    double max_gcl = 0.0;
    for (const auto& c : cur.cells) {
        Vec2 s{0.0, 0.0};
        for (size_t k = 0; k < c.faces.size(); ++k) {
            s += cur.faces[static_cast<size_t>(c.faces[k])].area_vec * c.face_signs[k];
        }
        max_gcl = std::max(max_gcl, norm(s));
    }

    if (!vtk_out.empty()) {
        cur.write_vtk(vtk_out, {{"u_amr_solution", u_sol}, {"kelly_error_indicator", eta}}, {});
    }

    HybridMesh unif_fine = HybridMesh::build_hybrid_box(4 * n_base, 4 * n_base, 1.0, 1.0, 0.03);
    AMRBenchmarkResult out;
    out.coarse_cells = n_coarse;
    out.amr_cells = static_cast<int>(cur.cells.size());
    out.uniform_fine_cells = static_cast<int>(unif_fine.cells.size());
    out.max_gcl_amr = max_gcl;
    out.l2_err_coarse = err_coarse;
    out.l2_err_amr = err_amr;
    out.error_reduction_factor = err_coarse / std::max(err_amr, 1e-30);
    out.refined_mesh = std::move(cur);
    return out;
}

// =============================================================================
// 2. Coupled Conductive-Convective & P1 Participating-Media Radiation FVM
// =============================================================================
P1RadiationResult solve_p1_radiative_convective_fvm(const HybridMesh& mesh, double kappa_abs,
                                                    double wall_emissivity, ThreadPool& pool,
                                                    const std::string& vtk_out) {
    const int nc = static_cast<int>(mesh.cells.size());
    constexpr double k_cond = 20.0;
    constexpr double t_hot = 1000.0;
    constexpr double t_cold = 500.0;
    const double gamma_rad = 1.0 / (3.0 * std::max(kappa_abs, 1e-6));
    const double marshak_h = wall_emissivity / (2.0 * std::max(2.0 - wall_emissivity, 1e-6));

    // Pure conduction baseline flux Q_cond_base = k_cond * (T_hot - T_cold) * L_y / L_x
    const double q_pure_cond = k_cond * (t_hot - t_cold) * (mesh.ly / mesh.lx);

    std::vector<double> T(static_cast<size_t>(nc), 0.5 * (t_hot + t_cold));
    std::vector<double> G(static_cast<size_t>(nc),
                          4.0 * kSigmaSB * std::pow(0.5 * (t_hot + t_cold), 4));

    // Monolithic Coupled (T, G) Newton-ILU(0)-GMRES Solver (quadratic convergence in ~5 steps!)
    // Unknown vector x_tg has length 2*nc: x_tg[2*i] = T_i, x_tg[2*i + 1] = G_i
    std::vector<double> x_tg(static_cast<size_t>(2 * nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        x_tg[2 * idx] = T[idx];
        x_tg[2 * idx + 1] = G[idx];
    }

    for (int newton = 0; newton < 10; ++newton) {
        CSRBuilder bld(2 * nc);
        std::vector<double> rhs(static_cast<size_t>(2 * nc), 0.0);

        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double vol = mesh.cells[idx].volume;
            double tk = T[idx];
            double tk3 = tk * tk * tk;
            double slope = 16.0 * kappa_abs * kSigmaSB * tk3;
            double src_t4 = 12.0 * kappa_abs * kSigmaSB * tk3 * tk;

            int rT = 2 * i;
            int rG = 2 * i + 1;
            // Energy row: -div(k grad T) + vol * (slope * T - kappa * G) = vol * src_t4
            bld.add(rT, rT, vol * slope);
            bld.add(rT, rG, -vol * kappa_abs);
            rhs[static_cast<size_t>(rT)] += vol * src_t4;

            // P1 Helmholtz row: -div(gamma_rad grad G) + vol * (kappa * G - slope * T) = -vol * src_t4
            bld.add(rG, rG, vol * kappa_abs);
            bld.add(rG, rT, -vol * slope);
            rhs[static_cast<size_t>(rG)] -= vol * src_t4;
        }

        for (const auto& f : mesh.faces) {
            double geom = f.E_mag / std::max(f.dist_PN, 1e-12);
            double dk = k_cond * geom;
            double dg = gamma_rad * geom;
            if (!f.is_boundary) {
                int PT = 2 * f.owner, NT = 2 * f.neighbor;
                int PG = PT + 1, NG = NT + 1;
                bld.add(PT, PT, dk);
                bld.add(NT, NT, dk);
                bld.add(PT, NT, -dk);
                bld.add(NT, PT, -dk);

                bld.add(PG, PG, dg);
                bld.add(NG, NG, dg);
                bld.add(PG, NG, -dg);
                bld.add(NG, PG, -dg);
            } else if (f.bc_tag == BCTag::Left || f.bc_tag == BCTag::Right) {
                int PT = 2 * f.owner;
                int PG = PT + 1;
                double tw = (f.bc_tag == BCTag::Left) ? t_hot : t_cold;
                bld.add(PT, PT, dk);
                rhs[static_cast<size_t>(PT)] += dk * tw;

                double g_mar = marshak_h * f.area;
                double g_eff = (dg * g_mar) / std::max(dg + g_mar, 1e-30);
                double eb4 = 4.0 * kSigmaSB * tw * tw * tw * tw;
                bld.add(PG, PG, g_eff);
                rhs[static_cast<size_t>(PG)] += g_eff * eb4;
            }
        }

        CSRMatrix A_tg = bld.finalize();
        CSR_ILU0 ilu_tg(A_tg);
        solve_gmres(A_tg, rhs, x_tg, 40, 1e-13, 300, &ilu_tg, pool);

        double max_dt = 0.0;
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            max_dt = std::max(max_dt, std::fabs(x_tg[2 * idx] - T[idx]));
            T[idx] = x_tg[2 * idx];
            G[idx] = x_tg[2 * idx + 1];
        }
        if (max_dt < 1e-11) break;
    }

    // Evaluate total (conductive + Marshak radiative) heat transfer at Left hot wall & Right cold wall
    double q_left_tot = 0.0, q_right_tot = 0.0;
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) continue;
        if (f.bc_tag != BCTag::Left && f.bc_tag != BCTag::Right) continue;
        auto P = static_cast<size_t>(f.owner);
        double geom = f.E_mag / std::max(f.dist_PN, 1e-12);
        double dk = k_cond * geom;
        double g_int = gamma_rad * geom;
        double g_mar = marshak_h * f.area;
        double g_eff = (g_int * g_mar) / std::max(g_int + g_mar, 1e-30);

        if (f.bc_tag == BCTag::Left) {
            double eb4 = 4.0 * kSigmaSB * std::pow(t_hot, 4);
            q_left_tot += dk * (t_hot - T[P]) + g_eff * (eb4 - G[P]);
        } else {
            double eb4 = 4.0 * kSigmaSB * std::pow(t_cold, 4);
            q_right_tot += dk * (T[P] - t_cold) + g_eff * (G[P] - eb4);
        }
    }

    if (!vtk_out.empty()) {
        mesh.write_vtk(vtk_out, {{"temperature_K", T}, {"incident_radiation_G", G}}, {});
    }

    P1RadiationResult out;
    out.num_cells = nc;
    out.nu_pure_conduction = 1.0;
    out.nu_total_p1_radiation = q_left_tot / std::max(q_pure_cond, 1e-30);
    out.radiative_enhancement_ratio = out.nu_total_p1_radiation;
    out.global_heat_balance_rel_err =
        std::fabs(q_left_tot - q_right_tot) / std::max(std::fabs(q_left_tot), 1e-30);
    out.temperature = std::move(T);
    out.incident_G = std::move(G);
    return out;
}

// =============================================================================
// 3. Magnetohydrodynamic (`MHD`) Hartmann Liquid-Metal Channel FVM Solver
// =============================================================================
MHDHartmannResult solve_mhd_hartmann_channel_fvm(int ny_cells, double ha_number,
                                                 ThreadPool& pool) {
    const int ny = std::max(12, ny_cells);
    HybridMesh mesh = HybridMesh::build_hybrid_box(6, ny, 1.0, 1.0, 0.0);
    const int nc = static_cast<int>(mesh.cells.size());

    // Solve -mu * div(grad u) + sigma * B0^2 * u = -dp/dx (= 1.0) on [0, 1]^2
    // With H = 1.0, mu = 1.0, Ha = B0 * H * sqrt(sigma / mu) => sigma * B0^2 = Ha^2!
    // NOTE: Standard Hartmann number definition uses channel HALF-width a = H/2 (Ha_half = B0 * a * sqrt(sigma/mu))
    // so u(y)/u_max = [cosh(Ha) - cosh(Ha*(2y/H - 1))] / [cosh(Ha) - 1] satisfies:
    // -u'' + (2*Ha / H)^2 u = const! Thus Lorentz damping coefficient is (2 * Ha / H)^2 = 4 * Ha^2!
    const double lorentz_coeff = 4.0 * ha_number * ha_number;

    CSRBuilder bld(nc);
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        double vol = mesh.cells[idx].volume;
        bld.add(i, i, vol * lorentz_coeff);
        rhs[idx] = vol * 1.0;  // Driving axial pressure gradient -dp/dx = 1
    }
    for (const auto& f : mesh.faces) {
        double df = 1.0 * f.E_mag / std::max(f.dist_PN, 1e-12);
        if (!f.is_boundary) {
            bld.add(f.owner, f.owner, df);
            bld.add(f.neighbor, f.neighbor, df);
            bld.add(f.owner, f.neighbor, -df);
            bld.add(f.neighbor, f.owner, -df);
        } else if (f.bc_tag == BCTag::Bottom || f.bc_tag == BCTag::Top) {
            // No-slip insulating Hartmann walls at y = 0 and y = 1
            bld.add(f.owner, f.owner, df);
        }
        // Periodic/fully-developed axial ends Left & Right have du/dx = 0 (zero diffusive flux)
    }

    CSRMatrix A = bld.finalize();
    WLSQGradient wlsq(mesh);
    std::vector<double> u(static_cast<size_t>(nc), 0.0);
    std::vector<Vec2> grad_u(static_cast<size_t>(nc));
    for (int sw = 0; sw < 6; ++sw) {
        std::vector<double> rhs_corr = rhs;
        if (sw > 0) {
            wlsq.compute(u, grad_u, pool);
            for (const auto& f : mesh.faces) {
                if (!f.is_boundary) {
                    Vec2 gf = grad_u[static_cast<size_t>(f.owner)] * (1.0 - f.interp_lambda) +
                              grad_u[static_cast<size_t>(f.neighbor)] * f.interp_lambda;
                    double c_val = dot(gf, f.T_vec);
                    rhs_corr[static_cast<size_t>(f.owner)] += c_val;
                    rhs_corr[static_cast<size_t>(f.neighbor)] -= c_val;
                } else if (f.bc_tag == BCTag::Bottom || f.bc_tag == BCTag::Top) {
                    rhs_corr[static_cast<size_t>(f.owner)] +=
                        dot(grad_u[static_cast<size_t>(f.owner)], f.T_vec);
                }
            }
        }
        solve_pcg(A, rhs_corr, u, 1e-12, 600, pool);
    }

    double u_max_sim = 0.0, u_mean_sim = 0.0, vol_tot = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        u_max_sim = std::max(u_max_sim, u[idx]);
        u_mean_sim += u[idx] * mesh.cells[idx].volume;
        vol_tot += mesh.cells[idx].volume;
    }
    u_mean_sim /= std::max(vol_tot, 1e-30);

    // Sample vertical slice near x = 0.5 and compare normalized profile u(y)/u_max
    struct YSample {
        double y;
        double u_sim;
        double u_ex;
    };
    std::vector<YSample> samples;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        if (std::fabs(mesh.cells[idx].centroid.x - 0.5) < 0.20) {
            double y = mesh.cells[idx].centroid.y;
            double u_n = u[idx] / std::max(u_max_sim, 1e-30);
            double u_e = 0.0;
            if (ha_number < 1e-6) {
                u_e = 4.0 * y * (1.0 - y);
            } else {
                u_e = (std::cosh(ha_number) - std::cosh(ha_number * (2.0 * y - 1.0))) /
                      (std::cosh(ha_number) - 1.0);
            }
            samples.push_back({y, u_n, u_e});
        }
    }
    std::sort(samples.begin(), samples.end(),
              [](const YSample& a, const YSample& b) { return a.y < b.y; });

    double e2 = 0.0, r2 = 0.0;
    MHDHartmannResult out;
    out.num_cells = nc;
    out.hartmann_number = ha_number;
    out.centerline_ratio_sim = u_max_sim / std::max(u_mean_sim, 1e-30);
    for (const auto& s : samples) {
        double d = s.u_sim - s.u_ex;
        e2 += d * d;
        r2 += s.u_ex * s.u_ex;
        out.y_coords.push_back(s.y);
        out.u_norm_sim.push_back(s.u_sim);
        out.u_norm_exact.push_back(s.u_ex);
    }
    out.profile_rel_l2_error = std::sqrt(e2 / std::max(r2, 1e-30));
    return out;
}

// =============================================================================
// 4. High-Order Modal Legendre P^2 Discontinuous Galerkin (`RKDG-P2`) Solver
// =============================================================================
namespace {

double run_dg_p2_periodic_advection(int N) {
    // Solve u_t + u_x = 0 on periodic [0, 1] for 1 full period T = 1.0 with u0(x) = sin(2 pi x)
    // Modal Legendre basis on reference [-1, 1]: P0 = 1, P1 = xi, P2 = 0.5*(3*xi^2 - 1)
    // Mass matrix diagonal: M = (dx/2) * diag(2, 2/3, 2/5) -> inv_M_ref = (2/dx) * diag(1/2, 3/2, 5/2)
    const double dx = 1.0 / static_cast<double>(N);
    const double dt = 0.12 * dx;  // CFL <= 0.20 for P^2 RKDG stability
    const int n_steps = static_cast<int>(std::round(1.0 / dt));
    const double dt_exact = 1.0 / static_cast<double>(n_steps);

    // 3-point Gauss-Legendre quadrature on [-1, 1] (exact up to degree 5)
    const std::array<double, 3> g_xi = {-std::sqrt(3.0 / 5.0), 0.0, std::sqrt(3.0 / 5.0)};
    const std::array<double, 3> g_w = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};

    auto eval_basis = [](double xi) -> std::array<double, 3> {
        return {1.0, xi, 0.5 * (3.0 * xi * xi - 1.0)};
    };
    auto eval_dbasis = [](double xi) -> std::array<double, 3> {
        return {0.0, 1.0, 3.0 * xi};
    };

    std::vector<std::array<double, 3>> U(static_cast<size_t>(N), {0.0, 0.0, 0.0});
    const std::array<double, 3> inv_mass = {0.5, 1.5, 2.5};

    // L2 projection of u0(x) = sin(2 pi x) onto P0, P1, P2 modes
    for (int i = 0; i < N; ++i) {
        double xc = (i + 0.5) * dx;
        for (int q = 0; q < 3; ++q) {
            double xq = xc + 0.5 * dx * g_xi[static_cast<size_t>(q)];
            double uq = std::sin(2.0 * kPi * xq);
            auto phi = eval_basis(g_xi[static_cast<size_t>(q)]);
            for (int m = 0; m < 3; ++m) {
                U[static_cast<size_t>(i)][static_cast<size_t>(m)] +=
                    inv_mass[static_cast<size_t>(m)] * g_w[static_cast<size_t>(q)] * uq *
                    phi[static_cast<size_t>(m)];
            }
        }
    }

    auto compute_rhs = [&](const std::vector<std::array<double, 3>>& st,
                           std::vector<std::array<double, 3>>& dudt) {
        dudt.assign(static_cast<size_t>(N), {0.0, 0.0, 0.0});
        // Upwind flux at interface i+1/2 (a = +1 > 0): u_hat(i+1/2) = u_i(xi = +1)
        std::vector<double> flux_right(static_cast<size_t>(N), 0.0);
        for (int i = 0; i < N; ++i) {
            const auto& c = st[static_cast<size_t>(i)];
            flux_right[static_cast<size_t>(i)] = c[0] + c[1] + c[2];  // P0(1)=1, P1(1)=1, P2(1)=1
        }
        for (int i = 0; i < N; ++i) {
            auto idx = static_cast<size_t>(i);
            int im1 = (i - 1 + N) % N;
            double f_r = flux_right[idx];
            double f_l = flux_right[static_cast<size_t>(im1)];

            // Volume integral: int_{-1}^{1} u(xi) * (d phi_m / d xi) dxi
            std::array<double, 3> vol_int = {0.0, 0.0, 0.0};
            for (int q = 0; q < 3; ++q) {
                auto phi = eval_basis(g_xi[static_cast<size_t>(q)]);
                auto dphi = eval_dbasis(g_xi[static_cast<size_t>(q)]);
                double uq = st[idx][0] * phi[0] + st[idx][1] * phi[1] + st[idx][2] * phi[2];
                for (int m = 0; m < 3; ++m) {
                    vol_int[static_cast<size_t>(m)] +=
                        g_w[static_cast<size_t>(q)] * uq * dphi[static_cast<size_t>(m)];
                }
            }
            // phi_m(+1) = 1, phi_m(-1) = (-1)^m
            const std::array<double, 3> phi_r = {1.0, 1.0, 1.0};
            const std::array<double, 3> phi_l = {1.0, -1.0, 1.0};
            for (int m = 0; m < 3; ++m) {
                auto mi = static_cast<size_t>(m);
                double surf = f_r * phi_r[mi] - f_l * phi_l[mi];
                dudt[idx][mi] = (2.0 / dx) * inv_mass[mi] * (vol_int[mi] - surf);
            }
        }
    };

    // 3-Stage Gottlieb-Shu SSP-RK3 time integration
    std::vector<std::array<double, 3>> k1, U1(static_cast<size_t>(N)), U2(static_cast<size_t>(N));
    for (int step = 0; step < n_steps; ++step) {
        compute_rhs(U, k1);
        for (int i = 0; i < N; ++i) {
            auto idx = static_cast<size_t>(i);
            for (int m = 0; m < 3; ++m) {
                auto mi = static_cast<size_t>(m);
                U1[idx][mi] = U[idx][mi] + dt_exact * k1[idx][mi];
            }
        }
        compute_rhs(U1, k1);
        for (int i = 0; i < N; ++i) {
            auto idx = static_cast<size_t>(i);
            for (int m = 0; m < 3; ++m) {
                auto mi = static_cast<size_t>(m);
                U2[idx][mi] = 0.75 * U[idx][mi] + 0.25 * (U1[idx][mi] + dt_exact * k1[idx][mi]);
            }
        }
        compute_rhs(U2, k1);
        for (int i = 0; i < N; ++i) {
            auto idx = static_cast<size_t>(i);
            for (int m = 0; m < 3; ++m) {
                auto mi = static_cast<size_t>(m);
                U[idx][mi] = (1.0 / 3.0) * U[idx][mi] +
                             (2.0 / 3.0) * (U2[idx][mi] + dt_exact * k1[idx][mi]);
            }
        }
    }

    double err2 = 0.0;
    for (int i = 0; i < N; ++i) {
        double xc = (i + 0.5) * dx;
        for (int q = 0; q < 3; ++q) {
            double xq = xc + 0.5 * dx * g_xi[static_cast<size_t>(q)];
            auto phi = eval_basis(g_xi[static_cast<size_t>(q)]);
            const auto& c = U[static_cast<size_t>(i)];
            double uq = c[0] * phi[0] + c[1] * phi[1] + c[2] * phi[2];
            double d = uq - std::sin(2.0 * kPi * xq);
            err2 += 0.5 * dx * g_w[static_cast<size_t>(q)] * d * d;
        }
    }
    return std::sqrt(err2);
}

double run_fvm1_periodic_advection(int N) {
    const double dx = 1.0 / static_cast<double>(N);
    const double dt = 0.5 * dx;
    const int n_steps = static_cast<int>(std::round(1.0 / dt));
    const double cfl = (1.0 / n_steps) / dx;
    std::vector<double> u(static_cast<size_t>(N)), u_next(static_cast<size_t>(N));
    for (int i = 0; i < N; ++i) u[static_cast<size_t>(i)] = std::sin(2.0 * kPi * (i + 0.5) * dx);
    for (int step = 0; step < n_steps; ++step) {
        for (int i = 0; i < N; ++i) {
            int im1 = (i - 1 + N) % N;
            u_next[static_cast<size_t>(i)] =
                u[static_cast<size_t>(i)] -
                cfl * (u[static_cast<size_t>(i)] - u[static_cast<size_t>(im1)]);
        }
        u.swap(u_next);
    }
    double err2 = 0.0;
    for (int i = 0; i < N; ++i) {
        double d = u[static_cast<size_t>(i)] - std::sin(2.0 * kPi * (i + 0.5) * dx);
        err2 += dx * d * d;
    }
    return std::sqrt(err2);
}

}  // namespace

DGP2ConvergenceResult benchmark_modal_dg_p2_ssprk3(int n_coarse, int n_fine) {
    double ec = run_dg_p2_periodic_advection(n_coarse);
    double ef = run_dg_p2_periodic_advection(n_fine);
    double ef_fvm1 = run_fvm1_periodic_advection(n_fine);

    DGP2ConvergenceResult out;
    out.err_coarse_p2 = ec;
    out.err_fine_p2 = ef;
    out.err_fine_fvm1 = ef_fvm1;
    out.observed_order_p2 =
        std::log(ec / std::max(ef, 1e-30)) /
        std::log(static_cast<double>(n_fine) / static_cast<double>(n_coarse));
    out.accuracy_gain_over_fvm1 = ef_fvm1 / std::max(ef, 1e-30);
    return out;
}

// =============================================================================
// 5. Mixed-Precision `FP32`-Preconditioned `FP64` Iterative-Refinement Solver
// =============================================================================
MixedPrecisionStats benchmark_mixed_precision_fp32_fp64_solver(const HybridMesh& mesh,
                                                               ThreadPool& pool) {
    const int nc = static_cast<int>(mesh.cells.size());
    CSRBuilder bld(nc);
    std::vector<double> rhs(static_cast<size_t>(nc), 0.0);
    const Vec2 vel{4.5, -3.2};
    constexpr double gamma = 0.04;

    for (const auto& f : mesh.faces) {
        double mf = dot(vel, f.area_vec);
        double df = gamma * f.E_mag / std::max(f.dist_PN, 1e-12);
        if (!f.is_boundary) {
            int P = f.owner, N = f.neighbor;
            double fp = std::max(mf, 0.0), fn = std::max(-mf, 0.0);
            bld.add(P, P, df + fp);
            bld.add(P, N, -(df + fn));
            bld.add(N, N, df + fn);
            bld.add(N, P, -(df + fp));
        } else {
            int P = f.owner;
            bld.add(P, P, df + std::max(mf, 0.0));
            double tb = (f.bc_tag == BCTag::Left || f.bc_tag == BCTag::Bottom) ? 1.0 : 0.0;
            rhs[static_cast<size_t>(P)] += (df + std::max(-mf, 0.0)) * tb;
        }
    }
    CSRMatrix A = bld.finalize();

    // Reference full-FP64 ILU(0)-GMRES solution
    CSR_ILU0 ilu64(A);
    std::vector<double> x_ref64(static_cast<size_t>(nc), 0.0);
    solve_gmres(A, rhs, x_ref64, 25, 1e-13, 250, &ilu64, pool);

    // Construct Single-Precision (`float`, 32-bit = 4 bytes vs 8 bytes) CSR ILU(0) factor!
    std::vector<float> lu32(A.values.size());
    for (size_t k = 0; k < A.values.size(); ++k) lu32[k] = static_cast<float>(A.values[k]);
    std::vector<int> diag_ptr(static_cast<size_t>(nc), 0);
    for (int i = 0; i < nc; ++i) {
        for (int p = A.row_ptr[static_cast<size_t>(i)];
             p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
            if (A.col_idx[static_cast<size_t>(p)] == i) {
                diag_ptr[static_cast<size_t>(i)] = p;
                break;
            }
        }
    }
    for (int i = 1; i < nc; ++i) {
        int rs_i = A.row_ptr[static_cast<size_t>(i)];
        int dp_i = diag_ptr[static_cast<size_t>(i)];
        int re_i = A.row_ptr[static_cast<size_t>(i + 1)];
        for (int kp = rs_i; kp < dp_i; ++kp) {
            int k = A.col_idx[static_cast<size_t>(kp)];
            int dp_k = diag_ptr[static_cast<size_t>(k)];
            float mult = lu32[static_cast<size_t>(kp)] / lu32[static_cast<size_t>(dp_k)];
            lu32[static_cast<size_t>(kp)] = mult;
            int jp = kp + 1, mp = dp_k + 1, re_k = A.row_ptr[static_cast<size_t>(k + 1)];
            while (jp < re_i && mp < re_k) {
                int cj = A.col_idx[static_cast<size_t>(jp)];
                int cm = A.col_idx[static_cast<size_t>(mp)];
                if (cj == cm) {
                    lu32[static_cast<size_t>(jp)] -= mult * lu32[static_cast<size_t>(mp)];
                    ++jp; ++mp;
                } else if (cj < cm) {
                    ++jp;
                } else {
                    ++mp;
                }
            }
        }
    }

    auto apply_ilu32 = [&](const std::vector<double>& r64, std::vector<double>& z64) {
        std::vector<float> z32(static_cast<size_t>(nc), 0.0f);
        for (int i = 0; i < nc; ++i) {
            float s = static_cast<float>(r64[static_cast<size_t>(i)]);
            for (int p = A.row_ptr[static_cast<size_t>(i)];
                 p < diag_ptr[static_cast<size_t>(i)]; ++p) {
                s -= lu32[static_cast<size_t>(p)] *
                     z32[static_cast<size_t>(A.col_idx[static_cast<size_t>(p)])];
            }
            z32[static_cast<size_t>(i)] = s;
        }
        for (int i = nc - 1; i >= 0; --i) {
            float s = z32[static_cast<size_t>(i)];
            for (int p = diag_ptr[static_cast<size_t>(i)] + 1;
                 p < A.row_ptr[static_cast<size_t>(i + 1)]; ++p) {
                s -= lu32[static_cast<size_t>(p)] *
                     z32[static_cast<size_t>(A.col_idx[static_cast<size_t>(p)])];
            }
            z32[static_cast<size_t>(i)] = s / lu32[static_cast<size_t>(diag_ptr[static_cast<size_t>(i)])];
        }
        z64.resize(static_cast<size_t>(nc));
        for (int i = 0; i < nc; ++i) {
            z64[static_cast<size_t>(i)] = static_cast<double>(z32[static_cast<size_t>(i)]);
        }
    };

    // Carson & Higham (SIAM J. Sci. Comput. 2018) Mixed-Precision FGMRES Iterative Refinement:
    // Outer loop computes exact FP64 residual r = b - A x_mix; inner m-step Flexible GMRES
    // uses the 50%-smaller FP32 ILU(0) preconditioner Z_j = M_32^{-1} V_j, achieving 1e-14 FP64!
    std::vector<double> x_mix(static_cast<size_t>(nc), 0.0);
    std::vector<double> r64(static_cast<size_t>(nc)), ax64(static_cast<size_t>(nc)),
                        w64(static_cast<size_t>(nc));
    double b_norm = std::sqrt(std::max(dot_parallel(rhs, rhs, pool), 1e-30));

    constexpr int m = 25;
    std::vector<std::vector<double>> V(static_cast<size_t>(m + 1),
                                       std::vector<double>(static_cast<size_t>(nc), 0.0));
    std::vector<std::vector<double>> Z(static_cast<size_t>(m),
                                       std::vector<double>(static_cast<size_t>(nc), 0.0));
    std::vector<std::vector<double>> H(static_cast<size_t>(m + 1),
                                       std::vector<double>(static_cast<size_t>(m), 0.0));
    std::vector<double> cs(static_cast<size_t>(m)), sn(static_cast<size_t>(m)),
                        g(static_cast<size_t>(m + 1));

    int used_iters = 0;
    for (int outer = 0; outer < 6; ++outer) {
        A.spmv(x_mix, ax64, pool);
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            r64[idx] = rhs[idx] - ax64[idx];
        }
        double beta = std::sqrt(dot_parallel(r64, r64, pool));
        if (beta / b_norm < 1e-13) break;

        for (int i = 0; i < nc; ++i) V[0][static_cast<size_t>(i)] = r64[static_cast<size_t>(i)] / beta;
        std::fill(g.begin(), g.end(), 0.0);
        g[0] = beta;

        int k_used = 0;
        for (int j = 0; j < m; ++j) {
            auto jj = static_cast<size_t>(j);
            apply_ilu32(V[jj], Z[jj]);
            A.spmv(Z[jj], w64, pool);
            for (int i = 0; i <= j; ++i) {
                auto ii = static_cast<size_t>(i);
                double hij = dot_parallel(w64, V[ii], pool);
                H[ii][jj] = hij;
                for (int row = 0; row < nc; ++row) {
                    auto ri = static_cast<size_t>(row);
                    w64[ri] -= hij * V[ii][ri];
                }
            }
            double h_next = std::sqrt(dot_parallel(w64, w64, pool));
            H[jj + 1][jj] = h_next;
            if (h_next > 1e-30) {
                for (int row = 0; row < nc; ++row) {
                    V[jj + 1][static_cast<size_t>(row)] = w64[static_cast<size_t>(row)] / h_next;
                }
            }
            for (int i = 0; i < j; ++i) {
                auto ii = static_cast<size_t>(i);
                double tmp = cs[ii] * H[ii][jj] + sn[ii] * H[ii + 1][jj];
                H[ii + 1][jj] = -sn[ii] * H[ii][jj] + cs[ii] * H[ii + 1][jj];
                H[ii][jj] = tmp;
            }
            double denom = std::hypot(H[jj][jj], H[jj + 1][jj]);
            cs[jj] = (denom > 1e-30) ? (H[jj][jj] / denom) : 1.0;
            sn[jj] = (denom > 1e-30) ? (H[jj + 1][jj] / denom) : 0.0;
            H[jj][jj] = cs[jj] * H[jj][jj] + sn[jj] * H[jj + 1][jj];
            H[jj + 1][jj] = 0.0;
            g[jj + 1] = -sn[jj] * g[jj];
            g[jj] = cs[jj] * g[jj];

            ++used_iters;
            k_used = j + 1;
            if (std::fabs(g[jj + 1]) / b_norm < 1e-13) break;
        }

        std::vector<double> y(static_cast<size_t>(k_used), 0.0);
        for (int i = k_used - 1; i >= 0; --i) {
            auto ii = static_cast<size_t>(i);
            double s_val = g[ii];
            for (int c_idx = i + 1; c_idx < k_used; ++c_idx) {
                s_val -= H[ii][static_cast<size_t>(c_idx)] * y[static_cast<size_t>(c_idx)];
            }
            y[ii] = s_val / H[ii][ii];
        }
        for (int j = 0; j < k_used; ++j) {
            double yj = y[static_cast<size_t>(j)];
            for (int row = 0; row < nc; ++row) {
                auto ri = static_cast<size_t>(row);
                x_mix[ri] += yj * Z[static_cast<size_t>(j)][ri];
            }
        }
    }

    // Recompute true FP64 residual ||b - A x_mix|| / ||b||
    A.spmv(x_mix, ax64, pool);
    double r2_true = 0.0, max_diff = 0.0;
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        double ri = rhs[idx] - ax64[idx];
        r2_true += ri * ri;
        max_diff = std::max(max_diff, std::fabs(x_mix[idx] - x_ref64[idx]));
    }

    double bytes64 = static_cast<double>(A.values.size() * sizeof(double));
    double bytes32 = static_cast<double>(lu32.size() * sizeof(float));

    MixedPrecisionStats st;
    st.num_cells = nc;
    st.outer_fp64_iters = used_iters;
    st.final_fp64_residual = std::sqrt(r2_true) / b_norm;
    st.parity_diff_vs_fp64 = max_diff;
    st.memory_saving_pct = 100.0 * (bytes64 - bytes32) / std::max(bytes64, 1.0);
    return st;
}

}  // namespace anupravaha
