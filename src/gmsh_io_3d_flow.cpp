#include "anupravaha/gmsh_io_3d_flow.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

#include "anupravaha/linalg.hpp"

namespace anupravaha {

// =============================================================================
// 1. Native Gmsh v2.2 ASCII Unstructured CAD Mesh Exporter & Importer (.msh)
// =============================================================================
void export_gmsh_msh2(const HybridMesh& mesh, const std::string& filepath) {
    std::ofstream out(filepath);
    if (!out) throw std::runtime_error("Cannot write Gmsh .msh file: " + filepath);

    out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
    out << "$Nodes\n" << mesh.vertices.size() << "\n";
    out << std::setprecision(15);
    for (size_t i = 0; i < mesh.vertices.size(); ++i) {
        out << (i + 1) << " " << mesh.vertices[i].x << " " << mesh.vertices[i].y << " 0.0\n";
    }
    out << "$EndNodes\n";

    // Export boundary edges (elm-type 1) + 2D hybrid cells (elm-type 2 = Tri, elm-type 3 = Quad)
    int n_bnd = 0;
    for (const auto& f : mesh.faces) {
        if (f.is_boundary) ++n_bnd;
    }
    out << "$Elements\n" << (static_cast<size_t>(n_bnd) + mesh.cells.size()) << "\n";
    int eid = 1;
    for (const auto& f : mesh.faces) {
        if (!f.is_boundary) continue;
        int phys_tag = static_cast<int>(f.bc_tag);
        out << eid++ << " 1 2 " << phys_tag << " " << phys_tag << " " << (f.v0 + 1) << " "
            << (f.v1 + 1) << "\n";
    }
    for (const auto& c : mesh.cells) {
        int elm_type = (c.vertices.size() == 3) ? 2 : 3;
        int zone = c.zone_id + 100;
        out << eid++ << " " << elm_type << " 2 " << zone << " " << zone;
        for (int vid : c.vertices) out << " " << (vid + 1);
        out << "\n";
    }
    out << "$EndElements\n";
}

HybridMesh import_gmsh_msh2(const std::string& filepath) {
    std::ifstream in(filepath);
    if (!in) throw std::runtime_error("Cannot open Gmsh .msh file: " + filepath);

    HybridMesh mesh;
    std::unordered_map<int, int> gmsh_node_to_zero;
    double min_x = 1e30, max_x = -1e30, min_y = 1e30, max_y = -1e30;

    std::string line;
    while (std::getline(in, line)) {
        if (line == "$Nodes") {
            int n_nodes = 0;
            in >> n_nodes;
            mesh.vertices.resize(static_cast<size_t>(n_nodes));
            for (int i = 0; i < n_nodes; ++i) {
                int nid = 0;
                double x = 0.0, y = 0.0, z = 0.0;
                in >> nid >> x >> y >> z;
                (void)z;
                gmsh_node_to_zero[nid] = i;
                mesh.vertices[static_cast<size_t>(i)] = {x, y};
                min_x = std::min(min_x, x);
                max_x = std::max(max_x, x);
                min_y = std::min(min_y, y);
                max_y = std::max(max_y, y);
            }
        } else if (line == "$Elements") {
            int n_elms = 0;
            in >> n_elms;
            std::getline(in, line);
            for (int e = 0; e < n_elms; ++e) {
                std::getline(in, line);
                std::istringstream iss(line);
                int eid = 0, etype = 0, ntags = 0;
                iss >> eid >> etype >> ntags;
                int phys = 0, reg = 0;
                for (int t = 0; t < ntags; ++t) {
                    int tv = 0;
                    iss >> tv;
                    if (t == 0) phys = tv;
                    if (t == 1) reg = tv;
                }
                (void)reg;
                if (etype == 2 || etype == 3) {
                    int nv = (etype == 2) ? 3 : 4;
                    Cell cell;
                    cell.id = static_cast<int>(mesh.cells.size());
                    cell.zone_id = (phys >= 100) ? (phys - 100) : phys;
                    cell.vertices.resize(static_cast<size_t>(nv));
                    for (int k = 0; k < nv; ++k) {
                        int gn = 0;
                        iss >> gn;
                        cell.vertices[static_cast<size_t>(k)] = gmsh_node_to_zero.at(gn);
                    }
                    mesh.cells.push_back(std::move(cell));
                }
            }
        }
    }

    mesh.lx = std::max(max_x - min_x, 1e-12);
    mesh.ly = std::max(max_y - min_y, 1e-12);
    mesh.finalize_topology();
    return mesh;
}

// =============================================================================
// 2. True 3D Collocated Rhie-Chow SIMPLE Navier-Stokes Solver (Wedge + Hex)
//    3D Cubic Lid-Driven Cavity at Re = 100 (Ku, Hirsh & Taylor, JCP 1987)
// =============================================================================
Cavity3DResult solve_3d_cavity_simple(const HybridMesh3D& mesh, double Re, int max_outer,
                                      ThreadPool& pool, const std::string& vtk_out) {
    const int nc = static_cast<int>(mesh.cells.size());
    const int nf = static_cast<int>(mesh.faces.size());
    const double nu = 1.0 / std::max(Re, 1e-8);
    constexpr double alpha_u = 0.68;
    constexpr double alpha_p = 0.28;

    std::vector<double> u(static_cast<size_t>(nc), 0.0);
    std::vector<double> v(static_cast<size_t>(nc), 0.0);
    std::vector<double> w(static_cast<size_t>(nc), 0.0);
    std::vector<double> p(static_cast<size_t>(nc), 0.0);
    std::vector<double> mdot(static_cast<size_t>(nf), 0.0);

    std::vector<Vec3> grad_u(static_cast<size_t>(nc));
    std::vector<Vec3> grad_v(static_cast<size_t>(nc));
    std::vector<Vec3> grad_w(static_cast<size_t>(nc));
    std::vector<Vec3> grad_p(static_cast<size_t>(nc));
    std::vector<Vec3> grad_pp(static_cast<size_t>(nc));

    std::vector<bool> is_top_lid(static_cast<size_t>(nf), false);
    for (int fid = 0; fid < nf; ++fid) {
        const auto& f = mesh.faces[static_cast<size_t>(fid)];
        if (f.is_boundary && std::fabs(f.centroid.z - mesh.lz) < 1e-5) {
            is_top_lid[static_cast<size_t>(fid)] = true;
        }
    }

    int used_outer = 0;
    double max_div = 0.0;

    for (int outer = 1; outer <= max_outer; ++outer) {
        used_outer = outer;
        std::vector<double> u_old = u, v_old = v, w_old = w;

        mesh.compute_wlsq_gradients(u, grad_u, pool);
        mesh.compute_wlsq_gradients(v, grad_v, pool);
        mesh.compute_wlsq_gradients(w, grad_w, pool);
        mesh.compute_wlsq_gradients(p, grad_p, pool);

        // Assemble 3D Momentum Matrix (shared scalar convection-diffusion operator + deferred non-ortho/pressure)
        CSRBuilder mom_bld(nc);
        std::vector<double> diag_raw(static_cast<size_t>(nc), 0.0);
        std::vector<double> su_u(static_cast<size_t>(nc), 0.0);
        std::vector<double> su_v(static_cast<size_t>(nc), 0.0);
        std::vector<double> su_w(static_cast<size_t>(nc), 0.0);

        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double V = mesh.cells[idx].volume;
            su_u[idx] = -V * grad_p[idx].x;
            su_v[idx] = -V * grad_p[idx].y;
            su_w[idx] = -V * grad_p[idx].z;
        }

        constexpr double gamma_ho = 0.85;
        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const Face3D& f = mesh.faces[fk];
            int P = f.owner;
            double diff_coeff = nu * f.E_mag / std::max(f.dist_PN, 1e-12);

            if (!f.is_boundary) {
                int N = f.neighbor;
                double mf = mdot[fk];
                double fp = std::max(mf, 0.0);
                double fn = std::max(-mf, 0.0);

                double aP_f = diff_coeff + fp;
                double aN_f = diff_coeff + fn;
                double aN_for_P = -(diff_coeff + fn);
                double aP_for_N = -(diff_coeff + fp);

                diag_raw[static_cast<size_t>(P)] += aP_f;
                diag_raw[static_cast<size_t>(N)] += aN_f;
                mom_bld.add(P, N, aN_for_P);
                mom_bld.add(N, P, aP_for_N);

                // Deferred 2nd-order convection + non-orthogonal cross-diffusion
                double lam = f.interp_lambda;
                Vec3 gu_f = grad_u[static_cast<size_t>(P)] * (1.0 - lam) + grad_u[static_cast<size_t>(N)] * lam;
                Vec3 gv_f = grad_v[static_cast<size_t>(P)] * (1.0 - lam) + grad_v[static_cast<size_t>(N)] * lam;
                Vec3 gw_f = grad_w[static_cast<size_t>(P)] * (1.0 - lam) + grad_w[static_cast<size_t>(N)] * lam;

                double u_up = (mf >= 0.0) ? u[static_cast<size_t>(P)] : u[static_cast<size_t>(N)];
                double v_up = (mf >= 0.0) ? v[static_cast<size_t>(P)] : v[static_cast<size_t>(N)];
                double w_up = (mf >= 0.0) ? w[static_cast<size_t>(P)] : w[static_cast<size_t>(N)];
                double u_hi = (1.0 - lam) * u[static_cast<size_t>(P)] + lam * u[static_cast<size_t>(N)] + dot3(gu_f, f.skew_vec);
                double v_hi = (1.0 - lam) * v[static_cast<size_t>(P)] + lam * v[static_cast<size_t>(N)] + dot3(gv_f, f.skew_vec);
                double w_hi = (1.0 - lam) * w[static_cast<size_t>(P)] + lam * w[static_cast<size_t>(N)] + dot3(gw_f, f.skew_vec);

                double su_cross = -mf * gamma_ho * (u_hi - u_up) + nu * dot3(gu_f, f.T_vec);
                double sv_cross = -mf * gamma_ho * (v_hi - v_up) + nu * dot3(gv_f, f.T_vec);
                double sw_cross = -mf * gamma_ho * (w_hi - w_up) + nu * dot3(gw_f, f.T_vec);
                su_u[static_cast<size_t>(P)] += su_cross;
                su_u[static_cast<size_t>(N)] -= su_cross;
                su_v[static_cast<size_t>(P)] += sv_cross;
                su_v[static_cast<size_t>(N)] -= sv_cross;
                su_w[static_cast<size_t>(P)] += sw_cross;
                su_w[static_cast<size_t>(N)] -= sw_cross;
            } else {
                diag_raw[static_cast<size_t>(P)] += diff_coeff;
                double ub = is_top_lid[fk] ? 1.0 : 0.0;
                su_u[static_cast<size_t>(P)] += diff_coeff * ub + nu * dot3(grad_u[static_cast<size_t>(P)], f.T_vec);
                su_v[static_cast<size_t>(P)] += nu * dot3(grad_v[static_cast<size_t>(P)], f.T_vec);
                su_w[static_cast<size_t>(P)] += nu * dot3(grad_w[static_cast<size_t>(P)], f.T_vec);
            }
        }

        std::vector<double> a_tilde(static_cast<size_t>(nc), 0.0);
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double ap = std::max(diag_raw[idx], 1e-12);
            double at = ap / alpha_u;
            a_tilde[idx] = at;
            mom_bld.add(i, i, at);
            double relax_src = (1.0 - alpha_u) * at;
            su_u[idx] += relax_src * u_old[idx];
            su_v[idx] += relax_src * v_old[idx];
            su_w[idx] += relax_src * w_old[idx];
        }
        CSRMatrix M_mom = mom_bld.finalize();
        solve_bicgstab(M_mom, su_u, u, 1e-6, 120, pool);
        solve_bicgstab(M_mom, su_v, v, 1e-6, 120, pool);
        solve_bicgstab(M_mom, su_w, w, 1e-6, 120, pool);

        // 3D Majumdar-Consistent Rhie-Chow Face Flux & Strictly SPD Pressure-Correction Assembly (cell 0 pinned)
        CSRBuilder pp_bld(nc);
        pp_bld.set_pinned_row(0, 1.0);
        std::vector<double> pp_rhs(static_cast<size_t>(nc), 0.0);
        std::vector<double> df_face(static_cast<size_t>(nf), 0.0);
        std::vector<double> mdot_star(static_cast<size_t>(nf), 0.0);

        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const Face3D& f = mesh.faces[fk];
            if (f.is_boundary) continue;

            int P = f.owner;
            int N = f.neighbor;
            double lam = f.interp_lambda;
            Vec3 u_star_f{
                (1.0 - lam) * u[static_cast<size_t>(P)] + lam * u[static_cast<size_t>(N)],
                (1.0 - lam) * v[static_cast<size_t>(P)] + lam * v[static_cast<size_t>(N)],
                (1.0 - lam) * w[static_cast<size_t>(P)] + lam * w[static_cast<size_t>(N)],
            };
            Vec3 u_old_f{
                (1.0 - lam) * u_old[static_cast<size_t>(P)] + lam * u_old[static_cast<size_t>(N)],
                (1.0 - lam) * v_old[static_cast<size_t>(P)] + lam * v_old[static_cast<size_t>(N)],
                (1.0 - lam) * w_old[static_cast<size_t>(P)] + lam * w_old[static_cast<size_t>(N)],
            };
            Vec3 gp_f = grad_p[static_cast<size_t>(P)] * (1.0 - lam) + grad_p[static_cast<size_t>(N)] * lam;

            double v_over_a_P = mesh.cells[static_cast<size_t>(P)].volume / a_tilde[static_cast<size_t>(P)];
            double v_over_a_N = mesh.cells[static_cast<size_t>(N)].volume / a_tilde[static_cast<size_t>(N)];
            double df = ((1.0 - lam) * v_over_a_P + lam * v_over_a_N) * (f.E_mag / std::max(f.dist_PN, 1e-12));
            df_face[fk] = df;

            double mf_s = dot3(u_star_f, f.area_vec) -
                          df * ((p[static_cast<size_t>(N)] - p[static_cast<size_t>(P)]) - dot3(gp_f, f.d_PN)) +
                          (1.0 - alpha_u) * (mdot[fk] - dot3(u_old_f, f.area_vec));
            mdot_star[fk] = mf_s;

            if (P != 0) pp_rhs[static_cast<size_t>(P)] -= mf_s;
            if (N != 0) pp_rhs[static_cast<size_t>(N)] += mf_s;

            if (P != 0 && N != 0) {
                pp_bld.add(P, P, df);
                pp_bld.add(N, N, df);
                pp_bld.add(P, N, -df);
                pp_bld.add(N, P, -df);
            } else if (P == 0 && N != 0) {
                pp_bld.add(N, N, df);
            } else if (N == 0 && P != 0) {
                pp_bld.add(P, P, df);
            }
        }

        max_div = 0.0;
        for (int i = 1; i < nc; ++i) {
            max_div = std::max(max_div, std::fabs(pp_rhs[static_cast<size_t>(i)]));
        }

        CSRMatrix A_pp = pp_bld.finalize();
        std::vector<double> pp(static_cast<size_t>(nc), 0.0);
        solve_pcg(A_pp, pp_rhs, pp, 1e-9, 500, pool);

        // Correct 3D face fluxes, pressure, and cell velocities
        for (int fid = 0; fid < nf; ++fid) {
            auto fk = static_cast<size_t>(fid);
            const Face3D& f = mesh.faces[fk];
            if (f.is_boundary) {
                mdot[fk] = 0.0;
            } else {
                mdot[fk] = mdot_star[fk] - df_face[fk] * (pp[static_cast<size_t>(f.neighbor)] -
                                                          pp[static_cast<size_t>(f.owner)]);
            }
        }
        mesh.compute_wlsq_gradients(pp, grad_pp, pool);
        double p_mean = 0.0, vol_tot = 0.0, du2 = 0.0;
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            double vol = mesh.cells[idx].volume;
            double coeff = vol / a_tilde[idx];
            u[idx] -= coeff * grad_pp[idx].x;
            v[idx] -= coeff * grad_pp[idx].y;
            w[idx] -= coeff * grad_pp[idx].z;
            p[idx] += alpha_p * pp[idx];
            p_mean += p[idx] * vol;
            vol_tot += vol;
            double dux = u[idx] - u_old[idx];
            double dvx = v[idx] - v_old[idx];
            double dwx = w[idx] - w_old[idx];
            du2 += dux * dux + dvx * dvx + dwx * dwx;
        }
        p_mean /= std::max(vol_tot, 1e-30);
        for (double& pv : p) pv -= p_mean;

        double du_rms = std::sqrt(du2 / std::max(1, nc));
        if (outer > 45 && max_div < 1e-7 && du_rms < 1e-6) break;
    }

    mesh.compute_wlsq_gradients(u, grad_u, pool);

    // Reconstruct u(0.5, 0.5, z) via cell centroid + 3D WLSQ Taylor shift and compare with
    // Ku, Hirsh & Taylor (1987, J. Comput. Phys. 70, Table I) 3D cubic cavity Re=100 data!
    auto sample_u_at = [&](double px, double py, double pz) -> double {
        int best_c = 0;
        double best_d2 = 1e30;
        Vec3 pt{px, py, pz};
        for (int i = 0; i < nc; ++i) {
            double d2 = norm2_3(mesh.cells[static_cast<size_t>(i)].centroid - pt);
            if (d2 < best_d2) {
                best_d2 = d2;
                best_c = i;
            }
        }
        auto idx = static_cast<size_t>(best_c);
        return u[idx] + dot3(grad_u[idx], pt - mesh.cells[idx].centroid);
    };

    struct KuPoint {
        double z;
        double u_ref;
    };
    const KuPoint ku_ref[] = {
        {0.10, -0.0390}, {0.20, -0.0810}, {0.30, -0.1280}, {0.40, -0.1730},
        {0.50, -0.2050}, {0.60, -0.1870}, {0.70, -0.0890}, {0.80,  0.1050},
        {0.90,  0.4350},
    };
    double sq_err = 0.0;
    for (const auto& kp : ku_ref) {
        double u_sim = sample_u_at(0.5, 0.5, kp.z);
        double d = u_sim - kp.u_ref;
        sq_err += d * d;
    }
    double ku_rmse = std::sqrt(sq_err / 9.0);

    // Post-correction divergence check
    double post_div = 0.0;
    std::vector<double> cell_div(static_cast<size_t>(nc), 0.0);
    for (int fid = 0; fid < nf; ++fid) {
        auto fk = static_cast<size_t>(fid);
        const auto& f = mesh.faces[fk];
        if (!f.is_boundary) {
            cell_div[static_cast<size_t>(f.owner)] += mdot[fk];
            cell_div[static_cast<size_t>(f.neighbor)] -= mdot[fk];
        }
    }
    for (double cd : cell_div) post_div = std::max(post_div, std::fabs(cd));

    if (!vtk_out.empty()) {
        std::vector<double> speed(static_cast<size_t>(nc), 0.0);
        for (int i = 0; i < nc; ++i) {
            auto idx = static_cast<size_t>(i);
            speed[idx] = std::sqrt(u[idx] * u[idx] + v[idx] * v[idx] + w[idx] * w[idx]);
        }
        mesh.write_vtk_3d(vtk_out, {{"u", u}, {"v", v}, {"w", w}, {"p", p}, {"speed", speed}});
    }

    Cavity3DResult out;
    out.num_cells = nc;
    out.num_wedges = mesh.num_wedges;
    out.num_hexes = mesh.num_hexes;
    out.outer_iterations = used_outer;
    out.max_mass_imbalance = post_div;
    out.u_upper_vortex = sample_u_at(0.5, 0.5, 0.88);
    out.u_return_core = sample_u_at(0.5, 0.5, 0.48);
    out.u_centerline_rmse_ku = ku_rmse;
    out.velocity.resize(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        auto idx = static_cast<size_t>(i);
        out.velocity[idx] = {u[idx], v[idx], w[idx]};
    }
    out.pressure = std::move(p);
    return out;
}

}  // namespace anupravaha
