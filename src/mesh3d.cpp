#include "anupravaha/mesh3d.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>

#include "anupravaha/linalg.hpp"

namespace anupravaha {

namespace {

constexpr double kPi = 3.14159265358979323846;

std::vector<int> sorted_key(const std::vector<int>& ring) {
    std::vector<int> k = ring;
    std::sort(k.begin(), k.end());
    return k;
}

bool invert_3x3(const double G[3][3], double inv[3][3]) {
    double c00 = G[1][1] * G[2][2] - G[1][2] * G[2][1];
    double c01 = -(G[1][0] * G[2][2] - G[1][2] * G[2][0]);
    double c02 = G[1][0] * G[2][1] - G[1][1] * G[2][0];
    double det = G[0][0] * c00 + G[0][1] * c01 + G[0][2] * c02;
    if (std::fabs(det) < 1e-30) return false;
    double id = 1.0 / det;
    inv[0][0] = c00 * id;
    inv[0][1] = -(G[0][1] * G[2][2] - G[0][2] * G[2][1]) * id;
    inv[0][2] = (G[0][1] * G[1][2] - G[0][2] * G[1][1]) * id;
    inv[1][0] = c01 * id;
    inv[1][1] = (G[0][0] * G[2][2] - G[0][2] * G[2][0]) * id;
    inv[1][2] = -(G[0][0] * G[1][2] - G[0][2] * G[1][0]) * id;
    inv[2][0] = c02 * id;
    inv[2][1] = -(G[0][0] * G[2][1] - G[0][1] * G[2][0]) * id;
    inv[2][2] = (G[0][0] * G[1][1] - G[0][1] * G[1][0]) * id;
    return true;
}

}  // namespace

void HybridMesh3D::finalize_3d_topology_and_wlsq() {
    num_wedges = 0;
    num_hexes = 0;
    faces.clear();
    std::map<std::vector<int>, int> face_map;

    for (size_t cid = 0; cid < cells.size(); ++cid) {
        Cell3D& c = cells[cid];
        c.id = static_cast<int>(cid);
        c.faces.clear();
        c.face_signs.clear();
        if (c.vtk_type == 13) ++num_wedges;
        else ++num_hexes;

        // Cell vertex mean
        Vec3 v_cell{0.0, 0.0, 0.0};
        for (int vid : c.vertices) v_cell += vertices[static_cast<size_t>(vid)];
        v_cell = v_cell * (1.0 / static_cast<double>(c.vertices.size()));

        // Decompose cell into sub-tetrahedra via face vertex means (watertight across non-planar faces!)
        double vol_sum = 0.0;
        Vec3 cent_sum{0.0, 0.0, 0.0};
        for (auto& ring : c.local_faces) {
            Vec3 vf{0.0, 0.0, 0.0};
            for (int vid : ring) vf += vertices[static_cast<size_t>(vid)];
            vf = vf * (1.0 / static_cast<double>(ring.size()));

            // Ensure ring normal points outward from v_cell
            Vec3 area_test{0.0, 0.0, 0.0};
            for (size_t k = 0; k < ring.size(); ++k) {
                const Vec3& a = vertices[static_cast<size_t>(ring[k])];
                const Vec3& b = vertices[static_cast<size_t>(ring[(k + 1) % ring.size()])];
                area_test += cross3(a - vf, b - vf) * 0.5;
            }
            if (dot3(vf - v_cell, area_test) < 0.0) {
                std::reverse(ring.begin(), ring.end());
            }

            for (size_t k = 0; k < ring.size(); ++k) {
                const Vec3& a = vertices[static_cast<size_t>(ring[k])];
                const Vec3& b = vertices[static_cast<size_t>(ring[(k + 1) % ring.size()])];
                double tet_vol =
                    std::fabs(dot3(vf - v_cell, cross3(a - v_cell, b - v_cell))) / 6.0;
                Vec3 tet_c = (v_cell + vf + a + b) * 0.25;
                vol_sum += tet_vol;
                cent_sum += tet_c * tet_vol;
            }

            auto key = sorted_key(ring);
            auto it = face_map.find(key);
            if (it == face_map.end()) {
                Face3D f;
                f.id = static_cast<int>(faces.size());
                f.vertices = ring;
                f.owner = c.id;
                f.neighbor = -1;
                f.is_boundary = true;
                faces.push_back(f);
                face_map[key] = f.id;
                c.faces.push_back(f.id);
                c.face_signs.push_back(1.0);
            } else {
                int fid = it->second;
                Face3D& f = faces[static_cast<size_t>(fid)];
                f.neighbor = c.id;
                f.is_boundary = false;
                c.faces.push_back(fid);
                c.face_signs.push_back(-1.0);
            }
        }
        c.volume = vol_sum;
        c.centroid = cent_sum * (1.0 / std::max(vol_sum, 1e-30));
    }

    for (Face3D& f : faces) {
        Vec3 vf{0.0, 0.0, 0.0};
        for (int vid : f.vertices) vf += vertices[static_cast<size_t>(vid)];
        vf = vf * (1.0 / static_cast<double>(f.vertices.size()));

        Vec3 s_sum{0.0, 0.0, 0.0};
        Vec3 c_sum{0.0, 0.0, 0.0};
        double a_scalar = 0.0;
        for (size_t k = 0; k < f.vertices.size(); ++k) {
            const Vec3& a = vertices[static_cast<size_t>(f.vertices[k])];
            const Vec3& b =
                vertices[static_cast<size_t>(f.vertices[(k + 1) % f.vertices.size()])];
            Vec3 sub_s = cross3(a - vf, b - vf) * 0.5;
            double sub_a = norm3(sub_s);
            s_sum += sub_s;
            a_scalar += sub_a;
            c_sum += ((vf + a + b) * (1.0 / 3.0)) * sub_a;
        }
        f.centroid = c_sum * (1.0 / std::max(a_scalar, 1e-30));
        const Vec3& xP = cells[static_cast<size_t>(f.owner)].centroid;
        if (dot3(f.centroid - xP, s_sum) < 0.0) {
            s_sum = s_sum * -1.0;
        }
        f.area_vec = s_sum;
        f.area = std::max(norm3(s_sum), 1e-30);

        if (!f.is_boundary) {
            const Vec3& xN = cells[static_cast<size_t>(f.neighbor)].centroid;
            f.d_PN = xN - xP;
            f.dist_PN = std::max(norm3(f.d_PN), 1e-30);
            double d_dot_S = std::max(dot3(f.d_PN, f.area_vec), 1e-30);
            double scale_E = dot3(f.area_vec, f.area_vec) / d_dot_S;
            f.E_vec = f.d_PN * scale_E;
            f.E_mag = norm3(f.E_vec);
            f.T_vec = f.area_vec - f.E_vec;

            double lam = dot3(f.centroid - xP, f.d_PN) / std::max(norm2_3(f.d_PN), 1e-30);
            f.interp_lambda = std::clamp(lam, 0.05, 0.95);
            Vec3 x_proj = xP * (1.0 - f.interp_lambda) + xN * f.interp_lambda;
            f.skew_vec = f.centroid - x_proj;
        } else {
            f.d_PN = f.centroid - xP;
            f.dist_PN = std::max(norm3(f.d_PN), 1e-30);
            double d_dot_S = std::max(dot3(f.d_PN, f.area_vec), 1e-30);
            double scale_E = dot3(f.area_vec, f.area_vec) / d_dot_S;
            f.E_vec = f.d_PN * scale_E;
            f.E_mag = norm3(f.E_vec);
            f.T_vec = f.area_vec - f.E_vec;
            f.interp_lambda = 1.0;
            f.skew_vec = {0.0, 0.0, 0.0};
        }
    }

    // Precompute 3D 3x3 CSR Weighted Least-Squares (WLSQ) weights over vertex-sharing 3D cells
    const int nc = static_cast<int>(cells.size());
    std::vector<std::vector<int>> v2c(vertices.size());
    for (const auto& c : cells) {
        for (int vid : c.vertices) v2c[static_cast<size_t>(vid)].push_back(c.id);
    }

    wlsq_row_ptr.assign(static_cast<size_t>(nc + 1), 0);
    wlsq_nbr_idx.clear();
    wlsq_weights.clear();
    std::vector<int> stencil;
    for (int p = 0; p < nc; ++p) {
        wlsq_row_ptr[static_cast<size_t>(p)] = static_cast<int>(wlsq_nbr_idx.size());
        stencil.clear();
        for (int vid : cells[static_cast<size_t>(p)].vertices) {
            for (int q : v2c[static_cast<size_t>(vid)]) {
                if (q != p) stencil.push_back(q);
            }
        }
        std::sort(stencil.begin(), stencil.end());
        stencil.erase(std::unique(stencil.begin(), stencil.end()), stencil.end());

        double G[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        const Vec3& xP = cells[static_cast<size_t>(p)].centroid;
        for (int q : stencil) {
            Vec3 d = cells[static_cast<size_t>(q)].centroid - xP;
            double w = 1.0 / std::max(norm2_3(d), 1e-30);
            double dv[3] = {d.x, d.y, d.z};
            for (int r = 0; r < 3; ++r)
                for (int s = 0; s < 3; ++s) G[r][s] += w * dv[r] * dv[s];
        }
        double invG[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        invert_3x3(G, invG);

        for (int q : stencil) {
            Vec3 d = cells[static_cast<size_t>(q)].centroid - xP;
            double w = 1.0 / std::max(norm2_3(d), 1e-30);
            Vec3 coeff{w * (invG[0][0] * d.x + invG[0][1] * d.y + invG[0][2] * d.z),
                       w * (invG[1][0] * d.x + invG[1][1] * d.y + invG[1][2] * d.z),
                       w * (invG[2][0] * d.x + invG[2][1] * d.y + invG[2][2] * d.z)};
            wlsq_nbr_idx.push_back(q);
            wlsq_weights.push_back(coeff);
        }
    }
    wlsq_row_ptr[static_cast<size_t>(nc)] = static_cast<int>(wlsq_nbr_idx.size());
}

HybridMesh3D HybridMesh3D::build_hybrid_box_3d(int nx, int ny, int nz, double lx,
                                               double ly, double lz, double skew_amp) {
    HybridMesh3D m;
    m.lx = lx;
    m.ly = ly;
    m.lz = lz;
    m.vertices.resize(static_cast<size_t>((nx + 1) * (ny + 1) * (nz + 1)));
    auto vid = [nx, ny](int i, int j, int k) {
        return (k * (ny + 1) + j) * (nx + 1) + i;
    };

    for (int k = 0; k <= nz; ++k) {
        for (int j = 0; j <= ny; ++j) {
            for (int i = 0; i <= nx; ++i) {
                double x0 = lx * i / static_cast<double>(nx);
                double y0 = ly * j / static_cast<double>(ny);
                double z0 = lz * k / static_cast<double>(nz);
                double x = x0, y = y0, z = z0;
                if (skew_amp != 0.0 && i > 0 && i < nx && j > 0 && j < ny && k > 0 && k < nz) {
                    double s = std::sin(2.0 * kPi * x0 / lx) * std::sin(2.0 * kPi * y0 / ly) *
                               std::sin(2.0 * kPi * z0 / lz);
                    x += skew_amp * (lx / nx) * s;
                    y -= 0.8 * skew_amp * (ly / ny) * s;
                    z += 0.7 * skew_amp * (lz / nz) * s;
                }
                m.vertices[static_cast<size_t>(vid(i, j, k))] = {x, y, z};
            }
        }
    }

    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                int v000 = vid(i, j, k), v100 = vid(i + 1, j, k),
                    v110 = vid(i + 1, j + 1, k), v010 = vid(i, j + 1, k);
                int v001 = vid(i, j, k + 1), v101 = vid(i + 1, j, k + 1),
                    v111 = vid(i + 1, j + 1, k + 1), v011 = vid(i, j + 1, k + 1);

                if ((i + j) % 2 == 1) {
                    // Conforming 3D hybrid column: split brick into 2 6-node triangular prisms (VTK_WEDGE = 13)
                    Cell3D w1;
                    w1.vtk_type = 13;
                    w1.vertices = {v000, v100, v110, v001, v101, v111};
                    w1.local_faces = {{v000, v100, v110},
                                      {v001, v101, v111},
                                      {v000, v100, v101, v001},
                                      {v100, v110, v111, v101},
                                      {v110, v000, v001, v111}};

                    Cell3D w2;
                    w2.vtk_type = 13;
                    w2.vertices = {v000, v110, v010, v001, v111, v011};
                    w2.local_faces = {{v000, v110, v010},
                                      {v001, v111, v011},
                                      {v000, v110, v111, v001},
                                      {v110, v010, v011, v111},
                                      {v010, v000, v001, v011}};

                    m.cells.push_back(w1);
                    m.cells.push_back(w2);
                } else {
                    // 8-node Hexahedron (VTK_HEXAHEDRON = 12)
                    Cell3D hex;
                    hex.vtk_type = 12;
                    hex.vertices = {v000, v100, v110, v010, v001, v101, v111, v011};
                    hex.local_faces = {{v000, v100, v110, v010}, {v001, v101, v111, v011},
                                       {v000, v100, v101, v001}, {v100, v110, v111, v101},
                                       {v110, v010, v011, v111}, {v010, v000, v001, v011}};
                    m.cells.push_back(hex);
                }
            }
        }
    }

    m.finalize_3d_topology_and_wlsq();
    return m;
}

double HybridMesh3D::total_volume() const {
    double v = 0.0;
    for (const auto& c : cells) v += c.volume;
    return v;
}

double HybridMesh3D::max_gcl_residual() const {
    double max_err = 0.0;
    for (const auto& c : cells) {
        Vec3 s{0.0, 0.0, 0.0};
        for (size_t k = 0; k < c.faces.size(); ++k) {
            s += faces[static_cast<size_t>(c.faces[k])].area_vec * c.face_signs[k];
        }
        max_err = std::max(max_err, norm3(s));
    }
    return max_err;
}

void HybridMesh3D::compute_wlsq_gradients(const std::vector<double>& phi,
                                          std::vector<Vec3>& grad_out,
                                          ThreadPool& pool) const {
    const int nc = static_cast<int>(cells.size());
    grad_out.resize(static_cast<size_t>(nc));
    pool.parallel_for(nc, [&](int p) {
        size_t pid = static_cast<size_t>(p);
        double phi_P = phi[pid];
        Vec3 g{0.0, 0.0, 0.0};
        for (int k = wlsq_row_ptr[pid]; k < wlsq_row_ptr[pid + 1]; ++k) {
            size_t kid = static_cast<size_t>(k);
            double dphi = phi[static_cast<size_t>(wlsq_nbr_idx[kid])] - phi_P;
            g += wlsq_weights[kid] * dphi;
        }
        grad_out[pid] = g;
    });
}

double HybridMesh3D::verify_linear_wlsq_exactness(ThreadPool& pool) const {
    std::vector<double> phi(cells.size());
    for (size_t c = 0; c < cells.size(); ++c) {
        const Vec3& p = cells[c].centroid;
        phi[c] = 1.2 - 2.4 * p.x + 3.1 * p.y - 1.7 * p.z;
    }
    std::vector<Vec3> grad;
    compute_wlsq_gradients(phi, grad, pool);
    double max_err = 0.0;
    for (const auto& g : grad) {
        max_err = std::max(max_err, norm3(g - Vec3{-2.4, 3.1, -1.7}));
    }
    return max_err;
}

void HybridMesh3D::write_vtk_3d(
    const std::string& filepath,
    const std::vector<std::pair<std::string, std::vector<double>>>& scalar_fields) const {
    std::ofstream ofs(filepath);
    ofs << "# vtk DataFile Version 3.0\n"
        << "AnuPravaha-X 3D Hybrid Wedge+Hexahedron Unstructured FVM Output\n"
        << "ASCII\nDATASET UNSTRUCTURED_GRID\n"
        << "POINTS " << vertices.size() << " double\n"
        << std::setprecision(9);
    for (const auto& v : vertices) ofs << v.x << " " << v.y << " " << v.z << "\n";

    size_t n_ints = 0;
    for (const auto& c : cells) n_ints += 1 + c.vertices.size();
    ofs << "\nCELLS " << cells.size() << " " << n_ints << "\n";
    for (const auto& c : cells) {
        ofs << c.vertices.size();
        for (int vid : c.vertices) ofs << " " << vid;
        ofs << "\n";
    }
    ofs << "\nCELL_TYPES " << cells.size() << "\n";
    for (const auto& c : cells) ofs << c.vtk_type << "\n";

    if (!scalar_fields.empty()) {
        ofs << "\nCELL_DATA " << cells.size() << "\n";
        for (const auto& kv : scalar_fields) {
            ofs << "SCALARS " << kv.first << " double 1\nLOOKUP_TABLE default\n";
            for (double v : kv.second) ofs << v << "\n";
        }
    }
}

MMS3DResult solve_3d_hybrid_mms(int n_base, double skew_amp, ThreadPool& pool,
                                const std::string& vtk_out) {
    HybridMesh3D mesh =
        HybridMesh3D::build_hybrid_box_3d(n_base, n_base, n_base, 1.0, 1.0, 1.0, skew_amp);
    const int nc = static_cast<int>(mesh.cells.size());
    const Vec3 vel{0.8, -0.6, 0.5};
    const double gamma = 0.20;

    auto exact_fn = [](const Vec3& p) {
        return std::sin(kPi * p.x) * std::sin(kPi * p.y) * std::sin(kPi * p.z) + 0.3;
    };
    auto source_fn = [&](const Vec3& p) {
        double sx = std::sin(kPi * p.x), cx = std::cos(kPi * p.x);
        double sy = std::sin(kPi * p.y), cy = std::cos(kPi * p.y);
        double sz = std::sin(kPi * p.z), cz = std::cos(kPi * p.z);
        double dx = kPi * cx * sy * sz;
        double dy = kPi * sx * cy * sz;
        double dz = kPi * sx * sy * cz;
        double lap = -3.0 * kPi * kPi * sx * sy * sz;
        return vel.x * dx + vel.y * dy + vel.z * dz - gamma * lap;
    };

    CSRBuilder builder(nc);
    std::vector<double> base_rhs(static_cast<size_t>(nc), 0.0);
    for (int i = 0; i < nc; ++i) {
        const auto& c = mesh.cells[static_cast<size_t>(i)];
        base_rhs[static_cast<size_t>(i)] = c.volume * source_fn(c.centroid);
    }

    for (const auto& f : mesh.faces) {
        double mdot = dot3(vel, f.area_vec);
        if (!f.is_boundary) {
            int P = f.owner, N = f.neighbor;
            double Df = gamma * f.E_mag / f.dist_PN;
            double mp = std::max(mdot, 0.0), mn = std::max(-mdot, 0.0);
            builder.add(P, P, Df + mp);
            builder.add(P, N, -Df - mn);
            builder.add(N, N, Df + mn);
            builder.add(N, P, -Df - mp);
        } else {
            int P = f.owner;
            double Db = gamma * f.E_mag / f.dist_PN;
            double phib = exact_fn(f.centroid);
            builder.add(P, P, Db);
            base_rhs[static_cast<size_t>(P)] += Db * phib - mdot * phib;
        }
    }

    CSRMatrix A = builder.finalize();
    std::vector<double> phi(static_cast<size_t>(nc), 0.3);
    std::vector<Vec3> grad(static_cast<size_t>(nc));
    for (int sweep = 0; sweep < 10; ++sweep) {
        std::vector<double> rhs = base_rhs;
        if (sweep > 0) {
            mesh.compute_wlsq_gradients(phi, grad, pool);
            for (const auto& f : mesh.faces) {
                double mdot = dot3(vel, f.area_vec);
                if (!f.is_boundary) {
                    int P = f.owner, N = f.neighbor;
                    double lam = f.interp_lambda;
                    Vec3 gf = grad[static_cast<size_t>(P)] * (1.0 - lam) +
                              grad[static_cast<size_t>(N)] * lam;
                    double phi_upw =
                        (mdot >= 0.0) ? phi[static_cast<size_t>(P)] : phi[static_cast<size_t>(N)];
                    double phi_hi = (1.0 - lam) * phi[static_cast<size_t>(P)] +
                                    lam * phi[static_cast<size_t>(N)] + dot3(gf, f.skew_vec);
                    double corr = -mdot * (phi_hi - phi_upw) + gamma * dot3(gf, f.T_vec);
                    rhs[static_cast<size_t>(P)] += corr;
                    rhs[static_cast<size_t>(N)] -= corr;
                } else {
                    int P = f.owner;
                    rhs[static_cast<size_t>(P)] +=
                        gamma * dot3(grad[static_cast<size_t>(P)], f.T_vec);
                }
            }
        }
        solve_bicgstab(A, rhs, phi, 1e-11, 500, pool);
    }

    double e2 = 0.0, vol = 0.0, einf = 0.0;
    std::vector<double> phi_ex(static_cast<size_t>(nc));
    for (int i = 0; i < nc; ++i) {
        size_t idx = static_cast<size_t>(i);
        phi_ex[idx] = exact_fn(mesh.cells[idx].centroid);
        double e = std::fabs(phi[idx] - phi_ex[idx]);
        e2 += mesh.cells[idx].volume * e * e;
        vol += mesh.cells[idx].volume;
        einf = std::max(einf, e);
    }
    if (!vtk_out.empty()) {
        mesh.write_vtk_3d(vtk_out, {{"phi_3d_sim", phi}, {"phi_3d_exact", phi_ex}});
    }

    MMS3DResult res;
    res.n_base = n_base;
    res.num_cells = nc;
    res.num_wedges = mesh.num_wedges;
    res.num_hexes = mesh.num_hexes;
    res.h = std::cbrt(vol / std::max(1, nc));
    res.l2_error = std::sqrt(e2 / std::max(vol, 1e-30));
    res.linf_error = einf;
    return res;
}

}  // namespace anupravaha
