#include "anupravaha/mesh.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <unordered_map>

namespace anupravaha {

namespace {

constexpr double kPi = 3.14159265358979323846;

uint64_t edge_key(int a, int b) {
    int lo = std::min(a, b);
    int hi = std::max(a, b);
    return (static_cast<uint64_t>(static_cast<uint32_t>(lo)) << 32) |
           static_cast<uint64_t>(static_cast<uint32_t>(hi));
}

void ensure_ccw_and_compute_cell_geom(Cell& cell, const std::vector<Vec2>& verts) {
    const size_t m = cell.vertices.size();
    Vec2 v_mean{0.0, 0.0};
    for (int vid : cell.vertices) {
        v_mean += verts[vid];
    }
    v_mean = v_mean * (1.0 / static_cast<double>(m));

    // Check signed shoelace area; reverse vertex ring if clockwise
    double signed_area2 = 0.0;
    for (size_t k = 0; k < m; ++k) {
        const Vec2& a = verts[cell.vertices[k]];
        const Vec2& b = verts[cell.vertices[(k + 1) % m]];
        signed_area2 += cross2d(a - v_mean, b - v_mean);
    }
    if (signed_area2 < 0.0) {
        std::reverse(cell.vertices.begin(), cell.vertices.end());
    }

    double total_vol = 0.0;
    Vec2 weighted_c{0.0, 0.0};
    for (size_t k = 0; k < m; ++k) {
        const Vec2& a = verts[cell.vertices[k]];
        const Vec2& b = verts[cell.vertices[(k + 1) % m]];
        double sub_area = 0.5 * cross2d(a - v_mean, b - v_mean);
        Vec2 sub_c = (v_mean + a + b) * (1.0 / 3.0);
        total_vol += sub_area;
        weighted_c += sub_c * sub_area;
    }
    cell.volume = total_vol;
    cell.centroid = weighted_c * (1.0 / std::max(total_vol, 1e-30));
}

}  // namespace

void HybridMesh::finalize_topology(bool has_inner_hole, double hole_lo, double hole_hi) {
    num_triangles = 0;
    num_quads = 0;
    faces.clear();

    std::unordered_map<uint64_t, int> edge_to_face;
    edge_to_face.reserve(cells.size() * 3);

    for (size_t cid = 0; cid < cells.size(); ++cid) {
        Cell& c = cells[cid];
        c.id = static_cast<int>(cid);
        c.faces.clear();
        c.face_signs.clear();
        if (c.vertices.size() == 3) {
            ++num_triangles;
        } else if (c.vertices.size() == 4) {
            ++num_quads;
        }
        ensure_ccw_and_compute_cell_geom(c, vertices);

        const size_t m = c.vertices.size();
        for (size_t k = 0; k < m; ++k) {
            int va = c.vertices[k];
            int vb = c.vertices[(k + 1) % m];
            uint64_t key = edge_key(va, vb);
            auto it = edge_to_face.find(key);
            if (it == edge_to_face.end()) {
                Face f;
                f.id = static_cast<int>(faces.size());
                f.v0 = va;
                f.v1 = vb;
                f.owner = c.id;
                f.neighbor = -1;
                f.is_boundary = true;
                faces.push_back(f);
                edge_to_face[key] = f.id;
                c.faces.push_back(f.id);
                c.face_signs.push_back(1.0);
            } else {
                int fid = it->second;
                Face& f = faces[fid];
                f.neighbor = c.id;
                f.is_boundary = false;
                c.faces.push_back(fid);
                c.face_signs.push_back(-1.0);
            }
        }
    }

    const double eps_bc = 1e-9;
    for (Face& f : faces) {
        const Vec2& p0 = vertices[f.v0];
        const Vec2& p1 = vertices[f.v1];
        f.centroid = (p0 + p1) * 0.5;
        Vec2 edge = p1 - p0;
        Vec2 s_vec{edge.y, -edge.x};

        const Vec2& xP = cells[f.owner].centroid;
        if (dot(f.centroid - xP, s_vec) < 0.0) {
            s_vec = s_vec * -1.0;
        }
        f.area_vec = s_vec;
        f.area = std::max(norm(s_vec), 1e-30);
        f.normal = s_vec * (1.0 / f.area);

        if (!f.is_boundary) {
            const Vec2& xN = cells[f.neighbor].centroid;
            f.d_PN = xN - xP;
            f.dist_PN = std::max(norm(f.d_PN), 1e-30);
            double d_dot_S = dot(f.d_PN, f.area_vec);
            f.ortho_dist = d_dot_S / f.area;

            // Over-relaxed orthogonal decomposition: E_f = ((S_f . S_f) / (d_PN . S_f)) d_PN
            double scale_E = dot(f.area_vec, f.area_vec) / std::max(d_dot_S, 1e-30);
            f.E_vec = f.d_PN * scale_E;
            f.E_mag = norm(f.E_vec);
            f.T_vec = f.area_vec - f.E_vec;

            double lam = dot(f.centroid - xP, f.d_PN) / std::max(norm2(f.d_PN), 1e-30);
            f.interp_lambda = std::clamp(lam, 0.05, 0.95);
            Vec2 x_proj = xP * (1.0 - f.interp_lambda) + xN * f.interp_lambda;
            f.skew_vec = f.centroid - x_proj;
        } else {
            f.d_PN = f.centroid - xP;
            f.dist_PN = std::max(norm(f.d_PN), 1e-30);
            double d_dot_S = dot(f.d_PN, f.area_vec);
            f.ortho_dist = std::max(d_dot_S / f.area, 1e-30);
            double scale_E = dot(f.area_vec, f.area_vec) / std::max(d_dot_S, 1e-30);
            f.E_vec = f.d_PN * scale_E;
            f.E_mag = norm(f.E_vec);
            f.T_vec = f.area_vec - f.E_vec;
            f.interp_lambda = 1.0;
            f.skew_vec = {0.0, 0.0};

            if (std::fabs(f.centroid.x) < eps_bc) {
                f.bc_tag = BCTag::Left;
            } else if (std::fabs(f.centroid.x - lx) < eps_bc) {
                f.bc_tag = BCTag::Right;
            } else if (std::fabs(f.centroid.y) < eps_bc) {
                f.bc_tag = BCTag::Bottom;
            } else if (std::fabs(f.centroid.y - ly) < eps_bc) {
                f.bc_tag = BCTag::Top;
            } else if (has_inner_hole && f.centroid.x >= hole_lo - 1e-6 &&
                       f.centroid.x <= hole_hi + 1e-6 && f.centroid.y >= hole_lo - 1e-6 &&
                       f.centroid.y <= hole_hi + 1e-6) {
                f.bc_tag = BCTag::InnerHotCylinder;
            } else {
                f.bc_tag = BCTag::InnerHotCylinder;
            }
        }
    }
}

HybridMesh HybridMesh::build_hybrid_box(int nx, int ny, double lx, double ly,
                                        double skew_amp) {
    if (nx < 2 || ny < 2) {
        throw std::invalid_argument("nx and ny must be >= 2");
    }
    HybridMesh mesh;
    mesh.lx = lx;
    mesh.ly = ly;

    const double dx = lx / static_cast<double>(nx);
    const double dy = ly / static_cast<double>(ny);

    mesh.vertices.resize(static_cast<size_t>((nx + 1) * (ny + 1)));
    auto vid = [nx](int i, int j) { return j * (nx + 1) + i; };

    for (int j = 0; j <= ny; ++j) {
        for (int i = 0; i <= nx; ++i) {
            double x0 = i * dx;
            double y0 = j * dy;
            double x = x0;
            double y = y0;
            if (skew_amp != 0.0 && i > 0 && i < nx && j > 0 && j < ny) {
                x += skew_amp * dx * std::sin(2.0 * kPi * x0 / lx) *
                     std::sin(2.0 * kPi * y0 / ly);
                y += skew_amp * dy * std::sin(kPi * x0 / lx) *
                     std::sin(2.0 * kPi * y0 / ly);
            }
            mesh.vertices[static_cast<size_t>(vid(i, j))] = {x, y};
        }
    }

    mesh.cells.reserve(static_cast<size_t>(nx * ny * 2));
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            int v00 = vid(i, j);
            int v10 = vid(i + 1, j);
            int v11 = vid(i + 1, j + 1);
            int v01 = vid(i, j + 1);

            if ((i + j) % 2 == 1) {
                // Split into 2 unstructured triangles with alternating diagonals
                Cell t1, t2;
                if ((i % 2) == (j % 2)) {
                    t1.vertices = {v00, v10, v11};
                    t2.vertices = {v00, v11, v01};
                } else {
                    t1.vertices = {v00, v10, v01};
                    t2.vertices = {v10, v11, v01};
                }
                mesh.cells.push_back(t1);
                mesh.cells.push_back(t2);
            } else {
                Cell q;
                q.vertices = {v00, v10, v11, v01};
                mesh.cells.push_back(q);
            }
        }
    }

    mesh.finalize_topology(false, 0.0, 0.0);
    return mesh;
}

HybridMesh HybridMesh::build_square_cylinder_enclosure(int n_grid, double cyl_width) {
    // Snap n_grid up to a multiple of 8 so concentric cylinder [0.5 - w/2, 0.5 + w/2] aligns cleanly
    int n_quarter = std::max(2, (n_grid + 7) / 8);
    // Construct piecewise 1D coordinate array hitting exact [0.0, lo, hi, 1.0]
    const double lo = 0.5 - 0.5 * cyl_width;
    const double hi = 0.5 + 0.5 * cyl_width;

    int n_side = std::max(3, static_cast<int>(std::round(n_quarter * 3.0)));
    int n_mid = std::max(2, static_cast<int>(std::round(n_quarter * 2.0)));

    std::vector<double> coords;
    for (int i = 0; i < n_side; ++i) {
        coords.push_back(lo * static_cast<double>(i) / static_cast<double>(n_side));
    }
    for (int i = 0; i < n_mid; ++i) {
        coords.push_back(lo + (hi - lo) * static_cast<double>(i) / static_cast<double>(n_mid));
    }
    for (int i = 0; i <= n_side; ++i) {
        coords.push_back(hi + (1.0 - hi) * static_cast<double>(i) / static_cast<double>(n_side));
    }

    const int n = static_cast<int>(coords.size()) - 1;
    HybridMesh mesh;
    mesh.lx = 1.0;
    mesh.ly = 1.0;
    mesh.vertices.resize(static_cast<size_t>((n + 1) * (n + 1)));
    auto vid = [n](int i, int j) { return j * (n + 1) + i; };

    for (int j = 0; j <= n; ++j) {
        for (int i = 0; i <= n; ++i) {
            mesh.vertices[static_cast<size_t>(vid(i, j))] = {coords[static_cast<size_t>(i)],
                                                             coords[static_cast<size_t>(j)]};
        }
    }

    for (int j = 0; j < n; ++j) {
        double yc = 0.5 * (coords[static_cast<size_t>(j)] + coords[static_cast<size_t>(j + 1)]);
        for (int i = 0; i < n; ++i) {
            double xc =
                0.5 * (coords[static_cast<size_t>(i)] + coords[static_cast<size_t>(i + 1)]);
            if (xc > lo + 1e-9 && xc < hi - 1e-9 && yc > lo + 1e-9 && yc < hi - 1e-9) {
                continue;  // Excised solid inner heated square cylinder
            }

            int v00 = vid(i, j);
            int v10 = vid(i + 1, j);
            int v11 = vid(i + 1, j + 1);
            int v01 = vid(i, j + 1);

            bool near_cyl = (xc > lo - 0.12 && xc < hi + 0.12 && yc > lo - 0.12 &&
                             yc < hi + 0.12);
            if (near_cyl || ((i + j) % 3 == 1)) {
                Cell t1, t2;
                if ((i + j) % 2 == 0) {
                    t1.vertices = {v00, v10, v11};
                    t2.vertices = {v00, v11, v01};
                } else {
                    t1.vertices = {v00, v10, v01};
                    t2.vertices = {v10, v11, v01};
                }
                mesh.cells.push_back(t1);
                mesh.cells.push_back(t2);
            } else {
                Cell q;
                q.vertices = {v00, v10, v11, v01};
                mesh.cells.push_back(q);
            }
        }
    }

    mesh.finalize_topology(true, lo, hi);
    return mesh;
}

double HybridMesh::characteristic_h() const {
    double total_v = 0.0;
    for (const auto& c : cells) total_v += c.volume;
    return std::sqrt(total_v / std::max<double>(1.0, static_cast<double>(cells.size())));
}

void HybridMesh::write_vtk(
    const std::string& filepath,
    const std::vector<std::pair<std::string, std::vector<double>>>& scalar_fields,
    const std::vector<std::pair<std::string, std::vector<Vec2>>>& vector_fields) const {
    std::ofstream ofs(filepath);
    if (!ofs) {
        throw std::runtime_error("Cannot open VTK output path: " + filepath);
    }
    ofs << "# vtk DataFile Version 3.0\n";
    ofs << "AnuPravaha-X Hybrid Unstructured Multiphysics FVM Output\n";
    ofs << "ASCII\n";
    ofs << "DATASET UNSTRUCTURED_GRID\n";
    ofs << "POINTS " << vertices.size() << " double\n";
    ofs << std::setprecision(10);
    for (const auto& v : vertices) {
        ofs << v.x << " " << v.y << " 0.0\n";
    }

    size_t list_ints = 0;
    for (const auto& c : cells) {
        list_ints += 1 + c.vertices.size();
    }
    ofs << "\nCELLS " << cells.size() << " " << list_ints << "\n";
    for (const auto& c : cells) {
        ofs << c.vertices.size();
        for (int vid : c.vertices) {
            ofs << " " << vid;
        }
        ofs << "\n";
    }

    ofs << "\nCELL_TYPES " << cells.size() << "\n";
    for (const auto& c : cells) {
        // VTK_TRIANGLE = 5, VTK_QUAD = 9, VTK_POLYGON = 7
        int vtk_type = (c.vertices.size() == 3) ? 5 : ((c.vertices.size() == 4) ? 9 : 7);
        ofs << vtk_type << "\n";
    }

    if (!scalar_fields.empty() || !vector_fields.empty()) {
        ofs << "\nCELL_DATA " << cells.size() << "\n";
        for (const auto& kv : scalar_fields) {
            ofs << "SCALARS " << kv.first << " double 1\n";
            ofs << "LOOKUP_TABLE default\n";
            for (double val : kv.second) {
                ofs << val << "\n";
            }
        }
        for (const auto& kv : vector_fields) {
            ofs << "VECTORS " << kv.first << " double\n";
            for (const auto& vec : kv.second) {
                ofs << vec.x << " " << vec.y << " 0.0\n";
            }
        }
    }
}

}  // namespace anupravaha
