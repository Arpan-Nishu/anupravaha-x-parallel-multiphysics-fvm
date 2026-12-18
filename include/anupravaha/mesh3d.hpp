#pragma once

#include <cmath>
#include <string>
#include <vector>

#include "anupravaha/parallel.hpp"

namespace anupravaha {

struct Vec3 {
    double x{0.0};
    double y{0.0};
    double z{0.0};

    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& o) {
        x += o.x;
        y += o.y;
        z += o.z;
        return *this;
    }
};

inline double dot3(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross3(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm2_3(const Vec3& a) { return dot3(a, a); }
inline double norm3(const Vec3& a) { return std::sqrt(dot3(a, a)); }

struct Cell3D {
    int id{0};
    int vtk_type{12};  // 12 = VTK_HEXAHEDRON (8 verts), 13 = VTK_WEDGE (6 verts)
    std::vector<int> vertices;
    std::vector<std::vector<int>> local_faces;  // Outward CCW vertex rings
    std::vector<int> faces;
    std::vector<double> face_signs;
    Vec3 centroid{0.0, 0.0, 0.0};
    double volume{0.0};
};

struct Face3D {
    int id{0};
    std::vector<int> vertices;
    int owner{-1};
    int neighbor{-1};
    bool is_boundary{true};

    Vec3 centroid{0.0, 0.0, 0.0};
    Vec3 area_vec{0.0, 0.0, 0.0};
    double area{0.0};

    Vec3 d_PN{0.0, 0.0, 0.0};
    double dist_PN{0.0};
    Vec3 E_vec{0.0, 0.0, 0.0};
    Vec3 T_vec{0.0, 0.0, 0.0};
    double E_mag{0.0};
    double interp_lambda{0.5};
    Vec3 skew_vec{0.0, 0.0, 0.0};
};

struct MMS3DResult {
    int n_base{0};
    int num_cells{0};
    int num_wedges{0};
    int num_hexes{0};
    double h{0.0};
    double l2_error{0.0};
    double linf_error{0.0};
};

class HybridMesh3D {
public:
    std::vector<Vec3> vertices;
    std::vector<Cell3D> cells;
    std::vector<Face3D> faces;
    int num_wedges{0};
    int num_hexes{0};
    double lx{1.0}, ly{1.0}, lz{1.0};

    // Precomputed 3D CSR WLSQ gradient stencil
    std::vector<int> wlsq_row_ptr;
    std::vector<int> wlsq_nbr_idx;
    std::vector<Vec3> wlsq_weights;

    static HybridMesh3D build_hybrid_box_3d(int nx, int ny, int nz, double lx = 1.0,
                                            double ly = 1.0, double lz = 1.0,
                                            double skew_amp = 0.0);

    double total_volume() const;
    double max_gcl_residual() const;
    void compute_wlsq_gradients(const std::vector<double>& phi, std::vector<Vec3>& grad_out,
                                ThreadPool& pool) const;
    double verify_linear_wlsq_exactness(ThreadPool& pool) const;

    void write_vtk_3d(
        const std::string& filepath,
        const std::vector<std::pair<std::string, std::vector<double>>>& scalar_fields) const;

private:
    void finalize_3d_topology_and_wlsq();
};

MMS3DResult solve_3d_hybrid_mms(int n_base, double skew_amp, ThreadPool& pool,
                                const std::string& vtk_out = "");

}  // namespace anupravaha
