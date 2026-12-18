#pragma once

#include <cmath>
#include <string>
#include <utility>
#include <vector>

namespace anupravaha {

struct Vec2 {
    double x{0.0};
    double y{0.0};

    Vec2 operator+(const Vec2& o) const { return {x + o.x, y + o.y}; }
    Vec2 operator-(const Vec2& o) const { return {x - o.x, y - o.y}; }
    Vec2 operator*(double s) const { return {x * s, y * s}; }
    Vec2& operator+=(const Vec2& o) {
        x += o.x;
        y += o.y;
        return *this;
    }
};

inline double dot(const Vec2& a, const Vec2& b) { return a.x * b.x + a.y * b.y; }
inline double cross2d(const Vec2& a, const Vec2& b) { return a.x * b.y - a.y * b.x; }
inline double norm2(const Vec2& a) { return a.x * a.x + a.y * a.y; }
inline double norm(const Vec2& a) { return std::hypot(a.x, a.y); }

enum class BCTag : int {
    None = 0,
    Left = 1,
    Right = 2,
    Bottom = 3,
    Top = 4,
    InnerHotCylinder = 5
};

struct Cell {
    int id{0};
    int zone_id{0};
    std::vector<int> vertices;
    std::vector<int> faces;
    std::vector<double> face_signs;  // +1 if owner == id, -1 if neighbor == id
    Vec2 centroid{0.0, 0.0};
    double volume{0.0};
};

struct Face {
    int id{0};
    int v0{0};
    int v1{0};
    int owner{-1};
    int neighbor{-1};
    bool is_boundary{true};
    BCTag bc_tag{BCTag::None};

    Vec2 centroid{0.0, 0.0};
    Vec2 area_vec{0.0, 0.0};  // Outward from owner: S_f = A_f * n_f
    Vec2 normal{0.0, 0.0};
    double area{0.0};

    Vec2 d_PN{0.0, 0.0};      // x_N - x_P (interior) or x_f - x_P (boundary)
    double dist_PN{0.0};
    double ortho_dist{0.0};   // d_PN . n_f

    Vec2 E_vec{0.0, 0.0};     // Over-relaxed orthogonal component
    Vec2 T_vec{0.0, 0.0};     // Non-orthogonal cross-diffusion component (S_f - E_f)
    double E_mag{0.0};        // ||E_vec||

    double interp_lambda{0.5};  // Weight of neighbor N at projection x_f'
    Vec2 skew_vec{0.0, 0.0};    // x_f - ((1-lambda)*x_P + lambda*x_N)
};

class HybridMesh {
public:
    std::vector<Vec2> vertices;
    std::vector<Cell> cells;
    std::vector<Face> faces;
    int num_triangles{0};
    int num_quads{0};
    double lx{1.0};
    double ly{1.0};

    static HybridMesh build_hybrid_box(int nx, int ny, double lx = 1.0, double ly = 1.0,
                                       double skew_amp = 0.0);

    static HybridMesh build_square_cylinder_enclosure(int n_grid, double cyl_width = 0.25);

    void finalize_topology(bool has_inner_hole = false, double hole_lo = 0.0,
                           double hole_hi = 0.0);

    double characteristic_h() const;

    void write_vtk(
        const std::string& filepath,
        const std::vector<std::pair<std::string, std::vector<double>>>& scalar_fields,
        const std::vector<std::pair<std::string, std::vector<Vec2>>>& vector_fields) const;
};

}  // namespace anupravaha
