#pragma once

#include <string>
#include <vector>

#include "anupravaha/mesh.hpp"
#include "anupravaha/mesh3d.hpp"
#include "anupravaha/parallel.hpp"

namespace anupravaha {

// -----------------------------------------------------------------------------
// 1. Native Gmsh v2.2 ASCII Unstructured CAD Mesh Exporter & Importer (.msh)
//    Supports mixed 3-node Triangles (elm-type 2) and 4-node Quadrilaterals (elm-type 3)
// -----------------------------------------------------------------------------
void export_gmsh_msh2(const HybridMesh& mesh, const std::string& filepath);
HybridMesh import_gmsh_msh2(const std::string& filepath);

// -----------------------------------------------------------------------------
// 2. True 3D Collocated Rhie-Chow SIMPLE Incompressible Navier-Stokes Solver
//    on 3D Hybrid Unstructured Meshes (VTK_WEDGE = 13 + VTK_HEXAHEDRON = 12)
//    Benchmark: 3D Cubic Lid-Driven Cavity (Ku, Hirsh & Taylor, JCP 1987)
// -----------------------------------------------------------------------------
struct Cavity3DResult {
    int num_cells{0};
    int num_wedges{0};
    int num_hexes{0};
    int outer_iterations{0};
    double max_mass_imbalance{0.0};
    double u_upper_vortex{0.0};    // u(0.5, 0.5, z ~ 0.88) > 0 near moving top lid z = 1
    double u_return_core{0.0};     // u(0.5, 0.5, z ~ 0.35) < 0 primary 3D recirculation return
    double u_centerline_rmse_ku{0.0};
    std::vector<Vec3> velocity;
    std::vector<double> pressure;
};

Cavity3DResult solve_3d_cavity_simple(const HybridMesh3D& mesh, double Re, int max_outer,
                                      ThreadPool& pool, const std::string& vtk_out = "");

}  // namespace anupravaha
