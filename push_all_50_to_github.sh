#!/usr/bin/env bash
# ==============================================================================
# One-Command GitHub Flood Publisher — Publishes ALL 50 Verified MIT-Grade &
# Prof.-Amaresh-Dalal-Aligned Multiphysics CFD, HPC & SciML Repositories
# (1 Flagship 2D/3D C++20 Unstructured Engine + 49 Specialized CFD/SciML Repos)
# ==============================================================================
set -euo pipefail

GH_BIN="${GH_BIN:-/opt/homebrew/bin/gh}"
if ! command -v "$GH_BIN" >/dev/null 2>&1; then
    GH_BIN="gh"
fi

echo "Checking GitHub CLI authentication..."
if ! "$GH_BIN" auth status >/dev/null 2>&1; then
    echo "Please authenticate once via browser:"
    "$GH_BIN" auth login --hostname github.com --git-protocol https --web --scopes workflow
fi

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VISIBILITY="${1:---public}"

echo "[01/50] Publishing Flagship 2D/3D C++20 Repo: anupravaha-x-parallel-multiphysics-fvm ..."
(
    cd "$ROOT_DIR"
    "$GH_BIN" repo create "anupravaha-x-parallel-multiphysics-fvm" "$VISIBILITY" \
        --description "MIT-Grade 2D & 3D C++20 Parallel Hybrid-Unstructured Multiphysics FVM Engine (Tri+Quad, Wedge+Hex, RCM, Dual-AD, SIMPLE, MUSCL-HLL, EHD, Battery-PCM)" \
        --source=. --remote=origin --push || git push -u origin main --tags
)

SUB_REPOS=(
    "anupravaha-01-hybrid-unstructured-mesh-partitioner" \
    "anupravaha-02-parallel-krylov-amg-cfd-solvers" \
    "anupravaha-03-rhie-chow-simple-simplec-piso-fvm" \
    "anupravaha-04-wavy-enclosure-bluff-natural-convection" \
    "anupravaha-05-clsvof-two-phase-interfacial-solver" \
    "anupravaha-06-leaky-dielectric-ehd-droplet-solver" \
    "anupravaha-07-li-ion-battery-pcm-hybrid-cooling" \
    "anupravaha-08-vanadium-redox-flow-battery-cfd" \
    "anupravaha-09-supercritical-fluid-htd-channel-solver" \
    "anupravaha-10-lbm-d2q9-microfluidic-droplet-solver" \
    "anupravaha-11-p1-radiative-convective-fvm-solver" \
    "anupravaha-12-mhd-hartmann-lorentz-fvm-solver" \
    "anupravaha-13-viscoelastic-oldroyd-b-fvm-solver" \
    "anupravaha-14-pod-ml-cfd-surrogate-framework" \
    "anupravaha-15-fourier-neural-operator-cfd-sciml" \
    "anupravaha-16-differentiable-fvm-discrete-adjoint-opt" \
    "anupravaha-17-rcm-coloring-cache-spmv-hpc-bench" \
    "anupravaha-18-muscl-venkatakrishnan-hllc-euler-fvm" \
    "anupravaha-19-gpu-chebyshev-polynomial-multigrid-cfd" \
    "anupravaha-20-microbial-fuel-cell-biofilm-reactive-cfd" \
    "anupravaha-21-3d-hybrid-wedge-hex-unstructured-fvm" \
    "anupravaha-22-immersed-boundary-ghost-cell-cfd" \
    "anupravaha-23-micro-auv-myring-hull-drag-adjoint-opt" \
    "anupravaha-24-boiler-esp-duct-ash-collection-cfd" \
    "anupravaha-25-hydro-turbine-runner-cascade-cfd" \
    "anupravaha-26-metal-hydride-coupled-h2-beds-cfd" \
    "anupravaha-27-turbulence-sst-k-omega-loglaw-fvm" \
    "anupravaha-28-dispersed-droplet-d2-law-evaporation" \
    "anupravaha-29-laser-marangoni-melt-pool-solidification" \
    "anupravaha-30-burke-schumann-diffusion-flame-cfd" \
    "anupravaha-31-low-mach-variable-density-precond-fvm" \
    "anupravaha-32-discontinuous-galerkin-dg-p2-conservation" \
    "anupravaha-33-spectral-element-gll-high-order-pde" \
    "anupravaha-34-wcsph-meshfree-free-surface-dam-break" \
    "anupravaha-35-pinn-inverse-navier-stokes-discovery" \
    "anupravaha-36-meshgraphnets-unstructured-gnn-cfd" \
    "anupravaha-37-ensemble-kalman-inversion-cfd-da" \
    "anupravaha-38-polynomial-chaos-uq-sobol-thermal-cfd" \
    "anupravaha-39-dmd-koopman-cylinder-wake-modes" \
    "anupravaha-40-parareal-parallel-in-time-pde-solver" \
    "anupravaha-41-mixed-precision-fp32-fp64-krylov" \
    "anupravaha-42-quadtree-amr-kelly-error-estimator" \
    "anupravaha-43-cutcell-cartesian-embedded-boundary" \
    "anupravaha-44-mrt-lbm-thermal-double-distribution" \
    "anupravaha-45-microchannel-pinfin-pec-conjugate-opt" \
    "anupravaha-46-cahn-hilliard-phase-field-coalescence" \
    "anupravaha-47-poisson-boltzmann-electroosmotic-flow" \
    "anupravaha-48-darcy-brinkman-forchheimer-porous-fvm" \
    "anupravaha-49-awesome-unstructured-multiphysics-cfd"
)

idx=2
for slug in "${SUB_REPOS[@]}"; do
    printf "[%02d/50] Publishing Standalone Multiphysics/HPC/SciML Repo: %s ...\n" "$idx" "$slug"
    (
        cd "$ROOT_DIR/github_repos/$slug"
        "$GH_BIN" repo create "$slug" "$VISIBILITY" \
            --description "Verified Multiphysics CFD, Exascale HPC & SciML Solver ($slug) — Unstructured FVM / Adjoint / FNO-2D / DG / SEM / LBM / EHD / PCM / AUV" \
            --source=. --remote=origin --push || git push -u origin main --tags
    )
    idx=$((idx + 1))
    sleep 1
done

echo "All 50 MIT-Grade AnuPravaha-X Multiphysics CFD, HPC & SciML repositories are live on GitHub!"
