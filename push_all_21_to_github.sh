#!/usr/bin/env bash
# ==============================================================================
# One-Command GitHub Flood Publisher — Publishes ALL 21 Verified MIT-Grade &
# AnuPravaha-Aligned Multiphysics CFD Repositories to Your GitHub Account
# (1 Flagship C++20 Parallel Unstructured Engine + 20 Specialized CFD/SciML Repos)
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

echo "[1/21] Publishing Flagship C++20 Repo: anupravaha-x-parallel-multiphysics-fvm ..."
(
    cd "$ROOT_DIR"
    "$GH_BIN" repo create "anupravaha-x-parallel-multiphysics-fvm" "$VISIBILITY" \
        --description "MIT-Grade C++20 Parallel Hybrid-Unstructured Multiphysics FVM Solver (Tri+Quad, RCM, Dual-AD, Rhie-Chow SIMPLE, Venkatakrishnan MUSCL, EHD, Battery-PCM)" \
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
    "anupravaha-20-microbial-fuel-cell-biofilm-reactive-cfd"
)

idx=2
for slug in "${SUB_REPOS[@]}"; do
    echo "[$idx/21] Publishing Standalone Multiphysics/SciML Repo: $slug ..."
    (
        cd "$ROOT_DIR/github_repos/$slug"
        "$GH_BIN" repo create "$slug" "$VISIBILITY" \
            --description "Verified Multiphysics CFD & SciML Solver ($slug) — Unstructured FVM / Adjoint / FNO-2D / LBM / EHD / PCM / HPC" \
            --source=. --remote=origin --push || git push -u origin main --tags
    )
    idx=$((idx + 1))
    sleep 1
done

echo "All 21 MIT-Grade AnuPravaha-X Multiphysics CFD & SciML repositories are live on GitHub!"
