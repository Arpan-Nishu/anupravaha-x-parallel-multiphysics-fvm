#!/usr/bin/env bash
# ==============================================================================
# One-Command GitHub Publisher — Floods Your GitHub Account with ALL 15 Verified
# AnuPravaha-X Parallel Multiphysics CFD Repositories (Flagship C++17 + 14 Modules)
# ==============================================================================
set -euo pipefail

GH_BIN="${GH_BIN:-/opt/homebrew/bin/gh}"
if ! command -v "$GH_BIN" >/dev/null 2>&1; then
    GH_BIN="gh"
fi

echo "Checking GitHub CLI authentication..."
if ! "$GH_BIN" auth status >/dev/null 2>&1; then
    echo "Please sign in once via browser:"
    "$GH_BIN" auth login --hostname github.com --git-protocol https --web --scopes workflow
fi

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VISIBILITY="${1:---public}"

echo "[1/15] Publishing Flagship C++17 Repo: anupravaha-x-parallel-multiphysics-fvm ..."
(
    cd "$ROOT_DIR"
    "$GH_BIN" repo create "anupravaha-x-parallel-multiphysics-fvm" "$VISIBILITY" \
        --description "C++17 Parallel Cell-Centered Finite Volume Multiphysics CFD Solver on Hybrid Unstructured Meshes (Tri+Quad, Rhie-Chow SIMPLE, CHT, EHD, Battery-PCM)" \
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
    "anupravaha-14-pod-ml-cfd-surrogate-framework"
)

idx=2
for slug in "${SUB_REPOS[@]}"; do
    echo "[$idx/15] Publishing Standalone Multiphysics Repo: $slug ..."
    (
        cd "$ROOT_DIR/github_repos/$slug"
        "$GH_BIN" repo create "$slug" "$VISIBILITY" \
            --description "Verified Multiphysics CFD Solver Module ($slug) — Unstructured FVM / LBM / EHD / PCM / HPC Suite" \
            --source=. --remote=origin --push || git push -u origin main --tags
    )
    idx=$((idx + 1))
    sleep 1
done

echo "All 15 AnuPravaha-X Multiphysics CFD repositories pushed to GitHub!"
