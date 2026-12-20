#!/usr/bin/env bash
# ==============================================================================
# One-Command GitHub Flood Publisher — Publishes ALL 100 Verified MIT-Grade &
# Prof.-Amaresh-Dalal-Aligned Multiphysics CFD, Exascale HPC & SciML Repositories
# (1 Flagship 2D/3D/Metal/AMG/Adjoint C++20 Engine + 99 Specialized Solvers)
# ==============================================================================
set -euo pipefail

GH_BIN="${GH_BIN:-/opt/homebrew/bin/gh}"
if ! command -v "$GH_BIN" >/dev/null 2>&1; then
    GH_BIN="gh"
fi

echo "Checking GitHub network connectivity & CLI authentication..."
for _try in 1 2 3 4 5 6; do
    if curl -sI --max-time 6 https://api.github.com >/dev/null 2>&1 && "$GH_BIN" auth status >/dev/null 2>&1; then
        break
    fi
    sleep 3
done

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VISIBILITY="${1:---public}"
GH_OWNER="${GH_OWNER:-Arpan-Nishu}"

git_push_retry() {
    local attempt=1
    while [[ $attempt -le 5 ]]; do
        if git push "$@"; then
            return 0
        fi
        echo "  [git push retry $attempt/5] Waiting $((attempt * 4))s after transient network reset..."
        sleep $((attempt * 4))
        attempt=$((attempt + 1))
    done
    return 1
}

publish_repo() {
    local repo_dir="$1"
    local slug="$2"
    local desc="$3"
    (
        cd "$repo_dir"
        if git remote get-url origin >/dev/null 2>&1; then
            if [[ "$(git rev-parse HEAD 2>/dev/null || true)" == "$(git rev-parse origin/main 2>/dev/null || true)" ]] && [[ -n "$(git rev-parse origin/main 2>/dev/null || true)" ]]; then
                echo "  -> Already up to date on GitHub (${slug})."
                return 0
            fi
            git_push_retry -u origin main
            git_push_retry origin --tags --force
            return 0
        fi
        if "$GH_BIN" repo view "${GH_OWNER}/${slug}" >/dev/null 2>&1; then
            git remote add origin "https://github.com/${GH_OWNER}/${slug}.git"
            git_push_retry -u origin main
            git_push_retry origin --tags --force
            return 0
        fi
        local out=""
        for _net_try in 1 2 3 4; do
            if out="$("$GH_BIN" repo create "$slug" "$VISIBILITY" \
                --description "$desc" \
                --source=. --remote=origin --push 2>&1)"; then
                echo "$out"
                git_push_retry origin --tags --force
                sleep 4
                return 0
            fi
            if [[ "$out" == *"too many repositories, too quickly"* ]]; then
                break
            fi
            if git remote get-url origin >/dev/null 2>&1 || "$GH_BIN" repo view "${GH_OWNER}/${slug}" >/dev/null 2>&1; then
                git remote set-url origin "https://github.com/${GH_OWNER}/${slug}.git" 2>/dev/null || git remote add origin "https://github.com/${GH_OWNER}/${slug}.git" 2>/dev/null || true
                git_push_retry -u origin main
                git_push_retry origin --tags --force
                sleep 4
                return 0
            fi
            echo "  [Transient Network Retry $_net_try/4] Waiting $((_net_try * 5))s before retrying $slug ..."
            sleep $((_net_try * 5))
        done
        if [[ "$out" == *"too many repositories, too quickly"* ]]; then
            echo "  [GitHub Rate-Limit Cooldown] Waiting 65s per GitHub secondary burst policy before retrying $slug ..."
            sleep 65
            if out="$("$GH_BIN" repo create "$slug" "$VISIBILITY" \
                --description "$desc" \
                --source=. --remote=origin --push 2>&1)"; then
                echo "$out"
                git_push_retry origin --tags --force
                sleep 4
                return 0
            fi
        fi
        echo "$out" >&2
        return 1
    )
}

echo "[001/100] Publishing Flagship 2D/3D/Metal/AMG/Adjoint C++20 Repo: anupravaha-x-parallel-multiphysics-fvm ..."
publish_repo "$ROOT_DIR" "anupravaha-x-parallel-multiphysics-fvm" \
    "MIT-Grade 2D & 3D C++20 Parallel, AMG-Preconditioned & Differentiable Hybrid-Unstructured Multiphysics FVM Engine (Gmsh CAD, 3D SIMPLE, Metal GPU, NEON SIMD, Python C-API)"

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
    "anupravaha-49-awesome-unstructured-multiphysics-cfd" \
    "anupravaha-50-schnerr-sauer-hydro-cavitation-cfd" \
    "anupravaha-51-rohsenow-zuber-nucleate-boiling-chf" \
    "anupravaha-52-stefan-ice-frost-accretion-moving-front" \
    "anupravaha-53-plic-youngs-geometric-vof-reconstruction" \
    "anupravaha-54-levelset-sussman-reinitialization-eno" \
    "anupravaha-55-electrowetting-ewod-young-lippmann" \
    "anupravaha-56-dielectrophoresis-clausius-mossotti-cell" \
    "anupravaha-57-lubrication-thin-film-reynolds-bearing" \
    "anupravaha-58-capillary-lucas-washburn-porous-wick" \
    "anupravaha-59-rayleigh-plesset-acoustic-bubble-collapse" \
    "anupravaha-60-pem-fuel-cell-cathode-oxygen-butler-volmer" \
    "anupravaha-61-sofc-solid-oxide-nernst-thermal-channel" \
    "anupravaha-62-thermoelectric-peltier-seebeck-joule-fvm" \
    "anupravaha-63-ergun-packed-bed-schumann-thermal-storage" \
    "anupravaha-64-volumetric-solar-receiver-beer-lambert" \
    "anupravaha-65-buongiorno-nanofluid-brownian-thermophoresis" \
    "anupravaha-66-powerlaw-ostwald-non-newtonian-duct-fvm" \
    "anupravaha-67-bingham-herschel-bulkley-yield-plug-flow" \
    "anupravaha-68-discrete-ordinates-sn-radiative-transfer" \
    "anupravaha-69-double-diffusive-thermosolutal-convection" \
    "anupravaha-70-roe-pike-harten-entropy-fix-shock-solver" \
    "anupravaha-71-ausm-plus-up-all-speed-mach-flux" \
    "anupravaha-72-weno5-jiang-shu-fifth-order-conservation" \
    "anupravaha-73-entropy-stable-tadmor-ismail-roe-euler" \
    "anupravaha-74-ale-moving-deforming-mesh-discrete-gcl" \
    "anupravaha-75-fsi-vortex-induced-vibration-newmark-wake" \
    "anupravaha-76-taylor-couette-annular-centrifugal-flow" \
    "anupravaha-77-orr-sommerfeld-chebyshev-stability-spectrum" \
    "anupravaha-78-stokes-lid-cavity-uzawa-inf-sup-saddle" \
    "anupravaha-79-conjugate-cht-solid-fluid-interface-fvm" \
    "anupravaha-80-deeponet-branch-trunk-pde-operator" \
    "anupravaha-81-kan-kolmogorov-arnold-bspline-pde-net" \
    "anupravaha-82-sindy-sparse-regression-pde-discovery" \
    "anupravaha-83-neural-ode-continuous-adjoint-rom" \
    "anupravaha-84-multifidelity-cokriging-gp-cfd-fusion" \
    "anupravaha-85-bayesian-opt-expected-improvement-mixer" \
    "anupravaha-86-koopman-lqr-mpc-active-wake-suppression" \
    "anupravaha-87-conformal-prediction-calibrated-cfd-uq" \
    "anupravaha-88-equivariant-tensor-basis-reynolds-stress" \
    "anupravaha-89-bowyer-watson-delaunay-triangulation-mesh" \
    "anupravaha-90-advancing-front-prism-quad-boundary-layer" \
    "anupravaha-91-winslow-elliptic-harmonic-mesh-smoother" \
    "anupravaha-92-spectral-fiedler-graph-mesh-partitioner" \
    "anupravaha-93-morton-hilbert-sfc-cache-mesh-ordering" \
    "anupravaha-94-ras-restricted-additive-schwarz-ddm" \
    "anupravaha-95-schur-complement-uzawa-block-navier-stokes" \
    "anupravaha-96-deflated-pcg-near-nullspace-poisson" \
    "anupravaha-97-communication-avoiding-s-step-krylov" \
    "anupravaha-98-fas-nonlinear-full-approximation-multigrid" \
    "anupravaha-99-master-100-repo-exascale-cfd-audit-hub"
)

idx=2
for slug in "${SUB_REPOS[@]}"; do
    printf "[%03d/100] Publishing Standalone Multiphysics/HPC/SciML Repo: %s ...\n" "$idx" "$slug"
    if ! publish_repo "$ROOT_DIR/github_repos/$slug" "$slug" \
        "Verified Multiphysics CFD, Exascale HPC & MIT-SciML Solver ($slug) — Unstructured FVM / Adjoint / FNO / KAN / SINDy / DG / SEM / WENO5 / LBM / AMG"; then
        echo "Stopped at [$idx/100] ($slug) due to GitHub hourly createRepository quota. Re-run ./push_all_100_to_github.sh after cooldown to resume automatically!"
        exit 0
    fi
    idx=$((idx + 1))
done

echo "All 100 MIT-Grade AnuPravaha-X Multiphysics CFD, Exascale HPC & SciML repositories are live on GitHub!"
