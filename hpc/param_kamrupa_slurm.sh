#!/bin/bash
#SBATCH --job-name=AnuPravahaX_HybridFVM
#SBATCH --partition=standard
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=12
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=results/param_kamrupa_%j.out
#SBATCH --error=results/param_kamrupa_%j.err

# ==============================================================================
# IIT Guwahati PARAM Kamrupa Supercomputing Facility — Hybrid MPI + OpenMP Script
# Target Lab: AnuPravaha CFD Lab (Prof. Amaresh Dalal, Mechanical Engineering)
# ==============================================================================

set -euo pipefail

module purge
module load gcc/11.2.0 openmpi/4.1.2 || true

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export OMP_PROC_BIND=close
export OMP_PLACES=cores

echo "Building AnuPravaha-X Native C++17 Multiphysics Benchmark & MPI Halo Kernel..."
make all
mpicxx -std=c++17 -O3 -fopenmp -DANUPRAVAHA_HAS_MPI -Iinclude \
    hpc/mpi_halo_benchmark.cpp src/mesh.cpp src/parallel.cpp -o bin/anupravaha_mpi

echo "Running Multi-Thread Multiphysics Verification & Strong-Scaling Suite..."
./bin/anupravaha_benchmark

echo "Running Distributed-Memory MPI Subdomain Halo-Exchange Scaling..."
mpirun -np ${SLURM_NTASKS:-8} ./bin/anupravaha_mpi
