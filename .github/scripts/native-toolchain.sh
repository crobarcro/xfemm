#!/usr/bin/env bash
# Run inside the Debian 13 native CI containers. Keep the legacy matrix
# entries on the same compiler and distribution without pulling in PETSc.
set -eu
packages=(build-essential cmake pkg-config python3 time util-linux)
if [[ ${XFEMM_SOLVER_BACKEND:-petsc} == petsc ]]; then
    packages+=(libpetsc-complex3.22-dev libopenmpi-dev)
fi
apt-get update
DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends "${packages[@]}"
if [[ ${XFEMM_SOLVER_BACKEND:-petsc} == petsc ]]; then
    pkg-config --modversion PETSc
    pkg-config --exact-version=3.22.5 PETSc
fi
