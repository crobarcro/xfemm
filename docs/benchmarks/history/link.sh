#!/usr/bin/env bash
# Link exactly the same client against either Release build.
set -eu
src=$1/cfemm
b=$2
"${CXX:-c++}" -std=gnu++17 -O3 -DNDEBUG -DXFEMM_MESHER_BACKEND_TANGLE \
  -I"$src/fpproc" -I"$b/libfemm" -I"$src/libfemm" -I"$src/libfemm/liblua" \
  -I"$src/fsolver" -I"$src/fmesher" "$(dirname "$0")/conventional.cpp" \
  "$b/fpproc/libfpproc.a" "$b/fsolver/libfsolver.a" "$b/fmesher/libfmesher.a" \
  "$b/libfemm/libfemm.a" "$b/libfemm/libluacomplex.a" "$b/fmesher/libtriangle.a" \
  "$b/fmesher/libtangle.a" ${PETSC_DIR:+-L"$PETSC_DIR/lib"} $(pkg-config --libs PETSc) -lmpi -o "$3"
