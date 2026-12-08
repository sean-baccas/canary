#!/usr/bin/env bash
# Mesh convergence runs of TEAM Problem 13 on the tetrahedral and hexahedral meshes.
#
# Run from the problem_13 directory:
#   ./team13_convergence.sh                      # the default ladder below
#   ./team13_convergence.sh hex_p1_r2 hex_p3_r0  # chosen runs only
#
# Environment:
#   EXE    MOOSE executable (default $MOOSE_DIR/test/moose_test-opt)
#   MPI    launcher prefix, e.g. "mpiexec -n 8" (default none)
#   EXTRA  further command-line overrides passed to every run
#
# A run is named <mesh>_p<order>_r<refinements>. Refinement is MFEM uniform
# refinement of the file mesh, applied through the leading-colon (global)
# parameter so that the coil source sub-apps refine identically and the copy
# transfers still see the same spaces. Every refinement halves h and multiplies
# the element count by 8. A run whose CSV already exists is skipped.
set -uo pipefail

EXE=${EXE:-$MOOSE_DIR/test/moose_test-opt}
MPI=${MPI:-}
EXTRA=${EXTRA:-}
OUT=OutputData/convergence
mkdir -p "$OUT"

runs=("$@")
[ ${#runs[@]} -eq 0 ] && runs=(hex_p1_r0 hex_p1_r1 hex_p2_r0 tet_p1_r0 tet_p1_r1 tet_p2_r0)

for run in "${runs[@]}"; do
  IFS=_ read -r mesh p r <<<"$run"
  case $mesh in
    tet) mesh_file=team13.e ;;
    hex) mesh_file=team13_hex.e ;;
    *) echo "unknown mesh in $run" >&2; exit 1 ;;
  esac
  # The FIRST/CONSTANT and SECOND/FIRST pairings of team13.i: B drops an order.
  case $p in
    p1) fe=FIRST; flux=CONSTANT ;;
    p2) fe=SECOND; flux=FIRST ;;
    p3) fe=THIRD; flux=SECOND ;;
    *) echo "unknown order in $run" >&2; exit 1 ;;
  esac
  nref=${r#r}

  if [ -f "$OUT/$run.csv" ]; then
    echo "== $run: $OUT/$run.csv exists, skipping"
    continue
  fi

  echo "== $run: $mesh_file, fe_order=$fe, serial_refine=$nref"
  start=$(date +%s)
  # shellcheck disable=SC2086
  if ! $MPI "$EXE" -i team13.i \
    mesh_file=$mesh_file fe_order=$fe flux_order=$flux \
    :Mesh/serial_refine=$nref \
    Outputs/ParaViewDataCollection/enable=false \
    Outputs/ReportedPostprocessors/file_base=$OUT/$run \
    $EXTRA 2>&1 | tee "$OUT/$run.log"; then
    # A failed run can leave a CSV holding only the initial row, which would
    # otherwise make the next invocation skip the run.
    rm -f "$OUT/$run.csv"
    echo "== $run FAILED, see $OUT/$run.log" >&2
    continue
  fi
  echo "$(( $(date +%s) - start ))" > "$OUT/$run.walltime"
done
