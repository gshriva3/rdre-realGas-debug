#!/usr/bin/env bash
set -euo pipefail

# Mach numbers to run
MIS=(0.40 0.50 0.60 0.70)

# Sound speed at inlet [m/s] — quick start value.
# Replace with your exact a = sqrt(gamma*R*T/Wmix) if needed.
A_SOUND=350.0

# MPI ranks and solver path
NP=${NP:-16}
SOLVER="$HOME/realGasDetonationFoam/applications/solvers/realGasDetonationFoam_Sutherland"

BASE="baseCase"
LOGDIR="logs"
mkdir -p runs "${LOGDIR}"

for M in "${MIS[@]}"; do
  CASE="runs/Mi_${M}"
  echo "[*] Preparing ${CASE}"
  rsync -a --delete "${BASE}/" "${CASE}/"

  # Compute U_in = Mi * a
  UIN=$(python3 - <<PY
M=${M}; a=${A_SOUND}
print(f"{M*a:.6f}")
PY
  )

  # Replace the token in 0/U
  sed -i "s/\$UIN/${UIN}/g" "${CASE}/0/U"

  # (Optional) record provenance
  printf "Mi=%s\nUin=%s m/s\n" "${M}" "${UIN}" > "${CASE}/Mi.info"

  # Build, initialize, decompose, run, reconstruct
  (
    cd "${CASE}"
    blockMesh
    setFields
    decomposePar -force
    mpirun -np "${NP}" "${SOLVER}" -parallel -case . > "../${LOGDIR}/run_${M}.log" 2>&1
    reconstructPar
  )

  echo "[+] Finished Mi=${M} (Uin=${UIN} m/s)"
done
EOF
chmod +x sweep.sh

