#!/usr/bin/env bash
set -euo pipefail

# -----------------------------
# Option B: Force OpenFOAM-6
# -----------------------------
# Make sure this is the correct path on your machine:
source /home/gaura/OpenFOAM-6/etc/bashrc

# Mach numbers to run
MIS=(0.40 0.50 0.60 0.70)

# Sound speed at inlet [m/s]
A_SOUND=350.0

# Physical cores = 11 on your CPU; run 1 MPI rank per core
NP=${NP:-11}
SOLVER=${SOLVER:-detonationNSFoam_Sutherland}

# Force 1 thread per MPI rank
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OMP_PLACES=${OMP_PLACES:-cores}
export OMP_PROC_BIND=${OMP_PROC_BIND:-close}

BASE="baseCase"
RUNROOT="runs"
LOGDIR="logs"

TOPDIR="$(pwd)"
LOGPATH="${TOPDIR}/${LOGDIR}"

mkdir -p "${RUNROOT}" "${LOGPATH}"

# --- sanity checks ---
if [[ ! -f "${BASE}/system/controlDict" ]]; then
  echo "ERROR: ${BASE}/system/controlDict not found."
  exit 2
fi

if [[ ! -f "${BASE}/constant/thermophysicalProperties" ]]; then
  echo "ERROR: ${BASE}/constant/thermophysicalProperties not found."
  exit 2
fi

command -v "${SOLVER}" >/dev/null 2>&1 || {
  echo "ERROR: solver not found on PATH: ${SOLVER}"
  echo "Try: which detonationNSFoam_Sutherland"
  exit 3
}

SOLVER_PATH="$(command -v "${SOLVER}")"

# --- Option B correctness checks (prevent mixed OpenFOAM trees) ---
# 1) Solver binary should be from OpenFOAM-6 tree
if echo "${SOLVER_PATH}" | grep -q "/OpenFOAM/gaura-6/"; then
  echo "ERROR: ${SOLVER} resolves to gaura-6 binary:"
  echo "  ${SOLVER_PATH}"
  echo "For Option B, rebuild/install this solver under OpenFOAM-6 and ensure PATH points to it."
  exit 90
fi

# 2) Runtime libs must NOT pull anything from gaura-6 (this prevents double-free crashes)
if ldd "${SOLVER_PATH}" | grep -q "/OpenFOAM/gaura-6/"; then
  echo "ERROR: Mixed libraries detected! ${SOLVER} links against gaura-6 somewhere:"
  ldd "${SOLVER_PATH}" | grep "/OpenFOAM/gaura-6/" || true
  echo "Fix: rebuild ALL custom libs/solver using OpenFOAM-6 environment only."
  exit 91
fi

# Optional: also ensure it IS using OpenFOAM-6 libs (helps catch weird PATH cases)
if ! ldd "${SOLVER_PATH}" | grep -q "/OpenFOAM-6/"; then
  echo "WARNING: ${SOLVER} does not show /OpenFOAM-6/ in ldd output."
  echo "This is unusual — verify your OpenFOAM-6 install and solver build."
fi

# Abort early if PengRobinsonGas is still selected (OpenFOAM-6 standard psiReactionThermo list you showed doesn't include PR)
if grep -q "equationOfState[[:space:]]\+PengRobinsonGas" "${BASE}/constant/thermophysicalProperties"; then
  echo "ERROR: ${BASE}/constant/thermophysicalProperties uses PengRobinsonGas."
  echo "Your current runtime thermo tables (psiReactionThermo list) did not include PR."
  echo "Fix now: set equationOfState to perfectGas for this sweep."
  exit 4
fi

# If dynamicMeshDict exists but is not a valid FoamFile header, remove it (optional)
if [[ -f "${BASE}/constant/dynamicMeshDict" ]]; then
  if ! head -n 30 "${BASE}/constant/dynamicMeshDict" | grep -q "FoamFile"; then
    echo "[i] ${BASE}/constant/dynamicMeshDict is not a valid OpenFOAM dict; removing it."
    rm -f "${BASE}/constant/dynamicMeshDict"
  fi
fi

echo "[i] Using solver: ${SOLVER_PATH}"
echo "[i] NP=${NP}, OMP_NUM_THREADS=${OMP_NUM_THREADS}"
echo "[i] OpenFOAM project dir: ${WM_PROJECT_DIR:-unknown}"

for M in "${MIS[@]}"; do
  CASE="${RUNROOT}/Mi_${M}"
  echo "[*] Preparing ${CASE}"

  rsync -a --delete "${BASE}/" "${CASE}/"

  # Compute U_in = Mi * a
  UIN=$(python3 - <<PY
M=${M}; a=${A_SOUND}
print(f"{M*a:.6f}")
PY
  )

  # Replace the token in 0/U
  sed -i "s/\\\$UIN/${UIN}/g" "${CASE}/0/U"
  # enforce OpenFOAM formatting: "uniform (" not "uniform("
  sed -i 's/uniform(/uniform (/g' "${CASE}/0/U"

  printf "Mi=%s\nUin=%s m/s\nNP=%s\nOMP_NUM_THREADS=%s\nSOLVER=%s\n" \
    "${M}" "${UIN}" "${NP}" "${OMP_NUM_THREADS}" "${SOLVER_PATH}" > "${CASE}/Mi.info"

  (
    cd "${CASE}"

    # Ensure decomposition count matches NP
    if [[ -f system/decomposeParDict ]]; then
      sed -i -E "s/^(\\s*numberOfSubdomains\\s+)[0-9]+\\s*;/\\1${NP};/" system/decomposeParDict
    fi

    # Clean mesh + old decomposed dirs
    rm -rf constant/polyMesh processor*

    blockMesh

    if [[ -f system/setFieldsDict ]]; then
      setFields
    else
      echo "[i] No system/setFieldsDict found; skipping setFields"
    fi

    decomposePar -force

    # Log file lives in TOPDIR/logs regardless of cd
    mpirun --use-hwthread-cpus -np "${NP}" "${SOLVER}" -parallel -case . \
      > "${LOGPATH}/run_${M}.log" 2>&1

    reconstructPar -latestTime
  )

  echo "[+] Finished Mi=${M} (Uin=${UIN} m/s)"
done

echo "[✓] Sweep completed."

