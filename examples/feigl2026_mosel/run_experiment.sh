#!/usr/bin/env bash
# Run the default and Feigl et al. (2026) MPR variants for the Mosel example (domain_01).
#
# Usage: run_experiment.sh <mhm executable> <run root> [python] [repeats] [threads]
#   python   interpreter with numpy and netCDF4 (default: python3)
#   repeats  number of timed repetitions per variant (default: 1)
#   threads  OMP_NUM_THREADS for OpenMP builds (default: unchanged)
#
# Every variant runs in its own directory below <run root> with identical forcings, period,
# parameters and outputs; only the MPR transfer-function selection (and its predictors) differ.
set -euo pipefail

if (($# < 2)); then
  sed -n '2,10p' "$0"
  exit 1
fi
exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
mkdir -p "$2"
root=$(cd "$2" && pwd)
python=${3:-python3}
repeats=${4:-1}
if (($# >= 5)); then
  export OMP_NUM_THREADS="$5"
fi
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
input=$(cd "${here}/../domain_01/input" && pwd)
params="${here}/../domain_01/parameters.nml"

mkdir -p "${root}/predictors"
"${python}" -I "${here}/prepare_predictors.py" "${input}/meteo/tavg.nc" "${input}/morph/input.nc" \
  "${root}/predictors/mat.nc" | tee "${root}/predictors/prepare_predictors.log"

TIMEFORMAT='%R'
run_variant() {
  local name="$1" nml="$2" rep dir
  dir="${root}/${name}"
  mkdir -p "${dir}/output" "${dir}/restart"
  ln -sfn "${input}" "${dir}/input"
  ln -sfn "${root}/predictors" "${dir}/predictors"
  cp "${here}/${nml}" "${dir}/mhm.nml"
  cp "${params}" "${dir}/parameters.nml"
  cp "${here}/outputs.nml" "${dir}/outputs.nml"
  : > "${dir}/runtime_seconds.txt"
  for ((rep = 1; rep <= repeats; rep++)); do
    echo "Running ${name} (${rep}/${repeats})"
    { time (cd "${dir}" && "${exe}" -n mhm.nml -p parameters.nml -o outputs.nml > mhm.log 2>&1); } \
      2>> "${dir}/runtime_seconds.txt"
  done
}

run_variant default mhm_default.nml
run_variant feigl mhm_feigl.nml
# Restart check: restore the Feigl parameters from the MPR restart written above.
mkdir -p "${root}/feigl_restart"
ln -sfn "${root}/feigl/restart" "${root}/feigl_restart/restart_in"
run_variant feigl_restart mhm_feigl_restart.nml

"${python}" -I "${here}/evaluate.py" "${root}" "${input}" | tee "${root}/evaluation.md"
