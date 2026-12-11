#!/usr/bin/env bash
# TermoHPC II -- Ejercicio 5: escalabilidad fuerte, techo real y escalabilidad debil.
# Uso (desde la raiz del proyecto):  bash scripts/ej5_medidas.sh
# Variables opcionales:
#   CC=gcc  REPS=5  BIN_MPI=./jacobi_mpi_f  TECHO_M=2000
set -euo pipefail
cd "$(dirname "$0")/.."

if [[ -z "${CC:-}" ]]; then
  if command -v gcc-14 >/dev/null 2>&1; then CC=gcc-14; else CC=gcc; fi
fi
REPS=${REPS:-5}
TECHO_M=${TECHO_M:-2000}
BIN_MPI=${BIN_MPI:-./jacobi_mpi_f}

# Parametros de la campana
N_FUERTE_M0=${N_FUERTE_M0:-4096}
IT_FUERTE_M0=${IT_FUERTE_M0:-200}
N_FUERTE_M1=${N_FUERTE_M1:-1024}
IT_FUERTE_M1=${IT_FUERTE_M1:-100}

# Escalabilidad debil: N(P) = 2 + round((N1 - 2) * sqrt(P)), con N1 = 1024
DEBIL_P=(1 2 4 6 8 12)
DEBIL_N=(1024 1447 2046 2505 2893 3542)
IT_DEBIL_M0=${IT_DEBIL_M0:-200}
IT_DEBIL_M1=${IT_DEBIL_M1:-50}

HILOS_OMP=(1 2 4 6 8 12 16 24)
PROCS_MPI=(1 2 4 6 8 12)

mkdir -p results
STAMP=$(date +%Y%m%d_%H%M%S)
LOG="results/ej5_${STAMP}.txt"
CSV_TECHO="results/ej5_techo.csv"
CSV_FUERTE="results/ej5_fuerte.csv"
CSV_DEBIL="results/ej5_debil.csv"

extrae() {
  echo "$1" | grep -oE "${2}=[^ ]+" | head -n1 | cut -d= -f2
}

MPI_FLAGS=""
if command -v mpirun >/dev/null 2>&1; then
  if mpirun --help 2>&1 | grep -q oversubscribe; then
    MPI_FLAGS="--oversubscribe"
  fi
fi

echo "p,reps,t_min,t_media,gflops" > "$CSV_TECHO"
echo "modo,version,p,N,iter,reps,t_min,t_media,ns_celda" > "$CSV_FUERTE"
echo "modo,version,p,N,iter,reps,t_min,t_media,ns_celda" > "$CSV_DEBIL"

{
echo "# ===== FICHA DE REPRODUCIBILIDAD (EJERCICIO 5) ====="
echo "# fecha: $(date '+%Y-%m-%d %H:%M:%S %z')"
echo "# maquina: $(hostname)"
if [[ "$(uname)" == "Darwin" ]]; then
  echo "# sistema: macOS $(sw_vers -productVersion) ($(sw_vers -buildVersion))"
  echo "# cpu: $(sysctl -n machdep.cpu.brand_string), $(sysctl -n hw.physicalcpu) fisicos, $(sysctl -n hw.logicalcpu) logicos"
  echo "# memoria: $(( $(sysctl -n hw.memsize) / 1024 / 1024 / 1024 )) GB"
  echo "# energia: $(pmset -g batt | head -1)"
else
  echo "# sistema: $(uname -srm)"
  lscpu 2>/dev/null | grep -E "Model name|CPU\(s\)|Thread|Core|L1|L2|L3" | sed 's/^/# /' || true
  free -h 2>/dev/null | head -n2 | sed 's/^/# /' || true
fi
echo "# compilador: $($CC --version | head -1)"
command -v mpirun >/dev/null 2>&1 && echo "# mpi: $(mpirun --version | head -1)" || echo "# mpi: no detectado"
echo "# opciones: -O3 -march=native -std=c11 -ffp-contract=off (+ -fopenmp en OpenMP y techo)"
echo "# protocolo: 1 ejecucion de calentamiento descartada + $REPS repeticiones medidas (se publica minimo y media)"
echo "# formula escalabilidad debil: N(P) = 2 + round((1024 - 2) * sqrt(P))"
echo

echo ">> Compilando jacobi_f, jacobi_omp_f y techo"
make -s CC="$CC" jacobi_f jacobi_omp_f techo
echo

echo "# ===== 1. TECHO REAL DE LA MAQUINA (registros, float) ====="
for p in "${HILOS_OMP[@]}"; do
  ./techo "$p" 1 "$TECHO_M" > /dev/null
  line=$(./techo "$p" "$REPS" "$TECHO_M")
  echo "$line"
  echo "$p,$REPS,$(extrae "$line" t_min),$(extrae "$line" t_media),$(extrae "$line" gflops)" >> "$CSV_TECHO"
done
echo

echo "# ===== 2. ESCALABILIDAD FUERTE (base: jacobi_f secuencial) ====="
for modo in 0 1; do
  if [[ "$modo" -eq 0 ]]; then N=$N_FUERTE_M0; IT=$IT_FUERTE_M0; else N=$N_FUERTE_M1; IT=$IT_FUERTE_M1; fi
  echo "## Modo $modo: N=$N iter=$IT"

  ./jacobi_f "$N" "$IT" "$modo" 1 > /dev/null
  line=$(./jacobi_f "$N" "$IT" "$modo" "$REPS")
  echo "$line"
  echo "$modo,seq,1,$N,$IT,$REPS,$(extrae "$line" t_min),$(extrae "$line" t_media),$(extrae "$line" ns_celda)" >> "$CSV_FUERTE"

  for p in "${HILOS_OMP[@]}"; do
    OMP_NUM_THREADS=$p ./jacobi_omp_f "$N" "$IT" "$modo" 1 > /dev/null
    line=$(OMP_NUM_THREADS=$p ./jacobi_omp_f "$N" "$IT" "$modo" "$REPS")
    echo "$line"
    echo "$modo,omp,$p,$N,$IT,$REPS,$(extrae "$line" t_min),$(extrae "$line" t_media),$(extrae "$line" ns_celda)" >> "$CSV_FUERTE"
  done

  if [[ -x "$BIN_MPI" ]]; then
    for p in "${PROCS_MPI[@]}"; do
      mpirun $MPI_FLAGS -np "$p" "$BIN_MPI" "$N" "$IT" "$modo" 1 > /dev/null
      line=$(mpirun $MPI_FLAGS -np "$p" "$BIN_MPI" "$N" "$IT" "$modo" "$REPS")
      echo "$line"
      echo "$modo,mpi,$p,$N,$IT,$REPS,$(extrae "$line" t_min),$(extrae "$line" t_media),$(extrae "$line" ns_celda)" >> "$CSV_FUERTE"
    done
  else
    echo "# [AVISO] $BIN_MPI no existe todavia; se omite MPI en fuerte (modo $modo)"
  fi
  echo
done

echo "# ===== 3. ESCALABILIDAD DEBIL (trabajo constante por trabajador) ====="
for modo in 0 1; do
  if [[ "$modo" -eq 0 ]]; then IT=$IT_DEBIL_M0; else IT=$IT_DEBIL_M1; fi
  echo "## Modo $modo: iter=$IT"

  for idx in "${!DEBIL_P[@]}"; do
    p=${DEBIL_P[$idx]}
    N=${DEBIL_N[$idx]}

    OMP_NUM_THREADS=$p ./jacobi_omp_f "$N" "$IT" "$modo" 1 > /dev/null
    line=$(OMP_NUM_THREADS=$p ./jacobi_omp_f "$N" "$IT" "$modo" "$REPS")
    echo "$line"
    echo "$modo,omp,$p,$N,$IT,$REPS,$(extrae "$line" t_min),$(extrae "$line" t_media),$(extrae "$line" ns_celda)" >> "$CSV_DEBIL"

    if [[ -x "$BIN_MPI" ]]; then
      mpirun $MPI_FLAGS -np "$p" "$BIN_MPI" "$N" "$IT" "$modo" 1 > /dev/null
      line=$(mpirun $MPI_FLAGS -np "$p" "$BIN_MPI" "$N" "$IT" "$modo" "$REPS")
      echo "$line"
      echo "$modo,mpi,$p,$N,$IT,$REPS,$(extrae "$line" t_min),$(extrae "$line" t_media),$(extrae "$line" ns_celda)" >> "$CSV_DEBIL"
    fi
  done
  [[ -x "$BIN_MPI" ]] || echo "# [AVISO] $BIN_MPI no existe todavia; se omite MPI en debil (modo $modo)"
  echo
done
} 2>&1 | tee "$LOG"

echo
echo ">> Log: $LOG"
echo ">> CSV: $CSV_TECHO  $CSV_FUERTE  $CSV_DEBIL"
