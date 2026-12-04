#!/usr/bin/env bash
# TermoHPC II -- Ejercicio 1: todas las medidas, con ficha de reproducibilidad.
# Uso (desde la carpeta del proyecto):  bash scripts/ej1_medidas.sh
# Variables opcionales: CC=gcc-14  REPS=3
set -euo pipefail
cd "$(dirname "$0")/.."
CC=${CC:-gcc-14}
REPS=${REPS:-3}
mkdir -p results
OUT="results/ej1_$(date +%Y%m%d_%H%M%S).txt"

{
echo "# ===== FICHA DE REPRODUCIBILIDAD ====="
echo "# fecha: $(date '+%Y-%m-%d %H:%M:%S %z')"
echo "# maquina: $(hostname)"
if [[ "$(uname)" == "Darwin" ]]; then
  echo "# sistema: macOS $(sw_vers -productVersion) ($(sw_vers -buildVersion))"
  echo "# cpu: $(sysctl -n machdep.cpu.brand_string), $(sysctl -n hw.physicalcpu) nucleos fisicos ($(sysctl -n hw.perflevel0.physicalcpu 2>/dev/null || echo ?) rendimiento + $(sysctl -n hw.perflevel1.physicalcpu 2>/dev/null || echo ?) eficiencia), $(sysctl -n hw.logicalcpu) logicos"
  echo "# memoria: $(( $(sysctl -n hw.memsize) / 1024 / 1024 / 1024 )) GB"
  echo "# energia: $(pmset -g batt | head -1)"
else
  echo "# sistema: $(uname -srm)"
fi
echo "# compilador: $($CC --version | head -1)"
echo "# opciones: -O3 -march=native -std=c11 -ffp-contract=off (+ -fopenmp en OpenMP, + -DUSA_DOUBLE en double)"
echo "# repeticiones: $REPS por punto; se publica el MINIMO (el ruido solo suma tiempo) y la media"
echo "# cada repeticion reinicia la malla; la inicializacion queda fuera del cronometro"
echo
echo ">> Compilando"
make -s CC="$CC" clean all
echo

echo "# ===== 1. CASO TRIVIAL: malla 8x8 ====="
./jacobi_f 8 1 0 1
./jacobi_f 8 1 1 1
echo "# (dos iteraciones, modo 0, como comprobacion extra)"
./jacobi_f 8 2 0 1
echo

echo "# ===== 2. TIEMPOS DE PARTIDA (float, secuencial) ====="
for N in ${NS_PARTIDA:-1024 2048 4096 8192}; do ./jacobi_f $N 200 0 $REPS; done
./jacobi_f 1024 50 1 $REPS
echo

echo "# ===== 3. DOUBLE FRENTE A FLOAT (secuencial, 300 pasos, modo 0) ====="
for N in ${NS_PREC:-2048 4096 8192}; do
  ./jacobi_d $N 300 0 $REPS
  ./jacobi_f $N 300 0 $REPS
done
echo

echo "# ===== 4. LO QUE SE PIERDE EN PRECISION (N=1024, 300 pasos) ====="
for m in 0 1; do
  ./jacobi_d 1024 300 $m 1 results/ref_d_m$m.bin > /dev/null
  ./jacobi_f 1024 300 $m 1 results/ref_f_m$m.bin > /dev/null
  echo "## modo $m: campo float frente a campo double, con la tolerancia del Lab 1 (1e-9)"
  ./compara results/ref_d_m$m.bin results/ref_f_m$m.bin 1e-9 1e-9 || true
done
echo

echo "# ===== 5. SECUENCIAL FRENTE A OPENMP CON 1 HILO ====="
for cfg in "2048 200 0" "1024 50 1"; do
  ./jacobi_f $cfg 5
  OMP_NUM_THREADS=1 ./jacobi_omp_f $cfg 5
done
echo "## y el resultado es el mismo, bit a bit:"
./jacobi_f 1024 300 0 1 results/seq.bin > /dev/null
OMP_NUM_THREADS=1 ./jacobi_omp_f 1024 300 0 1 results/omp1.bin > /dev/null
./compara results/seq.bin results/omp1.bin
} 2>&1 | tee "$OUT"

echo
echo ">> Resultados guardados en $OUT"
