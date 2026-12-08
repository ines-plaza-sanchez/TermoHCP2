#!/usr/bin/env bash
# TermoHPC II -- Ejercicio 2: verificacion numerica de las tres versiones.
#
# Uso (desde la carpeta del proyecto):  bash scripts/ej2_verificacion.sh
# Variables opcionales:
#   CC=gcc-14             compilador de OpenMP (en el Mac, el de Homebrew)
#   MPIRUN=mpirun         lanzador de MPI
#   MPIRUN_OPTS="..."     opciones extra (p. ej. --oversubscribe si P > nucleos)
#   TOL_FIRMA=1e-5        error relativo maximo de la firma (declarado ANTES de medir)
#   TOL_CAMPO=1e-3        diferencia maxima del campo, en grados (idem)
#
# Contrato con las otras versiones (Ejercicios 3 y 4). Cada una debe:
#   * llamarse ./jacobi_mpi_f  (se lanza con  mpirun -np P)  y  ./jacobi_gpu_f
#     (si falta alguno, sus filas salen como PENDIENTE y el resto sigue);
#   * aceptar los mismos argumentos que jacobi.c:  N iter modo reps [campo.bin];
#   * imprimir en una linea  suma=...  norma2=...  maxabs=...  (formato %.12e);
#   * guardar el campo, si se le pide, con el mismo formato binario que jacobi.c.
set -uo pipefail
cd "$(dirname "$0")/.."

CC=${CC:-gcc-14}
MPIRUN=${MPIRUN:-mpirun}
MPIRUN_OPTS=${MPIRUN_OPTS:-}
TOL_FIRMA=${TOL_FIRMA:-1e-5}
TOL_CAMPO=${TOL_CAMPO:-1e-3}
N_TABLA=${N_TABLA:-1024}
IT_TABLA=${IT_TABLA:-512}
D=results/ej2
mkdir -p "$D"
OUT="results/ej2_$(date +%Y%m%d_%H%M%S).txt"

# ---------------------------------------------------------------- utilidades
# Extrae un campo "clave=valor" de la linea de salida de una version.
campo() { sed -n "s/.* $1=\([^ ]*\).*/\1/p" <<<"$2" | head -1; }

# Error relativo maximo entre dos firmas (suma, norma2, maxabs), en double.
err_firma() {  # $1 = firma referencia, $2 = firma otra ("s n m")
  awk -v a="$1" -v b="$2" 'BEGIN{
    split(a, r, " "); split(b, o, " "); e = 0;
    for (i = 1; i <= 3; i++) {
      den = (r[i] < 0 ? -r[i] : r[i]); if (den < 1e-300) den = 1;
      d = o[i] - r[i]; if (d < 0) d = -d; d /= den; if (d > e) e = d }
    printf "%.3e", e }'
}

# Compara dos campos guardados: imprime "difmax casillas_distintas".
dif_campo() {
  local s
  s=$(./compara "$1" "$2" 1e300 1e300 2>&1) || true
  local dif dist
  dif=$(sed -n 's/^campo: max|dif| = \([^ ]*\) grados.*/\1/p' <<<"$s")
  dist=$(sed -n 's/.*casillas distintas = \([0-9]*\) de.*/\1/p' <<<"$s")
  echo "${dif:-?} ${dist:-?}"
}

menor_igual() { awk -v a="$1" -v b="$2" 'BEGIN{ exit !(a+0 <= b+0) }'; }

FALLOS=0
PENDIENTES=0

# Ejecuta una version y rellena $LINEA (salida) y $FIRMA ("s n m").
# $1 = etiqueta, $2 = modo, $3 = N, $4 = iter, resto = comando (sin argumentos)
ejecuta() {
  local et=$1 modo=$2 N=$3 it=$4; shift 4
  local fichero="$D/${et}_N${N}_m${modo}.bin"
  LINEA=$("$@" "$N" "$it" "$modo" 1 "$fichero" 2>&1 | grep -m1 'suma=') || LINEA=""
  FIRMA="$(campo suma "$LINEA") $(campo norma2 "$LINEA") $(campo maxabs "$LINEA")"
  FICHERO=$fichero
  [[ -n "$LINEA" ]]
}

hay() { [[ -x "$1" ]]; }

# Una fila de la tabla de firmas.
fila() {  # $1 etiqueta visible, $2 etiqueta fichero, $3 modo, $4 N, $5 iter, resto comando
  local vis=$1 et=$2 modo=$3 N=$4 it=$5; shift 5
  local bin="${*: -1}"   # el ejecutable es siempre el ultimo elemento del comando
  if ! hay "$bin"; then
    printf "%-16s  %s\n" "$vis" "PENDIENTE (no existe $bin)"
    PENDIENTES=$((PENDIENTES + 1)); return
  fi
  if ! ejecuta "$et" "$modo" "$N" "$it" "$@"; then
    printf "%-16s  %s\n" "$vis" "ERROR al ejecutar"; FALLOS=$((FALLOS + 1)); return
  fi
  local s n m; read -r s n m <<<"$FIRMA"
  local e="0.000e+00" dif="0.000e+00" dist="0" veredicto="REF"
  if [[ "$et" != "$REF_ET" ]]; then
    e=$(err_firma "$REF_FIRMA" "$FIRMA")
    read -r dif dist <<<"$(dif_campo "$REF_FICHERO" "$FICHERO")"
    if menor_igual "$e" "$TOL_FIRMA" && menor_igual "$dif" "$TOL_CAMPO"; then
      veredicto="OK"; else veredicto="FALLA"; FALLOS=$((FALLOS + 1)); fi
  fi
  printf "%-16s %.10e %.10e %.6e  %9s  %9s %9s  %s\n" "$vis" "$s" "$n" "$m" "$e" "$dif" "$dist" "$veredicto"
}

CABECERA="$(printf '%-16s %-16s %-16s %-12s  %-9s  %-9s %-9s  %s' \
  Version suma norma2 maxabs err_firma dif_campo celdas_dif Veredicto)"

{
echo "# ===== FICHA DE REPRODUCIBILIDAD (Ejercicio 2) ====="
echo "# fecha: $(date '+%Y-%m-%d %H:%M:%S %z')"
echo "# maquina: $(hostname)"
if [[ "$(uname)" == "Darwin" ]]; then
  echo "# sistema: macOS $(sw_vers -productVersion) ($(sw_vers -buildVersion))"
  echo "# cpu: $(sysctl -n machdep.cpu.brand_string), $(sysctl -n hw.physicalcpu) nucleos fisicos, $(sysctl -n hw.logicalcpu) logicos"
  echo "# energia: $(pmset -g batt | head -1)"
else
  echo "# sistema: $(uname -srm), $(nproc) nucleos logicos"
fi
echo "# compilador: $($CC --version | head -1)"
echo "# opciones: -O3 -march=native -std=c11 -ffp-contract=off (+ -fopenmp, + -DUSA_DOUBLE)"
command -v "$MPIRUN" >/dev/null 2>&1 && echo "# mpi: $($MPIRUN --version 2>&1 | head -1)"
command -v nvcc >/dev/null 2>&1 && echo "# cuda: $(nvcc --version | tail -1)"
echo "# TOLERANCIAS DECLARADAS ANTES DE MEDIR: firma (error relativo) <= $TOL_FIRMA ; campo (max|dif|) <= $TOL_CAMPO grados"
echo
echo ">> Compilando"
make -s CC="$CC" clean all || { echo "fallo de compilacion"; exit 1; }
echo

for modo in 0 1; do
  echo "# ===== 1. TABLA DE FIRMAS: N=$N_TABLA, $IT_TABLA iteraciones, modo $modo (float) ====="
  echo "$CABECERA"
  REF_ET="seq"
  ejecuta seq "$modo" "$N_TABLA" "$IT_TABLA" ./jacobi_f || { echo "falla la referencia"; exit 1; }
  REF_FIRMA=$FIRMA; REF_FICHERO=$FICHERO
  fila "secuencial" seq "$modo" "$N_TABLA" "$IT_TABLA" ./jacobi_f
  for h in 1 4 8; do
    export OMP_NUM_THREADS=$h
    fila "OpenMP $h hilos" "omp$h" "$modo" "$N_TABLA" "$IT_TABLA" ./jacobi_omp_f
  done
  unset OMP_NUM_THREADS
  for p in 1 4 8; do
    # shellcheck disable=SC2086
    fila "MPI $p procesos" "mpi$p" "$modo" "$N_TABLA" "$IT_TABLA" $MPIRUN $MPIRUN_OPTS -np "$p" ./jacobi_mpi_f
  done
  fila "GPU" gpu "$modo" "$N_TABLA" "$IT_TABLA" ./jacobi_gpu_f
  echo
done

echo "# ===== 2. LA COMPARACION MAL HECHA, A PROPOSITO: float frente a double ====="
echo "# Misma referencia secuencial en las dos precisiones; se mide con la tolerancia del"
echo "# Laboratorio 1 (1e-9) y con la declarada aqui. Si falla, falla el METODO, no el programa."
for modo in 0 1; do
  ./jacobi_d "$N_TABLA" "$IT_TABLA" "$modo" 1 "$D/ref_d_m$modo.bin" > /dev/null
  ./jacobi_f "$N_TABLA" "$IT_TABLA" "$modo" 1 "$D/ref_f_m$modo.bin" > /dev/null
  echo "## modo $modo, tolerancia del Lab 1 (1e-9 en firma y en campo)"
  ./compara "$D/ref_d_m$modo.bin" "$D/ref_f_m$modo.bin" 1e-9 1e-9 | sed -n '2p;5p'
  echo "## modo $modo, tolerancia declarada ($TOL_FIRMA y $TOL_CAMPO)"
  ./compara "$D/ref_d_m$modo.bin" "$D/ref_f_m$modo.bin" "$TOL_FIRMA" "$TOL_CAMPO" | sed -n '2p;5p'
done
echo

echo "# ===== 3. EL REPARTO QUE NO DIVIDE (float) ====="
for cfg in "1000 7 200" "1001 6 200"; do
  read -r N P IT <<<"$cfg"
  for modo in 0 1; do
    echo "## N=$N con $P procesos, $IT iteraciones, modo $modo"
    echo "$CABECERA"
    REF_ET="seq"
    ejecuta seq "$modo" "$N" "$IT" ./jacobi_f || { echo "falla la referencia"; exit 1; }
    REF_FIRMA=$FIRMA; REF_FICHERO=$FICHERO
    fila "secuencial" seq "$modo" "$N" "$IT" ./jacobi_f
    # shellcheck disable=SC2086
    fila "MPI $P procesos" "mpi$P" "$modo" "$N" "$IT" $MPIRUN $MPIRUN_OPTS -np "$P" ./jacobi_mpi_f
  done
done
echo

echo "# ===== 4. LA MISMA EJECUCION CINCO VECES (N=$N_TABLA, $IT_TABLA iteraciones) ====="
# Se compara la firma impresa (texto) y el campo guardado (cmp, byte a byte).
repite() {  # $1 etiqueta, $2 modo, resto comando
  local et=$1 modo=$2; shift 2
  local bin="${*: -1}"
  if ! hay "$bin"; then printf "%-16s modo %s  PENDIENTE (no existe %s)\n" "$et" "$modo" "$bin"
    PENDIENTES=$((PENDIENTES + 1)); return; fi
  local primera="" primero="" distintas=0 r
  for r in 1 2 3 4 5; do
    ejecuta "rep${r}_${et// /_}" "$modo" "$N_TABLA" "$IT_TABLA" "$@" || true
    if [[ $r -eq 1 ]]; then primera=$FIRMA; primero=$FICHERO
    else
      [[ "$FIRMA" == "$primera" ]] || distintas=$((distintas + 1))
      cmp -s "$primero" "$FICHERO" || distintas=$((distintas + 1))
    fi
  done
  if [[ $distintas -eq 0 ]]; then printf "%-16s modo %s  firma y campo IDENTICOS en las 5 ejecuciones  (%s)\n" "$et" "$modo" "$primera"
  else printf "%-16s modo %s  CAMBIA: %d diferencias entre ejecuciones\n" "$et" "$modo" "$distintas"; FALLOS=$((FALLOS + 1)); fi
}
for modo in 0 1; do
  export OMP_NUM_THREADS=8
  repite "OpenMP 8 hilos" "$modo" ./jacobi_omp_f
  unset OMP_NUM_THREADS
  # shellcheck disable=SC2086
  repite "MPI 8 procesos" "$modo" $MPIRUN $MPIRUN_OPTS -np 8 ./jacobi_mpi_f
  repite "GPU" "$modo" ./jacobi_gpu_f
done
echo
echo "# ===== RESUMEN ====="
echo "# filas que FALLAN: $FALLOS ; filas PENDIENTES (version aun no entregada): $PENDIENTES"
} 2>&1 | tee "$OUT"

echo
echo ">> Resultados guardados en $OUT"
