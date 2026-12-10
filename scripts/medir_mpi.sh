
#!/usr/bin/env bash

# TermoHPC II - Ejercicio 3
# Mediciones de comunicacion y solapamiento MPI

set -euo pipefail

cd "$(dirname "$0")/.."

make CC=gcc jacobi_mpi_f

ITER=200
REPS=5
MODO=0

mkdir -p results

ARCHIVO="results/ej3_mpi_$(date +%Y%m%d_%H%M%S).txt"

{
    echo "===== EJERCICIO 3: MPI ====="

    echo "Fecha: $(date)"
    echo "Maquina: $(hostname)"
    echo "Sistema: $(uname -srm)"
    echo "CPU disponibles: $(nproc)"

    lscpu
    free -h
    mpicc --version

    echo "Iteraciones: $ITER"
    echo "Repeticiones: $REPS"
    echo "Modo: $MODO"

    echo ""
    echo "===== MEDICIONES DE COMUNICACION ====="

    for N in 2048 8192
    do
        for P in 1 2 4 8 12
        do
            echo ""
            echo "Ejecutando N=$N P=$P solape=0"

            mpirun --use-hwthread-cpus --map-by hwthread --bind-to hwthread \
                -np "$P" ./jacobi_mpi_f \
                "$N" "$ITER" "$MODO" "$REPS" - 0
        done
    done

    echo ""
    echo "===== RETO DE SOLAPAMIENTO ====="

    for N in 2048 8192
    do
        for P in 2 4 8 12
        do
            echo ""
            echo "Ejecutando N=$N P=$P solape=1"

            mpirun --use-hwthread-cpus --map-by hwthread --bind-to hwthread \
                -np "$P" ./jacobi_mpi_f \
                "$N" "$ITER" "$MODO" "$REPS" - 1
        done
    done

    echo ""
    echo "===== MEDICIONES FINALIZADAS ====="

} 2>&1 | tee "$ARCHIVO"

echo "Resultados guardados en $ARCHIVO"
