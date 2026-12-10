
# TermoHPC II

CC ?= gcc-14
MPICC ?= mpicc

CFLAGS = -O3 -march=native -std=c11 -ffp-contract=off -Wall -Wextra
LDLIBS = -lm

BIN = jacobi_f jacobi_d jacobi_omp_f jacobi_omp_d compara jacobi_mpi_f jacobi_mpi_d

all: $(BIN)

# Version secuencial
jacobi_f: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -o $@ jacobi.c termo.c $(LDLIBS)

jacobi_d: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -DUSA_DOUBLE -o $@ jacobi.c termo.c $(LDLIBS)

# Version OpenMP
jacobi_omp_f: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -fopenmp -o $@ jacobi.c termo.c $(LDLIBS)

jacobi_omp_d: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -fopenmp -DUSA_DOUBLE -o $@ jacobi.c termo.c $(LDLIBS)

# Comparador de campos
compara: compara.c termo.c termo.h
	$(CC) $(CFLAGS) -o $@ compara.c termo.c $(LDLIBS)

# Ejercicio 3: MPI en precision simple
jacobi_mpi_f: jacobi_mpi.c termo.c termo.h
	$(MPICC) $(CFLAGS) -o $@ jacobi_mpi.c termo.c $(LDLIBS)

# Ejercicio 3: MPI en precision doble
jacobi_mpi_d: jacobi_mpi.c termo.c termo.h
	$(MPICC) $(CFLAGS) -DUSA_DOUBLE -o $@ jacobi_mpi.c termo.c $(LDLIBS)

clean:
	rm -f $(BIN) *.bin

.PHONY: all clean
