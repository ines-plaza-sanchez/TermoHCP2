# TermoHPC II -- Makefile
# En el Mac: gcc de Homebrew (Apple clang no trae OpenMP). Si vuestro gcc
# se llama de otra forma:  make CC=gcc-15  o  make CC=gcc
CC     ?= gcc-14
# -ffp-contract=off: prohibe fusionar a*b+c en una FMA. Asi el redondeo es
# el mismo en todas las versiones y la comparacion bit a bit es posible.
CFLAGS  = -O3 -march=native -std=c11 -ffp-contract=off -Wall -Wextra
LDLIBS  = -lm

BIN = jacobi_f jacobi_d jacobi_omp_f jacobi_omp_d compara techo

all: $(BIN)

# referencia secuencial, en float y en double (mismo fuente)
jacobi_f: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -o $@ jacobi.c termo.c $(LDLIBS)
jacobi_d: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -DUSA_DOUBLE -o $@ jacobi.c termo.c $(LDLIBS)

# version OpenMP, en float y en double (mismo fuente, con -fopenmp)
jacobi_omp_f: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -fopenmp -o $@ jacobi.c termo.c $(LDLIBS)
jacobi_omp_d: jacobi.c termo.c termo.h
	$(CC) $(CFLAGS) -fopenmp -DUSA_DOUBLE -o $@ jacobi.c termo.c $(LDLIBS)

compara: compara.c termo.c termo.h
	$(CC) $(CFLAGS) -o $@ compara.c termo.c $(LDLIBS)

# techo real de escalado en registros (Ejercicio 5)
techo: techo.c
	$(CC) $(CFLAGS) -fopenmp -o $@ techo.c $(LDLIBS)

clean:
	rm -f $(BIN) *.bin

.PHONY: all clean
